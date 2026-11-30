//! Compile the repeat-specific LTspice coordinate stream into shared knot programs.

use super::{
    Forcing, Knot, LtspicePoint, LtspicePwlSection, LtspiceRepeatCount,
    pwl_program::{Builder, View},
    scalar,
};
use anyhow::{Context, Result, ensure};

#[derive(Clone, Copy)]
enum Collision {
    First,
    Last,
    Average,
}

#[derive(Default)]
struct Pending {
    views: Vec<View>,
    raw: Vec<(f64, f64)>,
    terminal: bool,
}

#[expect(
    clippy::float_cmp,
    reason = "only exact coincident coordinates use duplicate rules"
)]
fn append(
    builder: &Builder,
    views: &mut Vec<View>,
    view: View,
    collision: Collision,
) -> Result<()> {
    let Some(previous) = views.last().copied() else {
        views.push(view);
        return Ok(());
    };
    let last = builder
        .last(previous)?
        .context("section after unbounded PWL")?;
    let first = builder.first(view)?;
    ensure!(first.time >= last.time, "decreasing LTspice PWL section");
    if first.time == last.time {
        match collision {
            Collision::First => {
                if let Some(view) = view.drop_first()? {
                    views.push(view);
                }
                return Ok(());
            }
            Collision::Last => {
                views.pop();
                if let Some(previous) = previous.drop_last()? {
                    views.push(previous);
                }
            }
            Collision::Average => anyhow::bail!("duplicate averaging requires raw coordinates"),
        }
    }
    views.push(view);
    Ok(())
}

#[expect(
    clippy::float_cmp,
    reason = "only exact duplicate coordinates are coalesced"
)]
fn flush(
    builder: &mut Builder,
    views: &mut Vec<View>,
    raw: &[(f64, f64)],
    collision: Collision,
) -> Result<()> {
    if raw.is_empty() {
        return Ok(());
    }
    let previous = views
        .last()
        .copied()
        .map(|view| builder.last(view)?.context("section after unbounded PWL"))
        .transpose()?;
    ensure!(
        previous.is_none_or(|knot| raw[0].0 >= knot.time),
        "decreasing LTspice PWL coordinates"
    );
    let mut knots = Vec::new();
    let mut index = 0;
    while index < raw.len() {
        let time = raw[index].0;
        let end = raw[index..]
            .iter()
            .position(|(next, _)| *next > time)
            .map_or(raw.len(), |offset| index + offset);
        let at_boundary = index == 0 && previous.is_some_and(|knot| knot.time == time);
        if at_boundary && matches!(collision, Collision::First) {
            index = end;
            continue;
        }
        let value = match collision {
            Collision::First => raw[index].1,
            Collision::Last => raw[end - 1].1,
            Collision::Average => {
                let count = f64::from(u32::try_from(end - index + usize::from(at_boundary))?);
                let initial = if at_boundary {
                    previous.context("missing PWL boundary")?.right / count
                } else {
                    0.
                };
                raw[index..end]
                    .iter()
                    .map(|(_, value)| value / count)
                    .sum::<f64>()
                    + initial
            }
        };
        if at_boundary {
            let previous = views.pop().context("missing PWL boundary view")?;
            if let Some(previous) = previous.drop_last()? {
                views.push(previous);
            }
        }
        knots.push(Knot {
            time,
            left: value,
            right: value,
        });
        index = end;
    }
    if !knots.is_empty() {
        views.push(builder.run(knots)?);
    }
    Ok(())
}

impl Pending {
    fn last_time(&self, builder: &Builder) -> Result<Option<f64>> {
        if let Some(&(time, _)) = self.raw.last() {
            return Ok(Some(time));
        }
        self.views
            .last()
            .map(|view| {
                Ok(builder
                    .last(*view)?
                    .context("section after unbounded PWL")?
                    .time)
            })
            .transpose()
    }

    fn flush(&mut self, builder: &mut Builder, collision: Collision) -> Result<()> {
        flush(builder, &mut self.views, &self.raw, collision)?;
        self.raw.clear();
        Ok(())
    }

    fn variant(&self, builder: &mut Builder, collision: Collision) -> Result<View> {
        let mut views = self.views.clone();
        flush(builder, &mut views, &self.raw, collision)?;
        builder.sequence(views)
    }
}

#[derive(Clone, Copy)]
struct Scales {
    time: f64,
    value: f64,
}

struct Compiler<'a, F> {
    builder: Builder,
    scales: Scales,
    resolve: &'a mut F,
}

#[expect(
    clippy::cast_possible_truncation,
    reason = "count is explicitly truncated and bounded by the exact f64 integer range"
)]
#[expect(
    clippy::cast_sign_loss,
    reason = "count is validated positive before conversion"
)]
fn finite_count(value: f64) -> Result<u64> {
    let count = value.trunc();
    ensure!(
        (1. ..=4_503_599_627_370_496.).contains(&count),
        "invalid LTspice PWL repeat count"
    );
    Ok(count as u64)
}

impl<F: FnMut(&str) -> Result<f64>> Compiler<'_, F> {
    fn point(
        &mut self,
        pending: &mut Pending,
        point: &LtspicePoint,
        relative_base: f64,
        nested: bool,
    ) -> Result<()> {
        let previous = pending.last_time(&self.builder)?;
        let time = scalar(&point.time, self.resolve)? * self.scales.time;
        let time = if point.relative {
            previous.unwrap_or(relative_base) + time
        } else {
            time
        };
        let value = scalar(&point.value, self.resolve)? * self.scales.value;
        ensure!(
            time.is_finite()
                && value.is_finite()
                && previous.is_none_or(|previous| time >= previous)
                && (!nested || time >= 0.),
            "invalid LTspice repeated PWL coordinate"
        );
        pending.raw.push((time, value));
        Ok(())
    }

    fn sequence(
        &mut self,
        sections: &[LtspicePwlSection],
        relative_base: f64,
        depth: usize,
    ) -> Result<Pending> {
        ensure!(depth <= 64, "LTspice PWL nesting exceeds structural bound");
        let mut pending = Pending::default();
        for section in sections {
            if pending.terminal {
                break;
            }
            match section {
                LtspicePwlSection::Points(points) => {
                    for point in points {
                        self.point(&mut pending, point, relative_base, depth != 0)?;
                    }
                }
                LtspicePwlSection::Repeat { count, sections } => {
                    let count = match count {
                        LtspiceRepeatCount::Finite(count) => {
                            Some(finite_count(scalar(count, self.resolve)?)?)
                        }
                        LtspiceRepeatCount::Forever => None,
                    };
                    let origin = pending.last_time(&self.builder)?.unwrap_or(0.);
                    let body = self.sequence(sections, origin, depth + 1)?;
                    self.repeat(&mut pending, &body, origin, count, depth != 0)?;
                }
            }
        }
        Ok(pending)
    }

    fn repeat(
        &mut self,
        pending: &mut Pending,
        body: &Pending,
        origin: f64,
        count: Option<u64>,
        nested: bool,
    ) -> Result<()> {
        // Entering a repeat collapses all previously pending duplicate
        // coordinates by their last value. Copies instead retain the first
        // value of each raw duplicate group. Already compiled nested bodies
        // are shared, so their internal collision choices survive outer copies.
        pending.flush(&mut self.builder, Collision::Last)?;
        let initial = body.variant(&mut self.builder, Collision::Last)?;
        append(
            &self.builder,
            &mut pending.views,
            initial.shifted(origin)?,
            Collision::Last,
        )?;
        if body.terminal {
            pending.terminal = true;
            return Ok(());
        }
        let period = self
            .builder
            .last(initial)?
            .context("missing finite repeat body")?
            .time;
        if count == Some(1) || (period == 0. && count.is_none()) {
            return Ok(());
        }
        let copy = body.variant(&mut self.builder, Collision::First)?;
        let starts_at_zero = self.builder.first(copy)?.time == 0.;
        let replace_first_boundary = starts_at_zero && origin != 0.;
        // The vendor materializes a second pass at a nonzero start when
        // its first coordinate collides with the preceding endpoint. In a
        // nested FOREVER this consumes the periodic continuation; outer
        // repeats and suffixes are not executed.
        let terminal_nested = nested && count.is_none() && replace_first_boundary;
        let mut remaining = if terminal_nested {
            Some(1)
        } else {
            count.map(|count| count - 1)
        };
        let mut offset = origin + period;
        if replace_first_boundary {
            append(
                &self.builder,
                &mut pending.views,
                copy.shifted(offset)?,
                Collision::Last,
            )?;
            remaining = remaining.map(|count| count - 1);
            offset += period;
        }
        if remaining != Some(0) {
            let unit = if starts_at_zero {
                copy.drop_first()?
            } else {
                Some(copy)
            };
            if let Some(unit) = unit {
                let repeated = self.builder.repeat(unit, period, remaining)?;
                append(
                    &self.builder,
                    &mut pending.views,
                    repeated.shifted(offset)?,
                    Collision::First,
                )?;
            }
        }
        pending.terminal = count.is_none();
        Ok(())
    }
}

pub(super) fn compile(
    sections: &[LtspicePwlSection],
    time_scale: f64,
    value_scale: f64,
    resolve: &mut impl FnMut(&str) -> Result<f64>,
) -> Result<Forcing> {
    let mut compiler = Compiler {
        builder: Builder::default(),
        scales: Scales {
            time: time_scale,
            value: value_scale,
        },
        resolve,
    };
    let mut pending = compiler.sequence(sections, 0., 0)?;
    pending.flush(&mut compiler.builder, Collision::Average)?;
    let root = compiler.builder.sequence(pending.views)?;
    Ok(Forcing::StructuredPwl(compiler.builder.finish(root)))
}
