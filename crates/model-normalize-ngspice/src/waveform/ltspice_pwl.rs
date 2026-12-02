//! Compile `LTspice`'s mutable repeat-frame coordinate stream into shared knot programs.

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

/// Open repeat frames retain their original logical start index, including
/// raw duplicate points. Closing a nested frame coalesces the whole stream,
/// not just its body. The stream may temporarily be nonchronological because
/// coordinates within an open frame have not yet been translated.
#[derive(Clone)]
enum Piece {
    Raw(Vec<Knot>),
    Ready(View),
}

impl Piece {
    fn len(&self) -> Result<Option<u64>> {
        match self {
            Self::Raw(knots) => Ok(Some(u64::try_from(knots.len())?)),
            Self::Ready(view) => Ok(view.len),
        }
    }

    fn last(&self, builder: &Builder) -> Result<Option<Knot>> {
        match self {
            Self::Raw(knots) => Ok(knots.last().copied()),
            Self::Ready(view) => builder.last(*view),
        }
    }

    fn shifted(self, offset: f64) -> Result<Self> {
        Ok(match self {
            Self::Ready(view) => Self::Ready(view.shifted(offset)?),
            Self::Raw(mut knots) => {
                for knot in &mut knots {
                    knot.time += offset;
                    ensure!(knot.time.is_finite(), "PWL placement overflows");
                }
                Self::Raw(knots)
            }
        })
    }

    fn split_at(self, count: u64) -> Result<(Option<Self>, Option<Self>)> {
        match self {
            Self::Ready(view) => {
                let (left, right) = view.split_at(count)?;
                Ok((left.map(Self::Ready), right.map(Self::Ready)))
            }
            Self::Raw(mut knots) => {
                let index = usize::try_from(count)?;
                ensure!(index <= knots.len(), "PWL split outside raw run");
                let tail = knots.split_off(index);
                Ok((
                    (!knots.is_empty()).then_some(Self::Raw(knots)),
                    (!tail.is_empty()).then_some(Self::Raw(tail)),
                ))
            }
        }
    }
}

struct Stream {
    pieces: Vec<Piece>,
    starts: Vec<u64>,
    length: Option<u64>,
    clean_prefix: usize,
    terminal: bool,
}

impl Default for Stream {
    fn default() -> Self {
        Self {
            pieces: Vec::new(),
            starts: Vec::new(),
            length: Some(0),
            clean_prefix: 0,
            terminal: false,
        }
    }
}

impl Stream {
    fn len(&self) -> Result<u64> {
        self.length.context("unbounded PWL length")
    }

    fn push(&mut self, piece: Piece) -> Result<()> {
        let start = self.len()?;
        let length = match piece.len()? {
            Some(len) => Some(
                start
                    .checked_add(len)
                    .context("PWL logical length overflow")?,
            ),
            None => None,
        };
        self.starts.push(start);
        self.pieces.push(piece);
        self.length = length;
        Ok(())
    }

    fn last(&self, builder: &Builder) -> Result<Option<Knot>> {
        self.pieces
            .last()
            .map(|piece| piece.last(builder))
            .transpose()
            .map(Option::flatten)
    }

    fn take_suffix(&mut self, index: usize) -> Vec<Piece> {
        if index == self.pieces.len() {
            return Vec::new();
        }
        self.length = Some(self.starts[index]);
        self.starts.truncate(index);
        self.clean_prefix = self.clean_prefix.min(index);
        self.pieces.split_off(index)
    }

    fn split_off(&mut self, start: u64) -> Result<Vec<Piece>> {
        if self.length == Some(start) {
            return Ok(Vec::new());
        }
        ensure!(
            self.length.is_none_or(|len| start < len),
            "repeat frame begins beyond its coalesced stream"
        );
        let index = self
            .starts
            .partition_point(|&offset| offset <= start)
            .checked_sub(1)
            .context("repeat frame begins outside its stream")?;
        let offset = start - self.starts[index];
        let mut tail = self.take_suffix(index);
        let piece = tail.remove(0);
        let (left, right) = piece.split_at(offset)?;
        if let Some(left) = left {
            self.push(left)?;
        }
        if let Some(right) = right {
            tail.insert(0, right);
        }
        Ok(tail)
    }

    fn normalize(&mut self, builder: &mut Builder, collision: Collision) -> Result<()> {
        if self.clean_prefix == self.pieces.len() {
            return Ok(());
        }
        // An already coalesced prefix cannot contain adjacent duplicate
        // coordinates. Include its last piece to handle the changed boundary.
        // Repeat frame indices remain global logical indices.
        let suffix = self.take_suffix(self.clean_prefix.saturating_sub(1));
        for view in coalesce(builder, suffix, collision)? {
            self.push(Piece::Ready(view))?;
        }
        self.clean_prefix = self.pieces.len();
        Ok(())
    }
}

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
    // A decrease is valid while an enclosing repeat is still open.
    // The completed program's sequence constructor checks chronology.
    if first.is_at(last.time) {
        match collision {
            Collision::First => {
                views.extend(view.drop_first()?);
                return Ok(());
            }
            Collision::Last => {
                views.pop();
                views.extend(previous.drop_last()?);
            }
            Collision::Average => anyhow::bail!("duplicate averaging requires raw coordinates"),
        }
    }
    views.push(view);
    Ok(())
}

fn flush(
    builder: &mut Builder,
    views: &mut Vec<View>,
    raw: &[Knot],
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
    let mut knots = Vec::new();
    let mut index = 0;
    while index < raw.len() {
        let time = raw[index].time;
        let end = raw[index..]
            .iter()
            .position(|next| !next.is_at(time))
            .map_or(raw.len(), |offset| index + offset);
        let at_boundary = index == 0 && previous.is_some_and(|knot| knot.is_at(time));
        if at_boundary && matches!(collision, Collision::First) {
            index = end;
            continue;
        }
        let value = match collision {
            Collision::First => raw[index].right,
            Collision::Last => raw[end - 1].right,
            Collision::Average => {
                let count = f64::from(u32::try_from(end - index + usize::from(at_boundary))?);
                let initial = if at_boundary {
                    previous.context("missing PWL boundary")?.right / count
                } else {
                    0.
                };
                raw[index..end]
                    .iter()
                    .map(|knot| knot.right / count)
                    .sum::<f64>()
                    + initial
            }
        };
        if at_boundary {
            let previous = views.pop().context("missing PWL boundary view")?;
            views.extend(previous.drop_last()?);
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

fn coalesce(builder: &mut Builder, pieces: Vec<Piece>, collision: Collision) -> Result<Vec<View>> {
    let mut views = Vec::new();
    let mut raw = Vec::new();
    for piece in pieces {
        match piece {
            Piece::Raw(knots) => {
                // Raw runs from different frames may decrease in time.
                // Keep those boundaries distinct until the final translation.
                if raw
                    .last()
                    .zip(knots.first())
                    .is_some_and(|(last, first): (&Knot, &Knot)| last.time > first.time)
                {
                    flush(builder, &mut views, &raw, collision)?;
                    raw.clear();
                }
                raw.extend(knots);
            }
            Piece::Ready(view) => {
                flush(builder, &mut views, &raw, collision)?;
                raw.clear();
                append(builder, &mut views, view, collision)?;
            }
        }
    }
    flush(builder, &mut views, &raw, collision)?;
    Ok(views)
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
    stream: Stream,
}

fn finite_count(value: f64) -> Result<u64> {
    let count = value.trunc();
    ensure!(
        (1. ..=9_007_199_254_740_992.).contains(&count),
        "invalid LTspice PWL repeat count"
    );
    #[expect(
        clippy::cast_possible_truncation,
        reason = "count is explicitly truncated and bounded by the exact f64 integer range"
    )]
    #[expect(
        clippy::cast_sign_loss,
        reason = "count is validated positive before conversion"
    )]
    let count = count as u64;
    Ok(count)
}

impl<F: FnMut(&str) -> Result<f64>> Compiler<'_, F> {
    fn points(&mut self, points: &[LtspicePoint], local_start: bool, nested: bool) -> Result<()> {
        let mut previous = self.stream.last(&self.builder)?.map(|knot| knot.time);
        let mut raw = Vec::with_capacity(points.len());
        for (index, point) in points.iter().enumerate() {
            let time = scalar(&point.time, self.resolve)? * self.scales.time;
            let time = if point.relative {
                previous.unwrap_or(0.) + time
            } else {
                time
            };
            let value = scalar(&point.value, self.resolve)? * self.scales.value;
            ensure!(
                time.is_finite()
                    && value.is_finite()
                    && (local_start && index == 0
                        || previous.is_none_or(|previous| time >= previous))
                    && (!nested || time >= 0.),
                "invalid LTspice repeated PWL coordinate"
            );
            raw.push(Knot {
                time,
                left: value,
                right: value,
            });
            previous = Some(time);
        }
        if !raw.is_empty() {
            self.stream.push(Piece::Raw(raw))?;
        }
        Ok(())
    }

    fn sequence(
        &mut self,
        sections: &[LtspicePwlSection],
        depth: usize,
        frame_start: Option<u64>,
    ) -> Result<()> {
        ensure!(depth <= 64, "LTspice PWL nesting exceeds structural bound");
        for (index, section) in sections.iter().enumerate() {
            if self.stream.terminal {
                break;
            }
            match section {
                LtspicePwlSection::Points(points) => {
                    self.points(points, depth != 0 && index == 0, depth != 0)?;
                }
                LtspicePwlSection::Repeat { count, sections } => {
                    let count = match count {
                        LtspiceRepeatCount::Finite(count) => {
                            Some(finite_count(scalar(count, self.resolve)?)?)
                        }
                        LtspiceRepeatCount::Forever => None,
                    };
                    let start = self.stream.len()?;
                    self.sequence(sections, depth + 1, Some(start))?;
                    self.repeat(start, count, frame_start)?;
                }
            }
        }
        Ok(())
    }

    fn repeat(&mut self, start: u64, count: Option<u64>, frame_start: Option<u64>) -> Result<()> {
        let body = self.stream.split_off(start)?;
        // A child sharing its parent's logical start has no independent
        // origin. This includes starts made equal by earlier coalescing.
        let origin = if frame_start == Some(start) {
            0.
        } else {
            self.stream
                .last(&self.builder)?
                .map_or(0., |knot| knot.time)
        };
        // Keep a first-duplicate copy of the untranslated body before moving
        // the original. Nested closures may have already changed this frame's
        // logical start index or its predecessor, as in the vendor's parser.
        let terminal = self.stream.terminal;
        let copy = if terminal || count == Some(1) {
            None
        } else {
            let views = coalesce(&mut self.builder, body.clone(), Collision::First)?;
            Some(self.builder.sequence(views)?)
        };
        for piece in body {
            self.stream.push(piece.shifted(origin)?)?;
        }
        self.stream.normalize(&mut self.builder, Collision::Last)?;
        let Some(copy) = copy else {
            return Ok(());
        };
        self.append_cycles(copy, origin, count, frame_start.is_some())
    }

    fn append_cycles(
        &mut self,
        copy: View,
        origin: f64,
        count: Option<u64>,
        nested: bool,
    ) -> Result<()> {
        let period = self
            .builder
            .last(copy)?
            .context("missing finite repeat body")?
            .time;
        ensure!(period >= 0., "negative LTspice PWL repeat period");
        if period == 0. && count.is_none() {
            return Ok(());
        }
        let starts_at_zero = self.builder.first(copy)?.time == 0.;
        let replace_first_boundary = starts_at_zero && origin != 0.;
        let terminal_nested = nested && count.is_none() && replace_first_boundary;
        let mut remaining = if terminal_nested {
            Some(1)
        } else {
            count.map(|count| count - 1)
        };
        let mut offset = origin + period;
        if replace_first_boundary {
            self.stream.push(Piece::Ready(copy.shifted(offset)?))?;
            self.stream.normalize(&mut self.builder, Collision::Last)?;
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
                self.stream.push(Piece::Ready(repeated.shifted(offset)?))?;
            }
        }
        self.stream.terminal = count.is_none();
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
        stream: Stream::default(),
    };
    compiler.sequence(sections, 0, None)?;
    let views = coalesce(
        &mut compiler.builder,
        compiler.stream.pieces,
        Collision::Average,
    )?;
    let root = compiler.builder.sequence(views)?;
    Ok(Forcing::StructuredPwl(compiler.builder.finish(root)))
}

#[cfg(test)]
mod tests {
    use super::finite_count;

    #[test]
    fn repeat_count_truncates_only_within_exact_integer_domain() -> anyhow::Result<()> {
        assert_eq!(finite_count(1.75)?, 1);
        assert_eq!(finite_count(9_007_199_254_740_992.)?, 1_u64 << 53);
        for invalid in [0.99, -1., 9_007_199_254_740_994., f64::INFINITY, f64::NAN] {
            assert!(finite_count(invalid).is_err());
        }
        Ok(())
    }
}
