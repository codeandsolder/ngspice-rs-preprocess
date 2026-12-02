//! Indexed piecewise-linear knot streams with compact nested repetition.

use super::{Knot, affine};
use anyhow::{Context, Result, ensure};
use serde::{Deserialize, Serialize};

/// A finite or unbounded ordered stream of physical knots.
///
/// Repeated substreams refer to one stored body. Logical knot indices are
/// independent of storage indices; searching for a time never expands cycles.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct PwlProgram {
    nodes: Vec<Node>,
    root: View,
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub(super) struct View {
    node: usize,
    start: u64,
    pub(super) len: Option<u64>,
    offset: f64,
}

impl View {
    pub(super) fn shifted(mut self, offset: f64) -> Result<Self> {
        self.offset += offset;
        ensure!(self.offset.is_finite(), "PWL placement overflows");
        Ok(self)
    }

    pub(super) fn split_at(self, count: u64) -> Result<(Option<Self>, Option<Self>)> {
        ensure!(
            self.len.is_none_or(|len| count <= len),
            "PWL split outside view"
        );
        let left = (count != 0).then_some(Self {
            len: Some(count),
            ..self
        });
        let right = if self.len == Some(count) {
            None
        } else {
            Some(Self {
                start: self
                    .start
                    .checked_add(count)
                    .context("PWL index overflow")?,
                len: self.len.map(|len| len - count),
                ..self
            })
        };
        Ok((left, right))
    }

    pub(super) fn drop_first(mut self) -> Result<Option<Self>> {
        if self.len == Some(1) {
            return Ok(None);
        }
        self.start = self.start.checked_add(1).context("PWL index overflow")?;
        self.len = self.len.map(|len| len - 1);
        Ok(Some(self))
    }

    pub(super) fn drop_last(mut self) -> Result<Option<Self>> {
        let len = self.len.context("cannot trim end of unbounded PWL")?;
        if len == 1 {
            return Ok(None);
        }
        self.len = Some(len - 1);
        Ok(Some(self))
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
struct Part {
    start: u64,
    view: View,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
enum Node {
    Run(Vec<Knot>),
    Sequence(Vec<Part>),
    Cycle { body: View, period: f64 },
}

// A valid infinite sequence may extend beyond the physical numeric horizon.
// Distinguish that ordered upper sentinel from a malformed program reference.
#[derive(Debug)]
struct TimeHorizon;

impl std::fmt::Display for TimeHorizon {
    fn fmt(&self, out: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        out.write_str("PWL event time exceeds representable cycle or coordinate range")
    }
}

impl std::error::Error for TimeHorizon {}

fn time_sum(left: f64, right: f64) -> Result<f64> {
    let time = left + right;
    if time.is_finite() {
        Ok(time)
    } else {
        Err(TimeHorizon.into())
    }
}

fn cycle_offset(cycle: u64, period: f64) -> Result<f64> {
    ensure!(
        period.is_finite() && period > 0.,
        "invalid PWL cycle period"
    );
    if cycle > 1_u64 << 53 {
        return Err(TimeHorizon.into());
    }
    #[expect(
        clippy::cast_precision_loss,
        reason = "cycle index is checked within the exact f64 integer range"
    )]
    let offset = cycle as f64 * period;
    if offset.is_finite() {
        Ok(offset)
    } else {
        Err(TimeHorizon.into())
    }
}

fn sample(nodes: &[Node], mut view: View, mut index: u64) -> Result<Knot> {
    let mut offset = 0.;
    let mut parent = nodes.len();
    loop {
        ensure!(
            view.node < parent,
            "invalid or cyclic PWL program reference"
        );
        ensure!(
            view.len.is_none_or(|len| index < len),
            "PWL index outside view"
        );
        index = index
            .checked_add(view.start)
            .context("PWL index overflow")?;
        ensure!(view.offset.is_finite(), "invalid PWL placement offset");
        offset = time_sum(offset, view.offset)?;
        parent = view.node;
        match nodes.get(view.node).context("missing PWL program node")? {
            Node::Run(knots) => {
                let mut knot = *knots
                    .get(usize::try_from(index)?)
                    .context("PWL knot index outside run")?;
                ensure!(
                    knot.time.is_finite() && knot.left.is_finite() && knot.right.is_finite(),
                    "nonfinite PWL knot"
                );
                knot.time = time_sum(knot.time, offset)?;
                return Ok(knot);
            }
            Node::Sequence(parts) => {
                let upper = parts.partition_point(|part| part.start <= index);
                let part = parts
                    .get(upper.checked_sub(1).context("invalid PWL sequence")?)
                    .context("missing PWL sequence part")?;
                index -= part.start;
                view = part.view;
            }
            Node::Cycle { body, period } => {
                let len = body
                    .len
                    .filter(|len| *len > 0)
                    .context("invalid PWL cycle body")?;
                offset = time_sum(offset, cycle_offset(index / len, *period)?)?;
                index %= len;
                view = *body;
            }
        }
    }
}

fn before(nodes: &[Node], root: View, index: u64, time: f64) -> Result<bool> {
    match sample(nodes, root, index) {
        Ok(knot) => Ok(knot.time < time),
        Err(error) if error.is::<TimeHorizon>() => Ok(false),
        Err(error) => Err(error),
    }
}

impl PwlProgram {
    /// Number of logical knots, absent for an unbounded stream.
    #[must_use = "logical length determines whether iteration can terminate"]
    pub const fn logical_knots(&self) -> Option<u64> {
        self.root.len
    }

    /// Number of stored nodes, independent of repetition count.
    #[must_use = "the stored node count measures compressed program size"]
    pub const fn stored_nodes(&self) -> usize {
        self.nodes.len()
    }

    /// Retrieve a physical knot by logical index.
    ///
    /// # Errors
    /// Invalid program reference or an unrepresentable physical time.
    pub fn knot(&self, index: u64) -> Result<Option<Knot>> {
        if self.root.len.is_some_and(|len| index >= len) {
            return Ok(None);
        }
        let knot = sample(&self.nodes, self.root, index)?;
        if let Some(previous) = index.checked_sub(1) {
            let previous = sample(&self.nodes, self.root, previous)?;
            ensure!(
                previous.time < knot.time,
                "PWL events are not distinguishable at this time"
            );
        }
        Ok(Some(knot))
    }

    /// Logical index of the first knot at or after a time.
    ///
    /// # Errors
    /// Invalid time or an unrepresentable event index.
    pub fn lower_bound(&self, time: f64) -> Result<u64> {
        ensure!(time.is_finite(), "nonfinite PWL query time");
        let mut high = if let Some(len) = self.root.len {
            len
        } else {
            let mut end = 1_u64;
            loop {
                if !before(&self.nodes, self.root, end - 1, time)? {
                    break;
                }
                ensure!(end < u64::MAX, "PWL query exceeds logical index range");
                end = end.saturating_mul(2);
            }
            end
        };
        let mut low = 0;
        while low < high {
            let middle = low + (high - low) / 2;
            if before(&self.nodes, self.root, middle, time)? {
                low = middle + 1;
            } else {
                high = middle;
            }
        }
        // A horizon sentinel can bound the search but cannot be returned
        // as a physical event. Validate the selected logical index.
        self.knot(low)?;
        Ok(low)
    }

    /// Neighboring knots for the requested side of an exact event.
    ///
    /// # Errors
    /// Invalid time or an unrepresentable event index.
    pub fn interval(&self, time: f64, right: bool) -> Result<(Option<Knot>, Option<Knot>)> {
        let mut upper = self.lower_bound(time)?;
        let next = self.knot(upper)?;
        if right && next.is_some_and(|knot| knot.is_at(time)) {
            upper = upper.checked_add(1).context("PWL event index overflow")?;
        }
        let before = upper
            .checked_sub(1)
            .map(|index| self.knot(index))
            .transpose()?
            .flatten();
        Ok((before, self.knot(upper)?))
    }

    /// Evaluate the piecewise-linear waveform with exact event sidedness.
    ///
    /// # Errors
    /// Invalid program, time, or unrepresentable forcing.
    pub fn value_at(&self, time: f64, right: bool) -> Result<f64> {
        let value = match self.interval(time, right)? {
            (None, Some(next)) => next.left,
            (Some(previous), None) => previous.right,
            (Some(previous), Some(next)) => {
                let span = next.time - previous.time;
                let fraction = if span.is_finite() {
                    (time - previous.time) / span
                } else {
                    previous.time.mul_add(-0.5, time * 0.5)
                        / previous.time.mul_add(-0.5, next.time * 0.5)
                };
                affine(previous.right, next.left, fraction)
            }
            (None, None) => anyhow::bail!("empty PWL program"),
        };
        ensure!(value.is_finite(), "nonfinite PWL value");
        Ok(value)
    }
}

#[derive(Default)]
pub(super) struct Builder {
    nodes: Vec<Node>,
}

impl Builder {
    fn push(&mut self, node: Node, len: Option<u64>) -> View {
        let view = View {
            node: self.nodes.len(),
            start: 0,
            len,
            offset: 0.,
        };
        self.nodes.push(node);
        view
    }

    pub(super) fn first(&self, view: View) -> Result<Knot> {
        sample(&self.nodes, view, 0)
    }

    pub(super) fn last(&self, view: View) -> Result<Option<Knot>> {
        view.len
            .map(|len| sample(&self.nodes, view, len - 1))
            .transpose()
    }

    pub(super) fn run(&mut self, knots: Vec<Knot>) -> Result<View> {
        ensure!(!knots.is_empty(), "empty PWL run");
        ensure!(
            knots.iter().all(|knot| knot.time.is_finite()
                && knot.left.is_finite()
                && knot.right.is_finite())
                && knots.windows(2).all(|pair| pair[0].time < pair[1].time),
            "invalid PWL run"
        );
        let len = u64::try_from(knots.len())?;
        Ok(self.push(Node::Run(knots), Some(len)))
    }

    pub(super) fn sequence(&mut self, views: Vec<View>) -> Result<View> {
        if let [view] = views.as_slice() {
            return Ok(*view);
        }
        ensure!(!views.is_empty(), "empty PWL sequence");
        let mut parts = Vec::with_capacity(views.len());
        let mut len = Some(0_u64);
        let mut previous: Option<Knot> = None;
        for view in views {
            let start = len.context("PWL section follows an unbounded section")?;
            let first = self.first(view)?;
            ensure!(
                previous.is_none_or(|last| last.time < first.time),
                "PWL sections overlap"
            );
            previous = self.last(view)?;
            len = view
                .len
                .map(|count| {
                    start
                        .checked_add(count)
                        .context("PWL logical length overflow")
                })
                .transpose()?;
            parts.push(Part { start, view });
        }
        Ok(self.push(Node::Sequence(parts), len))
    }

    pub(super) fn repeat(&mut self, body: View, period: f64, count: Option<u64>) -> Result<View> {
        ensure!(
            period.is_finite() && period > 0.,
            "invalid PWL repeat period"
        );
        let body_len = body.len.context("cannot repeat an unbounded PWL body")?;
        ensure!(count != Some(0), "empty PWL repeat");
        let first = self.first(body)?;
        let last = self.last(body)?.context("missing PWL body end")?;
        ensure!(first.time + period > last.time, "overlapping PWL cycles");
        let len = count
            .map(|count| {
                body_len
                    .checked_mul(count)
                    .context("PWL logical length overflow")
            })
            .transpose()?;
        let view = self.push(Node::Cycle { body, period }, len);
        self.last(view)?;
        Ok(view)
    }

    pub(super) fn finish(self, root: View) -> PwlProgram {
        PwlProgram {
            nodes: self.nodes,
            root,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{Builder, Knot, cycle_offset};

    #[test]
    fn exact_event_identity_preserves_signed_zero_and_adjacent_times() -> anyhow::Result<()> {
        let first = Knot {
            time: -0.,
            left: 1.,
            right: 2.,
        };
        let second = Knot {
            time: 1.,
            left: 3.,
            right: 4.,
        };
        let third = Knot {
            time: 1_f64.next_up(),
            left: 5.,
            right: 6.,
        };
        let mut builder = Builder::default();
        let root = builder.run(vec![first, second, third])?;
        let program = builder.finish(root);
        assert_eq!(program.interval(0., false)?, (None, Some(first)));
        assert_eq!(program.interval(0., true)?, (Some(first), Some(second)));
        assert_eq!(program.interval(1., true)?, (Some(second), Some(third)));
        assert_eq!(
            program.interval(third.time, false)?,
            (Some(second), Some(third))
        );
        assert_eq!(program.interval(third.time, true)?, (Some(third), None));
        assert!(!first.is_at(f64::NAN));
        Ok(())
    }

    #[test]
    fn cycle_index_rejects_unrepresentable_time_coordinates() -> anyhow::Result<()> {
        assert_eq!(
            cycle_offset(1_u64 << 53, 1.)?.to_bits(),
            9_007_199_254_740_992_f64.to_bits()
        );
        assert!(cycle_offset((1_u64 << 53) + 1, 1.).is_err());
        assert!(cycle_offset(1, 0.).is_err());
        assert!(cycle_offset(2, f64::MAX).is_err());
        Ok(())
    }
}
