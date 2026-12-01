//! Physical static contributions before cancellation.
//!
//! A signed net residual alone loses the magnitude of opposing physical
//! currents, heat flows, or terms in an owned constitutive equation. The
//! immutable layout identifies each term independently of circuit bindings;
//! its values are evaluated alongside the ordinary residual and Jacobian.

use crate::{
    Equation, EquationKind, Error, Result,
    derivative::{BoundPattern, Pattern, Patterns},
};

/// One oriented contribution in descriptor-coordinate order.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Incidence {
    /// Equal and opposite electrical current or heat flow.
    Branch { positive: usize, negative: usize },
    /// A heat source/sink or one term of an owned constitutive equation.
    Owned { row: usize },
}

impl Incidence {
    /// Construct an oriented physical branch in local row order.
    #[must_use = "the branch specifies the contribution's incidence"]
    pub const fn branch(positive: usize, negative: usize) -> Self {
        Self::Branch { positive, negative }
    }

    /// Bind an individual physical contribution. Coincident endpoints
    /// vanish before either residual accumulation or magnitude measurement.
    /// An existing local row bound to None represents a fixed reference.
    /// A missing local row is an error. The lookup permits allocation-free
    /// binding through the consumer's existing node map.
    ///
    /// # Errors
    /// Invalid local row index or nonfinite evaluated value.
    pub fn bind<T: Copy + Eq>(
        self,
        binding: impl Fn(usize) -> Option<Option<T>>,
        value: f64,
    ) -> Result<[Option<(T, f64)>; 2]> {
        if !value.is_finite() {
            return Err(Error::Domain("nonfinite physical contribution".into()));
        }
        let bound = |row| binding(row).ok_or(Error::Shape("physical contribution binding"));
        match self {
            Self::Branch { positive, negative } => {
                let p = bound(positive)?;
                let n = bound(negative)?;
                if p == n {
                    Ok([None, None])
                } else {
                    Ok([p.map(|row| (row, value)), n.map(|row| (row, -value))])
                }
            }
            Self::Owned { row } => Ok([bound(row)?.map(|row| (row, value)), None]),
        }
    }
}

/// Absolute tolerance mapping for an evaluated residual row.
///
/// Scaling a
/// constitutive equation must scale its absolute tolerance by the same
/// factor. A family-owned floor is stated in that equation's actual units,
/// not an electrical tolerance applied to a temperature or charge.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum AbsoluteTolerance {
    /// Amperes multiplied by a physical equation normalization.
    Current { factor: f64 },
    /// Volts multiplied by a physical equation normalization.
    Voltage { factor: f64 },
    /// Family-defined absolute residual tolerance in the equation's units.
    Physical { floor: f64 },
}

impl AbsoluteTolerance {
    /// Unscaled electrical KCL.
    pub const KCL: Self = Self::Current { factor: 1. };

    fn valid(self, kind: EquationKind) -> bool {
        match (kind, self) {
            (EquationKind::Electrical, Self::Current { factor }) => {
                factor.to_bits() == 1_f64.to_bits()
            }
            (EquationKind::Internal, Self::Current { factor } | Self::Voltage { factor }) => {
                factor.is_finite() && factor > 0.
            }
            (EquationKind::Thermal | EquationKind::Internal, Self::Physical { floor }) => {
                floor.is_finite() && floor >= 0.
            }
            _ => false,
        }
    }

    /// Convert the consumer's electrical absolute tolerances to this row.
    ///
    /// # Errors
    /// Invalid or unrepresentable tolerance.
    pub fn absolute(self, current: f64, voltage: f64) -> Result<f64> {
        if !current.is_finite() || current < 0. || !voltage.is_finite() || voltage < 0. {
            return Err(Error::Domain("invalid absolute tolerance".into()));
        }
        let value = match self {
            Self::Current { factor } if factor.is_finite() && factor > 0. => current * factor,
            Self::Voltage { factor } if factor.is_finite() && factor > 0. => voltage * factor,
            Self::Physical { floor } => floor,
            _ => return Err(Error::Domain("invalid physical tolerance mapping".into())),
        };
        if !value.is_finite() || value < 0. {
            return Err(Error::Domain("unrepresentable absolute tolerance".into()));
        }
        Ok(value)
    }
}

/// Electrical coordinates are either the entire contiguous equation space
/// or an ordered subset of it. The dense case requires no ordinal lookup.
#[derive(Clone, Debug, Eq, PartialEq)]
enum ElectricalRows {
    All,
    Subset(Vec<usize>),
}

impl ElectricalRows {
    fn new(kinds: &[EquationKind]) -> Result<Self> {
        if kinds.iter().all(|kind| *kind == EquationKind::Electrical) {
            return Ok(Self::All);
        }
        Ok(Self::Subset(indices(kinds, EquationKind::Electrical)?))
    }
}

fn indices(kinds: &[EquationKind], target: EquationKind) -> Result<Vec<usize>> {
    let count = kinds.iter().filter(|&&kind| kind == target).count();
    let mut rows = Vec::new();
    rows.try_reserve_exact(count)
        .map_err(|_| Error::Allocation)?;
    rows.extend(
        kinds
            .iter()
            .enumerate()
            .filter_map(|(i, &kind)| (kind == target).then_some(i)),
    );
    Ok(rows)
}

/// Validated, immutable contribution incidence. Build once per artifact;
/// both scalar and batched points can then use the same fixed term order.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct Layout {
    terms: Vec<Incidence>,
    kinds: Vec<EquationKind>,
    electrical: ElectricalRows,
    thermal: Vec<usize>,
    rows: Vec<Vec<(usize, bool)>>,
    conductance: BoundPattern,
    capacitance: BoundPattern,
    admittance: Option<BoundPattern>,
}

impl Layout {
    /// Construct a layout. A row with no terms declares a known-zero
    /// static residual (for example a purely capacitive terminal).
    ///
    /// # Errors
    /// Out-of-range rows, mixed domains, nonconserving electrical incidence
    /// or allocation failure.
    pub fn new(equations: &[Equation], terms: Vec<Incidence>, patterns: Patterns) -> Result<Self> {
        let mut rows = Vec::new();
        rows.try_reserve_exact(equations.len())
            .map_err(|_| Error::Allocation)?;
        rows.resize_with(equations.len(), Vec::new);
        let mut kinds = Vec::new();
        kinds
            .try_reserve_exact(equations.len())
            .map_err(|_| Error::Allocation)?;
        kinds.extend(equations.iter().map(|equation| equation.kind));
        let kind = |row| {
            kinds
                .get(row)
                .copied()
                .ok_or(Error::Schema("physical contribution row"))
        };
        for (index, &term) in terms.iter().enumerate() {
            let mut add = |row: usize, negative| -> Result<()> {
                let entries = rows
                    .get_mut(row)
                    .ok_or(Error::Schema("physical contribution row"))?;
                entries.try_reserve(1).map_err(|_| Error::Allocation)?;
                entries.push((index, negative));
                Ok(())
            };
            match term {
                Incidence::Branch { positive, negative } => {
                    let domain = kind(positive)?;
                    if positive == negative
                        || domain == EquationKind::Internal
                        || kind(negative)? != domain
                    {
                        return Err(Error::Schema("physical branch domain or incidence"));
                    }
                    add(positive, false)?;
                    add(negative, true)?;
                }
                Incidence::Owned { row } => {
                    if kind(row)? == EquationKind::Electrical {
                        return Err(Error::Schema(
                            "electrical contribution must conserve current",
                        ));
                    }
                    add(row, false)?;
                }
            }
        }
        let electrical = ElectricalRows::new(&kinds)?;
        let thermal = indices(&kinds, EquationKind::Thermal)?;
        let conductance = BoundPattern::new(patterns.conductance, &kinds)?;
        let capacitance = BoundPattern::new(patterns.capacitance, &kinds)?;
        let admittance = patterns
            .admittance
            .map(|pattern| BoundPattern::new(pattern, &kinds))
            .transpose()?;
        Ok(Self {
            terms,
            kinds,
            electrical,
            thermal,
            rows,
            conductance,
            capacitance,
            admittance,
        })
    }

    /// Declare complete dense F/Q matrices explicitly, with an optional
    /// separate dense AC law. No structural inference from numerical values.
    ///
    /// # Errors
    /// Invalid contribution incidence, derivative dimensions or allocation.
    pub fn dense(equations: &[Equation], terms: Vec<Incidence>, explicit_ac: bool) -> Result<Self> {
        Self::new(
            equations,
            terms,
            Patterns::dense(equations.len(), explicit_ac)?,
        )
    }

    /// The immutable static Jacobian slot order.
    #[must_use = "the derivative pattern defines output slot order"]
    pub const fn conductance(&self) -> &Pattern {
        self.conductance.pattern()
    }

    /// The immutable storage Jacobian slot order.
    #[must_use = "the derivative pattern defines output slot order"]
    pub const fn capacitance(&self) -> &Pattern {
        self.capacitance.pattern()
    }

    /// The optional explicit complex admittance slot order.
    #[must_use = "the derivative pattern defines output slot order"]
    pub fn admittance(&self) -> Option<&Pattern> {
        self.admittance.as_ref().map(BoundPattern::pattern)
    }

    pub(crate) fn balanced_conductance(&self, values: &[f64]) -> bool {
        self.conductance
            .balanced(values, |matrix| self.balanced_matrix(matrix))
    }

    pub(crate) fn balanced_capacitance(&self, values: &[f64]) -> bool {
        self.capacitance
            .balanced(values, |matrix| self.balanced_matrix(matrix))
    }

    pub(crate) fn balanced_admittance(&self, values: &[f64]) -> bool {
        self.admittance
            .as_ref()
            .is_some_and(|pattern| pattern.balanced(values, |matrix| self.balanced_matrix(matrix)))
    }

    pub(crate) fn matches(&self, equations: &[Equation]) -> bool {
        self.kinds.len() == equations.len()
            && self
                .kinds
                .iter()
                .zip(equations)
                .all(|(&kind, equation)| kind == equation.kind)
    }

    pub(crate) fn thermal_rows(&self) -> &[usize] {
        &self.thermal
    }

    /// Check electrical KCL or charge conservation without rediscovering
    /// coordinate roles. Input dimensions and finiteness are checked by the
    /// enclosing point contract.
    pub(crate) fn balanced_vector(&self, values: &[f64]) -> bool {
        match &self.electrical {
            ElectricalRows::All => crate::balanced(values.iter().copied()),
            ElectricalRows::Subset(rows) => crate::balanced(rows.iter().map(|&row| values[row])),
        }
    }

    /// Both column conservation and row reference invariance are necessary,
    /// including derivatives between different physical domains. Preserve
    /// the original row/column and term traversal order and scaled sum.
    pub(crate) fn balanced_matrix(&self, matrix: &[f64]) -> bool {
        let n = self.kinds.len();
        if n == 0 {
            return true;
        }
        match &self.electrical {
            ElectricalRows::All => {
                (0..n).all(|column| crate::balanced(matrix[column..].iter().step_by(n).copied()))
                    && matrix
                        .chunks_exact(n)
                        .all(|row| crate::balanced(row.iter().copied()))
            }
            ElectricalRows::Subset(rows) => {
                (0..n)
                    .all(|column| crate::balanced(rows.iter().map(|&row| matrix[row * n + column])))
                    && matrix
                        .chunks_exact(n)
                        .all(|row| crate::balanced(rows.iter().map(|&column| row[column])))
            }
        }
    }

    /// Fixed local incidence order for one lane's evaluated values.
    #[must_use = "the immutable incidence order determines the evaluated term slots"]
    pub fn terms(&self) -> &[Incidence] {
        &self.terms
    }

    /// Check complete finite values, physical tolerance units, and agreement
    /// of the contribution sum with the supplied static residual. Uses the
    /// precomputed row incidence and performs no allocation. The numerical
    /// agreement check is a scaled conservation check, not a Newton
    /// convergence criterion.
    ///
    /// # Errors
    /// Incomplete point, invalid units or inconsistent residual.
    pub fn validate_point(
        &self,
        residual: &[f64],
        values: &[f64],
        tolerances: &[AbsoluteTolerance],
    ) -> Result<()> {
        if values.len() != self.terms.len()
            || residual.len() != self.rows.len()
            || tolerances.len() != self.rows.len()
        {
            return Err(Error::Shape("physical contribution dimensions"));
        }
        if residual.iter().any(|value| !value.is_finite()) {
            return Err(Error::Domain(
                "incomplete physical contribution or invalid tolerance".into(),
            ));
        }
        self.validate_contributions(residual, values, tolerances)
    }

    // The point validator has already established shape and finite static F.
    pub(crate) fn validate_contributions(
        &self,
        residual: &[f64],
        values: &[f64],
        tolerances: &[AbsoluteTolerance],
    ) -> Result<()> {
        if values.iter().any(|value| !value.is_finite())
            || tolerances
                .iter()
                .zip(&self.kinds)
                .any(|(tolerance, &kind)| !tolerance.valid(kind))
        {
            return Err(Error::Domain(
                "incomplete physical contribution or invalid tolerance".into(),
            ));
        }
        for (&net, terms) in residual.iter().zip(&self.rows) {
            let signed = terms.iter().map(|&(index, negative)| {
                let value = values[index];
                if negative { -value } else { value }
            });
            if !crate::balanced(signed.chain(std::iter::once(-net))) {
                return Err(Error::Conservation);
            }
        }
        Ok(())
    }
}

/// Borrowed physical contributions of one evaluated lane.
///
/// These are written by the constitutive evaluator alongside F and G.
/// The descriptor fixes the term order; incomplete writes are rejected.
pub struct Output<'a> {
    pub values: &'a mut [f64],
    pub tolerances: &'a mut [AbsoluteTolerance],
}

impl Output<'_> {
    pub(crate) fn reset(&mut self) {
        self.values.fill(f64::NAN);
        self.tolerances
            .fill(AbsoluteTolerance::Physical { floor: f64::NAN });
    }

    /// Initialize ordinary electrical KCL tolerance mappings.
    ///
    /// Kernels with owned or thermal rows must replace those mappings with
    /// the appropriate physical normalization before returning the point.
    pub fn electrical(&mut self) {
        self.tolerances.fill(AbsoluteTolerance::KCL);
    }

    /// Write one contribution in descriptor order.
    ///
    /// # Errors
    /// The term index is outside the allocated output.
    pub fn set(&mut self, index: usize, value: f64) -> Result<()> {
        *self
            .values
            .get_mut(index)
            .ok_or(Error::Shape("physical contribution slot"))? = value;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Binding;

    fn equation(name: &str, kind: EquationKind) -> Equation {
        Equation {
            name: name.into(),
            kind,
            binding: Binding::Hidden,
        }
    }

    #[test]
    fn hidden_balance_retains_opposing_currents() -> Result<()> {
        let equations = [
            equation("external", EquationKind::Electrical),
            equation("prime", EquationKind::Electrical),
            equation("source", EquationKind::Electrical),
        ];
        let layout = Layout::dense(
            &equations,
            vec![
                Incidence::Branch {
                    positive: 0,
                    negative: 1,
                },
                Incidence::Branch {
                    positive: 1,
                    negative: 2,
                },
            ],
            false,
        )?;
        let values = [1., 1.];
        layout.validate_point(&[1., 0., -1.], &values, &[AbsoluteTolerance::KCL; 3])?;
        assert_eq!(
            layout.terms()[0].bind(|row| [Some(0), Some(1), None].get(row).copied(), values[0])?,
            [Some((0, 1.)), Some((1, -1.))]
        );
        assert_eq!(
            layout.terms()[1].bind(|row| [Some(0), Some(1), None].get(row).copied(), values[1])?,
            [Some((1, 1.)), None]
        );
        assert_eq!(
            layout.terms()[0].bind(|row| [Some(0), Some(0), None].get(row).copied(), values[0])?,
            [None, None]
        );
        assert!(
            layout
                .validate_point(
                    &[1., 0., -1.],
                    &[1., f64::NAN],
                    &[AbsoluteTolerance::KCL; 3]
                )
                .is_err()
        );
        assert!(
            layout
                .validate_point(&[1., 0., -1.], &[1., 0.9], &[AbsoluteTolerance::KCL; 3])
                .is_err()
        );
        Ok(())
    }

    #[test]
    fn thermal_and_normalized_internal_terms_keep_their_units() -> Result<()> {
        let equations = [
            equation("junction", EquationKind::Thermal),
            equation("case", EquationKind::Thermal),
            equation("recovery", EquationKind::Internal),
        ];
        let layout = Layout::dense(
            &equations,
            vec![
                Incidence::Branch {
                    positive: 0,
                    negative: 1,
                },
                Incidence::Owned { row: 0 },
                Incidence::Owned { row: 1 },
                Incidence::Owned { row: 2 },
                Incidence::Owned { row: 2 },
            ],
            false,
        )?;
        let tolerance = [
            AbsoluteTolerance::Physical { floor: 0. },
            AbsoluteTolerance::Physical { floor: 0. },
            AbsoluteTolerance::Current { factor: 0.125 },
        ];
        layout.validate_point(&[0., 0., 0.], &[3., -3., 3., 0.125, -0.125], &tolerance)?;
        assert_eq!(tolerance[2].absolute(8e-12, 1e-6)?, 1e-12);
        assert!(
            layout
                .validate_point(
                    &[0., 0., 0.],
                    &[3., -3., 3., 0.125, -0.125],
                    &[AbsoluteTolerance::KCL; 3]
                )
                .is_err()
        );
        assert!(
            Layout::dense(
                &equations,
                vec![Incidence::Branch {
                    positive: 0,
                    negative: 2
                }],
                false
            )
            .is_err()
        );
        Ok(())
    }
    #[test]
    fn prebound_roles_match_reference_traversal_with_extreme_and_interleaved_domains() -> Result<()>
    {
        for width in [2, 3, 7, 10, 64] {
            for mixed in [false, true] {
                let equations: Vec<_> = (0..width)
                    .map(|row| {
                        let kind = if mixed {
                            match row % 4 {
                                1 => EquationKind::Thermal,
                                3 => EquationKind::Internal,
                                _ => EquationKind::Electrical,
                            }
                        } else {
                            EquationKind::Electrical
                        };
                        equation(&format!("x{row}"), kind)
                    })
                    .collect();
                let layout = Layout::dense(&equations, Vec::new(), false)?;
                let electrical = || {
                    equations
                        .iter()
                        .enumerate()
                        .filter(|(_, row)| row.kind == EquationKind::Electrical)
                        .map(|(index, _)| index)
                };
                let mut values = vec![0.; width];
                let mut matrix = vec![0.; width * width];
                let first = 0;
                let last = electrical()
                    .next_back()
                    .ok_or(Error::Shape("test electrical rows"))?;
                for value in [
                    f64::from_bits(1),
                    f64::MIN_POSITIVE,
                    1e-100,
                    1.,
                    1e100,
                    f64::MAX,
                ] {
                    values.fill(0.);
                    matrix.fill(0.);
                    if first != last {
                        values[first] = value;
                        values[last] = -value;
                        for (row, sign) in [(first, 1.), (last, -1.)] {
                            matrix[row * width + first] = sign * value;
                            matrix[row * width + last] = -sign * value;
                        }
                    }
                    assert!(layout.balanced_vector(&values));
                    assert!(layout.balanced_matrix(&matrix));
                    // Include both electrical and cross-domain violations,
                    // separately exercising column conservation and row gauge.
                    for row in (0..width).step_by((width / 8).max(1)) {
                        for column in (0..width).step_by((width / 8).max(1)) {
                            let index = row * width + column;
                            let previous = matrix[index];
                            matrix[index] = if previous == 0. { value } else { 0. };
                            let expected = (0..width).all(|c| {
                                crate::balanced(electrical().map(|r| matrix[r * width + c]))
                            }) && (0..width).all(|r| {
                                crate::balanced(electrical().map(|c| matrix[r * width + c]))
                            });
                            assert_eq!(
                                layout.balanced_matrix(&matrix),
                                expected,
                                "{width} {mixed} {row} {column} {value:e}"
                            );
                            matrix[index] = previous;
                        }
                    }
                }
            }
        }
        Ok(())
    }
}
