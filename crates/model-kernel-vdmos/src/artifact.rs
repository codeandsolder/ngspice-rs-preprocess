//! VDMOS producer for the shared native equation contract.
//!
//! Converts the existing constitutive laws into conservative generalized
//! residual/storage rows. Circuit node assignment and integration remain
//! outside the model; no source strings are interpreted here.

use std::sync::Arc;

use model_kernel_api::{
    ABI_VERSION, Artifact, Binding, Capability, Descriptor, Equation, EquationKind, Error, Kernel,
    Parameter, Point, Result,
    derivative::{Pattern, Patterns},
    noise::{Injection, Sink, Source},
    residual::{AbsoluteTolerance, Incidence, Layout as ResidualLayout},
    taylor::{
        MAX_ORDER, TaylorCapability, TaylorInput, TaylorPoint,
        arithmetic::{Scalar, Series},
    },
    trial::{TrialCapabilities, TrialPolicy, TrialReference},
};

use super::{Bias, Conductance, Evaluation, Instance, PreparedInstance, PreparedModel};

mod trial;

// Three exposed electrical, two exposed thermal, four internal electrical,
// and one internal relaxation coordinate; all optional nodes are coalesced
// before creating the descriptor.
const MAX_ROWS: usize = 10;

#[derive(Clone, Copy, Debug)]
struct Layout {
    external: [usize; 3],
    intrinsic: [usize; 3],
    diode: usize,
    thermal: Option<[usize; 2]>,
    recovery: Option<usize>,
    width: usize,
}

impl Layout {
    fn residual(self, equations: &[Equation], quasi_saturation: bool) -> Result<ResidualLayout> {
        let [drain, _, source] = self.intrinsic;
        let [de, _, se] = self.external;
        let mut terms = vec![Incidence::branch(drain, source)];
        if let Some(row) = self.recovery {
            terms.extend([Incidence::Owned { row }; 2]);
        }
        terms.push(Incidence::branch(self.diode, de));
        if self.recovery.is_some() {
            terms.push(Incidence::branch(self.diode, de));
        }
        let series = [
            (self.external[0], self.intrinsic[0], true),
            (self.external[1], self.intrinsic[1], false),
            (self.external[2], self.intrinsic[2], true),
            (self.external[2], self.diode, true),
        ];
        for (outer, inner, _) in series {
            if outer != inner {
                terms.push(Incidence::branch(outer, inner));
            }
        }
        terms.push(Incidence::branch(de, se));
        if let Some([junction, case]) = self.thermal {
            terms.push(Incidence::branch(junction, case));
            // Channel and diode power, then each dissipating series edge.
            terms.extend([Incidence::Owned { row: junction }; 2]);
            for (outer, inner, dissipates) in series {
                if outer != inner && dissipates {
                    terms.push(Incidence::Owned { row: junction });
                }
            }
            terms.push(Incidence::Owned { row: case });
        }
        ResidualLayout::new(equations, terms, self.patterns(quasi_saturation)?)
    }

    // Structural support follows the arguments of the constitutive laws,
    // not their current numerical derivatives. Include the union of both
    // channel directions, all diode regions and all admitted temperatures.
    fn patterns(self, quasi_saturation: bool) -> Result<Patterns> {
        let [drain, gate, source] = self.intrinsic;
        let [de, ge, se] = self.external;
        let body = self.diode;
        let temperature = self.thermal.map(|[junction, _]| junction);
        let mut g = Support::default();
        let mut c = Support::default();
        let channel = [drain, gate, source].into_iter().chain(temperature);
        g.branch(drain, source, channel.clone());
        let diode = [body, de].into_iter().chain(temperature);
        g.branch(body, de, diode.clone().chain(self.recovery));
        c.branch(body, de, diode.clone());
        // Gate charges depend on terminal voltage only, not temperature.
        c.branch(gate, source, [gate, source]);
        c.branch(gate, drain, [gate, drain]);
        if let Some(recovery) = self.recovery {
            g.row(recovery, diode.clone().chain([recovery]));
            c.row(recovery, std::iter::once(recovery).chain(temperature));
        }
        let mut heat_support = Support::mask(channel.chain(diode));
        for (outer, inner, dissipates, quasi) in [
            (de, drain, true, quasi_saturation),
            (ge, gate, false, false),
            (se, source, true, false),
            (se, body, true, false),
        ] {
            if outer == inner {
                continue;
            }
            // Only drain conductance has external Vds dependence. Its
            // forward quasi-saturation branch may also be disabled at bias.
            let dependencies = [outer, inner]
                .into_iter()
                .chain(temperature)
                .chain(quasi.then_some([de, se]).into_iter().flatten());
            g.branch(outer, inner, dependencies.clone());
            if dissipates {
                heat_support |= Support::mask(dependencies);
            }
        }
        g.branch(de, se, [de, se]);
        if let Some([junction, case]) = self.thermal {
            g.branch(junction, case, [junction, case]);
            g.rows[junction] |= heat_support;
            g.row(case, [case]);
            c.row(junction, [junction]);
        }
        Ok(Patterns {
            conductance: g.pattern(self.width)?,
            capacitance: c.pattern(self.width)?,
            admittance: None,
        })
    }

    fn new(model: &PreparedModel, self_heating: bool) -> (Self, Vec<Equation>) {
        let mut equations = Vec::with_capacity(MAX_ROWS);
        let mut add = |name: &str, kind, binding| {
            let index = equations.len();
            equations.push(Equation {
                name: name.into(),
                kind,
                binding,
            });
            index
        };
        let external = ["drain", "gate", "source"]
            .map(|name| add(name, EquationKind::Electrical, Binding::Terminal));
        let thermal = self_heating.then(|| {
            ["junction", "case"].map(|name| add(name, EquationKind::Thermal, Binding::Terminal))
        });
        let series = model.parameters().series;
        let mut inner = |index, name, resistance: f64| {
            if resistance > 0. {
                add(name, EquationKind::Electrical, Binding::Hidden)
            } else {
                index
            }
        };
        let intrinsic = [
            inner(external[0], "drain_prime", series.rd),
            inner(external[1], "gate_prime", series.rg),
            inner(external[2], "source_prime", series.rs),
        ];
        let diode = inner(external[2], "body_prime", series.rb);
        let d = model.parameters().diode;
        let recovery = (d.tt > 0. && d.vp > 0.)
            .then(|| add("recovery", EquationKind::Internal, Binding::Hidden));
        let width = equations.len();
        (
            Self {
                external,
                intrinsic,
                diode,
                thermal,
                recovery,
                width,
            },
            equations,
        )
    }
}

// A small construction-only support bitmap also coalesces aliased nodes.
#[derive(Default)]
struct Support {
    rows: [u16; MAX_ROWS],
}

impl Support {
    fn mask(columns: impl IntoIterator<Item = usize>) -> u16 {
        columns
            .into_iter()
            .fold(0, |mask, column| mask | (1 << column))
    }

    fn row(&mut self, row: usize, columns: impl IntoIterator<Item = usize>) {
        self.rows[row] |= Self::mask(columns);
    }

    fn branch(
        &mut self,
        positive: usize,
        negative: usize,
        columns: impl IntoIterator<Item = usize>,
    ) {
        if positive != negative {
            let mask = Self::mask(columns);
            self.rows[positive] |= mask;
            self.rows[negative] |= mask;
        }
    }

    fn pattern(&self, width: usize) -> Result<Pattern> {
        Pattern::sparse(
            width,
            self.rows[..width]
                .iter()
                .enumerate()
                .flat_map(|(row, &mask)| {
                    (0..width)
                        .filter(move |&column| mask & (1 << column) != 0)
                        .map(move |column| (row, column))
                }),
        )
    }
}

/// Prebound row-major slot groups; no searches or coordinate division in
/// scalar or Taylor stamping. The descriptor owns the same canonical order.
#[derive(Debug)]
struct Slots {
    offsets: [usize; MAX_ROWS + 1],
    columns: Vec<usize>,
}

impl Slots {
    fn bind(pattern: &Pattern) -> Result<Self> {
        let mut columns = Vec::new();
        columns
            .try_reserve_exact(pattern.slots())
            .map_err(|_| Error::Allocation)?;
        let mut offsets = [0; MAX_ROWS + 1];
        for (row, column) in pattern.coordinates() {
            offsets[row + 1] += 1;
            columns.push(column);
        }
        for row in 1..offsets.len() {
            offsets[row] += offsets[row - 1];
        }
        Ok(Self { offsets, columns })
    }

    fn row<S: Scalar>(
        &self,
        row: usize,
        term: &Differential<S>,
    ) -> (std::ops::Range<usize>, &[usize]) {
        let range = self.offsets[row]..self.offsets[row + 1];
        let columns = &self.columns[range.clone()];
        // Assert the analytic support proof on every debug evaluation,
        // including higher-order Taylor coefficients and aliased terminals.
        debug_assert!(
            term.derivative
                .iter()
                .enumerate()
                .all(|(column, derivative)| { columns.contains(&column) || derivative.is_zero() }),
            "undeclared VDMOS derivative in row {row}"
        );
        (range, columns)
    }

    const fn len(&self) -> usize {
        self.columns.len()
    }
}

/// One immutable compiled model, including a fixed structural option set.
#[derive(Debug)]
pub struct VdmosKernel {
    model: Arc<PreparedModel>,
    layout: Layout,
    conductance: Slots,
    capacitance: Slots,
}

/// Prepared instance-specific data. The model itself is shared by the artifact.
#[derive(Debug)]
pub struct VdmosInstance {
    multiplier: f64,
    temperature: model_kernel_api::TemperatureContext,
}

/// Compile a topology-specific artifact from validated model data.
///
/// The producer supplies its stable content fingerprint, including the
/// self-heating setting. Model parameter edits create a fresh artifact;
/// multiplicity is a nonstructural candidate slot.
///
/// # Errors
/// Invalid fingerprint or a bias-dependent drain resistance without a
/// permanently present drain series branch.
pub fn artifact(
    model: Arc<PreparedModel>,
    self_heating: bool,
    fingerprint: [u8; 16],
) -> Result<Arc<Artifact<VdmosKernel>>> {
    if model.parameters().series.rd == 0. && model.parameters().series.quasi_saturation.is_some() {
        return Err(Error::Unsupported(
            "quasi-saturation without a drain series branch",
        ));
    }
    let (layout, equations) = Layout::new(&model, self_heating);
    let residual = layout.residual(
        &equations,
        model.parameters().series.quasi_saturation.is_some(),
    )?;
    let conductance = Slots::bind(residual.conductance())?;
    let capacitance = Slots::bind(residual.capacitance())?;
    Artifact::new(
        Descriptor {
            family: "vdmos".into(),
            fingerprint,
            abi: ABI_VERSION,
            taylor: TaylorCapability::Computed {
                max_order: MAX_ORDER,
            },
            residual,
            equations,
            parameters: vec![Parameter {
                name: "multiplier".into(),
                default: 1.,
                changes_topology: false,
            }],
            charge: Capability::Computed,
            noise: Capability::Computed,
            trial: TrialCapabilities {
                limiting: TrialPolicy::Kernel,
                ..TrialCapabilities::ENGINE
            },
        },
        VdmosKernel {
            model,
            layout,
            conductance,
            capacitance,
        },
    )
}

// The local bias coordinates are affine functions of the terminal and
// hidden state. Their incidence derivatives are scalar constants, not series.
// Keep that mapping compact and lift only the nonlinear partial derivatives.
#[derive(Clone, Copy)]
struct Coordinate<S> {
    value: S,
    incidence: [f64; MAX_ROWS],
}

impl<S: Scalar> Coordinate<S> {
    const fn constant(value: S) -> Self {
        Self {
            value,
            incidence: [0.; MAX_ROWS],
        }
    }
    const fn bound(value: S, row: usize) -> Self {
        let mut result = Self::constant(value);
        result.incidence[row] = 1.;
        result
    }
    fn minus(self, other: Self) -> Self {
        let mut incidence = self.incidence;
        for (dst, src) in incidence.iter_mut().zip(other.incidence) {
            *dst -= src;
        }
        Self {
            value: self.value - other.value,
            incidence,
        }
    }
    fn offset(mut self, offset: f64) -> Self {
        self.value = self.value.offset(offset);
        self
    }
    fn scale(self, factor: S) -> Differential<S> {
        Differential::compose(self.value * factor, [(self, factor)])
    }
}

// Analytic local derivatives through the nonlinear branch assembly.
#[derive(Clone, Copy)]
struct Differential<S = f64> {
    value: S,
    derivative: [S; MAX_ROWS],
}

impl<S: Scalar> Differential<S> {
    fn compose<const N: usize>(value: S, terms: [(Coordinate<S>, S); N]) -> Self {
        let mut derivative = [S::constant(0.); MAX_ROWS];
        for (input, slope) in terms {
            for (dst, dx) in derivative.iter_mut().zip(input.incidence) {
                *dst = slope.mul_add(S::constant(dx), *dst);
            }
        }
        Self { value, derivative }
    }
    fn minus(mut self, other: Self) -> Self {
        self.value = self.value - other.value;
        for (dst, src) in self.derivative.iter_mut().zip(other.derivative) {
            *dst = *dst - src;
        }
        self
    }
    fn plus(mut self, other: Self) -> Self {
        self.value = self.value + other.value;
        for (dst, src) in self.derivative.iter_mut().zip(other.derivative) {
            *dst = *dst + src;
        }
        self
    }
    fn times(mut self, other: Self) -> Self {
        for (dst, src) in self.derivative.iter_mut().zip(other.derivative) {
            *dst = self.value.mul_add(src, *dst * other.value);
        }
        self.value = self.value * other.value;
        self
    }
    fn scale(mut self, factor: S) -> Self {
        self.value = self.value * factor;
        for dst in &mut self.derivative {
            *dst = *dst * factor;
        }
        self
    }
}

trait Stamp<S: Scalar> {
    fn add(&mut self, row: usize, term: Differential<S>, storage: bool);
    fn record(&mut self, terms: &[S]) -> Result<()>;
    fn tolerance(&mut self, row: usize, value: AbsoluteTolerance) -> Result<()>;

    fn branch(
        &mut self,
        positive: usize,
        negative: usize,
        term: Differential<S>,
        storage: bool,
    ) -> Result<()> {
        self.branch_components(positive, negative, term, storage, &[term.value])
    }

    fn branch_components(
        &mut self,
        positive: usize,
        negative: usize,
        term: Differential<S>,
        storage: bool,
        components: &[S],
    ) -> Result<()> {
        if positive != negative {
            if !storage {
                self.record(components)?;
            }
            self.add(positive, term, storage);
            self.add(negative, term.scale(S::constant(-1.)), storage);
        }
        Ok(())
    }
}

struct Assembly<'a, 'b> {
    point: &'a mut Point<'b>,
    conductance: &'a Slots,
    capacitance: &'a Slots,
    next_term: usize,
}

impl Stamp<f64> for Assembly<'_, '_> {
    fn record(&mut self, terms: &[f64]) -> Result<()> {
        for &value in terms {
            self.point.residual.set(self.next_term, value)?;
            self.next_term += 1;
        }
        Ok(())
    }

    fn tolerance(&mut self, row: usize, value: AbsoluteTolerance) -> Result<()> {
        *self
            .point
            .residual
            .tolerances
            .get_mut(row)
            .ok_or(Error::Shape("VDMOS tolerance row"))? = value;
        Ok(())
    }

    fn add(&mut self, row: usize, term: Differential, storage: bool) {
        let (residual, jacobian, slots) = if storage {
            (
                &mut self.point.charge,
                &mut self.point.capacitance,
                self.capacitance,
            )
        } else {
            (
                &mut self.point.current,
                &mut self.point.conductance,
                self.conductance,
            )
        };
        residual[row] += term.value;
        let (range, columns) = slots.row(row, &term);
        for (entry, &column) in jacobian[range].iter_mut().zip(columns) {
            *entry += term.derivative[column];
        }
    }
}

struct TaylorAssembly<'a, 'b> {
    point: &'a mut TaylorPoint<'b>,
    width: usize,
    conductance: &'a Slots,
    capacitance: &'a Slots,
    order: usize,
}

impl Stamp<Series> for TaylorAssembly<'_, '_> {
    // Taylor coefficients are not bias convergence points. The same
    // constitutive traversal assembles the coefficient arrays and guards.
    fn record(&mut self, _terms: &[Series]) -> Result<()> {
        Ok(())
    }
    fn tolerance(&mut self, _row: usize, _value: AbsoluteTolerance) -> Result<()> {
        Ok(())
    }

    fn add(&mut self, row: usize, term: Differential<Series>, storage: bool) {
        let (residual, jacobian, slots) = if storage {
            (
                &mut self.point.charge,
                &mut self.point.capacitance,
                self.capacitance,
            )
        } else {
            (
                &mut self.point.current,
                &mut self.point.conductance,
                self.conductance,
            )
        };
        let width = self.width;
        let (range, columns) = slots.row(row, &term);
        for degree in 0..=self.order {
            residual[degree * width + row] += term.value.coefficient(degree);
            let offset = degree * slots.len();
            for (entry, &column) in jacobian[offset + range.start..offset + range.end]
                .iter_mut()
                .zip(columns)
            {
                *entry += term.derivative[column].coefficient(degree);
            }
        }
    }
}

struct OperatingPoint<S = f64> {
    bias: Bias<S>,
    vgs: Coordinate<S>,
    vds: Coordinate<S>,
    external_vds: Coordinate<S>,
    diode: Coordinate<S>,
    recovery: Coordinate<S>,
    temperature: Coordinate<S>,
    coordinates: [Coordinate<S>; MAX_ROWS],
}

impl VdmosKernel {
    fn operating_point<S: Scalar>(
        &self,
        prepared: &VdmosInstance,
        x: &[S],
    ) -> Result<OperatingPoint<S>> {
        if x.len() != self.layout.width {
            return Err(Error::Shape("VDMOS coordinate count"));
        }
        let mut coordinates = [Coordinate::constant(S::constant(0.)); MAX_ROWS];
        for (index, (slot, &value)) in coordinates.iter_mut().zip(x).enumerate() {
            *slot = Coordinate::bound(value, index);
        }
        let [d, g, s] = self.layout.intrinsic.map(|index| coordinates[index]);
        let [de, _, se] = self.layout.external.map(|index| coordinates[index]);
        let vgs = g.minus(s);
        let vds = d.minus(s);
        let external_vds = de.minus(se);
        let diode = coordinates[self.layout.diode].minus(de);
        let recovery = self
            .layout
            .recovery
            .map_or_else(|| Coordinate::constant(S::constant(0.)), |i| coordinates[i]);
        let temperature = self.layout.thermal.map_or_else(
            || Coordinate::constant(S::constant(prepared.temperature.ambient_kelvin())),
            |[j, _]| coordinates[j].offset(prepared.temperature.reference_kelvin),
        );
        if let Some([_, case]) = self.layout.thermal
            && (!coordinates[case].value.is_finite()
                || coordinates[case].value.value() + prepared.temperature.reference_kelvin <= 0.)
        {
            return Err(Error::Domain("VDMOS case temperature".into()));
        }
        let bias = Bias {
            vgs: vgs.value,
            vds: vds.value,
            vds_external: external_vds.value,
            vdiode: diode.value,
            recovery_node: recovery.value,
            temperature: temperature.value,
        };
        Ok(OperatingPoint {
            bias,
            vgs,
            vds,
            external_vds,
            diode,
            recovery,
            temperature,
            coordinates,
        })
    }

    fn device(&self, prepared: &VdmosInstance) -> PreparedInstance<'_> {
        // Multiplicity was validated during preparation.
        PreparedInstance {
            model: &self.model,
            multiplier: prepared.multiplier,
            self_heating: self.layout.thermal.is_some(),
        }
    }

    fn evaluation(&self, prepared: &VdmosInstance, bias: Bias) -> Result<Evaluation> {
        self.device(prepared)
            .evaluate(bias)
            .map_err(|error| Error::Domain(error.to_string()))
    }

    fn intrinsic<S: Scalar>(
        &self,
        point: &OperatingPoint<S>,
        evaluation: &Evaluation<S>,
        out: &mut impl Stamp<S>,
    ) -> Result<()> {
        let [drain, gate, source] = self.layout.intrinsic;
        let de = self.layout.external[0];
        let dp = self.layout.diode;
        let channel = Differential::compose(
            evaluation.channel.value,
            [
                (point.vgs, evaluation.channel.d_vgs),
                (point.vds, evaluation.channel.d_vds),
                (point.temperature, evaluation.channel.d_temperature),
            ],
        );
        out.branch(drain, source, channel, false)?;
        let current = evaluation.diode.current;
        let mut diode = Differential::compose(
            current.value,
            [
                (point.diode, current.d_voltage),
                (point.temperature, current.d_temperature),
            ],
        );
        let mut diode_components = [diode.value, S::constant(0.)];
        let component_count = if self.layout.recovery.is_some() { 2 } else { 1 };
        match (self.layout.recovery, evaluation.diode.recovery) {
            (Some(row), Some(recovery)) => {
                let residual = Differential::compose(
                    recovery.residual,
                    [
                        (point.recovery, recovery.d_node),
                        (point.diode, recovery.d_voltage),
                        (point.temperature, recovery.d_temperature),
                    ],
                );
                let stored = Differential::compose(
                    recovery.stored_charge.value,
                    [
                        (point.recovery, recovery.stored_charge.d_voltage),
                        (point.temperature, recovery.stored_charge.d_temperature),
                    ],
                );
                let gain = Differential::compose(
                    recovery.diode_charge_rate_gain,
                    [(point.temperature, recovery.d_gain_d_temperature)],
                );
                // Eliminate the non-exact differential gain*dQs/dt from KCL
                // using the independent recovery equation dQs/dt = -Fq.
                // This is a row transformation, not Q= gain*Qs, which would
                // incorrectly introduce a Qs*drain(gain)/dt term.
                let correction = gain.times(residual);
                diode_components[1] = -correction.value;
                diode = diode.minus(correction);
                out.record(&recovery.static_components)?;
                out.tolerance(
                    row,
                    AbsoluteTolerance::Current {
                        factor: recovery.current_normalization.value(),
                    },
                )?;
                out.add(row, residual, false);
                out.add(row, stored, true);
            }
            (None, None) => {}
            _ => {
                return Err(Error::Domain(
                    "temperature changed recovery topology".into(),
                ));
            }
        }
        out.branch_components(dp, de, diode, false, &diode_components[..component_count])?;
        let charge = |q: super::Charge<S>, voltage| {
            Differential::compose(
                q.value,
                [(voltage, q.d_voltage), (point.temperature, q.d_temperature)],
            )
        };
        out.branch(gate, source, charge(evaluation.qgs, point.vgs), true)?;
        out.branch(
            gate,
            drain,
            charge(evaluation.qgd, point.vgs.minus(point.vds)),
            true,
        )?;
        out.branch(
            dp,
            de,
            charge(evaluation.diode.depletion, point.diode)
                .plus(charge(evaluation.diode.diffusion, point.diode)),
            true,
        )?;
        Ok(())
    }

    fn series_and_heat<S: Scalar>(
        &self,
        point: &OperatingPoint<S>,
        evaluation: &Evaluation<S>,
        ambient_rise: f64,
        out: &mut impl Stamp<S>,
    ) -> Result<()> {
        let [de, ge, se] = self.layout.external;
        let [drain, gate, source] = self.layout.intrinsic;
        let mut power = Differential::compose(
            evaluation.heat.intrinsic,
            [
                (point.vgs, evaluation.heat.d_vgs),
                (point.vds, evaluation.heat.d_vds),
                (point.diode, evaluation.heat.d_vdiode),
                (point.temperature, evaluation.heat.d_temperature),
            ],
        );
        let mut heat_components = [S::constant(0.); 5];
        heat_components[0] = -evaluation.heat.channel;
        heat_components[1] = -evaluation.heat.diode;
        let mut heat_count = 2;
        let mut branch = |external: usize,
                          internal: usize,
                          conductance: Conductance<S>,
                          dissipates: bool|
         -> Result<()> {
            if external == internal {
                if conductance.value.is_some() {
                    return Err(Error::Domain("series branch changed topology".into()));
                }
                return Ok(());
            }
            let value = conductance
                .value
                .ok_or_else(|| Error::Domain("series branch collapsed at bias".into()))?;
            let drop = point.coordinates[external]
                .minus(point.coordinates[internal])
                .scale(S::constant(1.));
            let differential_g = Differential::compose(
                value,
                [
                    (point.external_vds, conductance.d_vds_external),
                    (point.temperature, conductance.d_temperature),
                ],
            );
            let current = differential_g.times(drop);
            out.branch(external, internal, current, false)?;
            if dissipates {
                let loss = current.times(drop);
                power = power.plus(loss);
                heat_components[heat_count] = -loss.value;
                heat_count += 1;
            }
            Ok(())
        };
        branch(de, drain, evaluation.series.drain, true)?;
        branch(ge, gate, evaluation.series.gate, false)?;
        branch(se, source, evaluation.series.source, true)?;
        branch(se, self.layout.diode, evaluation.series.body, true)?;
        out.branch(
            de,
            se,
            point.external_vds.scale(evaluation.series.shunt),
            false,
        )?;
        if let Some([junction, case]) = self.layout.thermal {
            let tcase = point.coordinates[case];
            let heat = point.coordinates[junction]
                .minus(tcase)
                .scale(evaluation.heat.junction_to_case);
            out.branch(junction, case, heat, false)?;
            out.tolerance(junction, AbsoluteTolerance::Physical { floor: 0. })?;
            out.tolerance(case, AbsoluteTolerance::Physical { floor: 0. })?;
            out.record(&heat_components[..heat_count])?;
            out.add(junction, power.scale(S::constant(-1.)), false);
            let ambient_flow = tcase
                .minus(Coordinate::constant(S::constant(ambient_rise)))
                .scale(evaluation.heat.case_to_ambient);
            out.record(&[ambient_flow.value])?;
            out.add(case, ambient_flow, false);
            out.add(
                junction,
                point.coordinates[junction].scale(evaluation.heat.junction_capacitance),
                true,
            );
        }
        Ok(())
    }
}

impl Kernel for VdmosKernel {
    type Prepared = VdmosInstance;

    fn prepare(
        &self,
        values: &[f64],
        temperature: model_kernel_api::TemperatureContext,
    ) -> Result<Self::Prepared> {
        let ambient_kelvin = temperature.ambient_kelvin();
        let [multiplier] = values else {
            return Err(Error::Shape("VDMOS parameter count"));
        };
        if !ambient_kelvin.is_finite() || ambient_kelvin <= 0. {
            return Err(Error::Domain("VDMOS ambient temperature".into()));
        }
        self.model
            .bind(Instance {
                multiplier: *multiplier,
                self_heating: self.layout.thermal.is_some(),
            })
            .map_err(|error| Error::Domain(error.to_string()))?;
        Ok(VdmosInstance {
            multiplier: *multiplier,
            temperature,
        })
    }

    fn evaluate(
        &self,
        prepared: &Self::Prepared,
        coordinates: &[f64],
        out: &mut Point<'_>,
    ) -> Result<()> {
        let width = self.layout.width;
        if out.current.len() != width
            || out.charge.len() != width
            || out.conductance.len() != self.conductance.len()
            || out.capacitance.len() != self.capacitance.len()
        {
            return Err(Error::Shape("VDMOS point"));
        }
        let point = self.operating_point(prepared, coordinates)?;
        let evaluation = self.evaluation(prepared, point.bias)?;
        out.current.fill(0.);
        out.charge.fill(0.);
        out.conductance.fill(0.);
        out.capacitance.fill(0.);
        out.residual.electrical();
        let mut assembly = Assembly {
            point: out,
            conductance: &self.conductance,
            capacitance: &self.capacitance,
            next_term: 0,
        };
        self.intrinsic(&point, &evaluation, &mut assembly)?;
        self.series_and_heat(
            &point,
            &evaluation,
            prepared.temperature.ambient_rise,
            &mut assembly,
        )
    }

    fn evaluate_taylor(
        &self,
        prepared: &Self::Prepared,
        input: TaylorInput<'_>,
        out: &mut TaylorPoint<'_>,
    ) -> Result<()> {
        let width = self.layout.width;
        let mut coordinates = [Series::default(); MAX_ROWS];
        for (index, coordinate) in coordinates[..width].iter_mut().enumerate() {
            *coordinate = input.coordinate(width, index)?;
        }
        let rows = width * (input.order + 1);
        if out.current.len() != rows
            || out.charge.len() != rows
            || out.conductance.len() != self.conductance.len() * (input.order + 1)
            || out.capacitance.len() != self.capacitance.len() * (input.order + 1)
        {
            return Err(Error::Shape("VDMOS Taylor point"));
        }
        let point = self.operating_point(prepared, &coordinates[..width])?;
        let evaluation = self
            .device(prepared)
            .evaluate_physical(
                point.bias,
                &mut model_kernel_api::taylor::GuardRecorder::new(out.guards),
            )
            .map_err(|error| Error::Domain(error.to_string()))?;
        out.current.fill(0.);
        out.charge.fill(0.);
        out.conductance.fill(0.);
        out.capacitance.fill(0.);
        let mut assembly = TaylorAssembly {
            point: out,
            width,
            conductance: &self.conductance,
            capacitance: &self.capacitance,
            order: input.order,
        };
        self.intrinsic(&point, &evaluation, &mut assembly)?;
        self.series_and_heat(
            &point,
            &evaluation,
            prepared.temperature.ambient_rise,
            &mut assembly,
        )
    }

    fn limit_trial(
        &self,
        prepared: &Self::Prepared,
        reference: TrialReference<'_>,
        coordinates: &mut [f64],
    ) -> Result<()> {
        self.limit_coordinates(prepared, reference.coordinates(), coordinates)
    }

    fn evaluate_noise(
        &self,
        prepared: &Self::Prepared,
        coordinates: &[f64],
        frequency: f64,
        sink: &mut dyn Sink,
    ) -> Result<()> {
        let point = self.operating_point(prepared, coordinates)?;
        let evaluation = self.evaluation(prepared, point.bias)?;
        let densities = self
            .device(prepared)
            .noise_density(&evaluation, frequency)
            .map_err(|error| Error::Domain(error.to_string()))?;
        let [d, _, s] = self.layout.intrinsic;
        let [de, _, se] = self.layout.external;
        for (name, positive, negative, density) in [
            ("rd", de, d, densities.drain),
            ("rs", se, s, densities.source),
            ("channel", d, s, densities.channel),
            ("flicker", d, s, densities.flicker),
        ] {
            if positive != negative {
                let injections = [
                    Injection {
                        row: positive,
                        re: 1.,
                        im: 0.,
                    },
                    Injection {
                        row: negative,
                        re: -1.,
                        im: 0.,
                    },
                ];
                sink.push(Source {
                    name,
                    density,
                    injections: &injections,
                })?;
            }
        }
        Ok(())
    }
}
