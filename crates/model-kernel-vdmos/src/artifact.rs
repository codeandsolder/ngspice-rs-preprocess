//! VDMOS producer for the shared native equation contract.
//!
//! Converts the existing constitutive laws into conservative generalized
//! residual/storage rows. Circuit node assignment and integration remain
//! outside the model; no source strings are interpreted here.

use std::sync::Arc;

use model_kernel_api::{
    ABI_VERSION, Artifact, Binding, Capability, Descriptor, Equation, EquationKind, Error, Kernel,
    Parameter, Point, Result,
    layout::OutputShape,
    noise::{Injection, Sink, Source},
    taylor::{
        MAX_ORDER, TaylorCapability, TaylorInput, TaylorPoint,
        arithmetic::{Scalar, Series},
    },
    trial::{TrialCapabilities, TrialPolicy, TrialReference},
};

use super::{Bias, Conductance, Evaluation, Instance, PreparedInstance, PreparedModel};

mod structure;
mod trial;
use structure::{AssemblyScalar, BoundRows};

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

/// One immutable compiled model, including a fixed structural option set.
#[derive(Debug)]
pub struct VdmosKernel {
    model: Arc<PreparedModel>,
    layout: Layout,
    shape: OutputShape,
    rows: BoundRows,
}

/// Prepared instance-specific data. The model itself is shared by the artifact.
#[derive(Debug)]
pub struct VdmosInstance {
    multiplier: f64,
    ambient_kelvin: f64,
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
    let (jacobians, rows) =
        structure::bind(layout, model.parameters().series.quasi_saturation.is_some())?;
    let shape = jacobians.shape(layout.width)?;
    Artifact::new(
        Descriptor {
            family: "vdmos".into(),
            fingerprint,
            abi: ABI_VERSION,
            jacobians,
            taylor: TaylorCapability::Computed {
                max_order: MAX_ORDER,
            },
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
            shape,
            rows,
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

impl<S: AssemblyScalar> Coordinate<S> {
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

impl<S: AssemblyScalar> Differential<S> {
    fn compose<const N: usize>(value: S, terms: [(Coordinate<S>, S); N]) -> Self {
        let mut derivative = [S::literal(0.); MAX_ROWS];
        for (input, slope) in terms {
            for (dst, dx) in derivative.iter_mut().zip(input.incidence) {
                *dst = slope.fused(S::literal(dx), *dst);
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
            *dst = self.value.fused(src, *dst * other.value);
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

trait Stamp<S: AssemblyScalar> {
    fn add(&mut self, row: usize, term: Differential<S>, storage: bool) -> Result<()>;
    fn branch(
        &mut self,
        positive: usize,
        negative: usize,
        term: Differential<S>,
        storage: bool,
    ) -> Result<()> {
        if positive != negative {
            self.add(positive, term, storage)?;
            self.add(negative, term.scale(S::literal(-1.)), storage)?;
        }
        Ok(())
    }
}

struct Assembly<'a, 'b> {
    point: &'a mut Point<'b>,
    rows: &'a BoundRows,
}

impl Stamp<f64> for Assembly<'_, '_> {
    fn add(&mut self, row: usize, term: Differential, storage: bool) -> Result<()> {
        let (residual, jacobian) = if storage {
            (&mut self.point.charge, &mut self.point.capacitance)
        } else {
            (&mut self.point.current, &mut self.point.conductance)
        };
        residual[row] += term.value;
        self.rows
            .matrix(storage)
            .add(row, jacobian, &term.derivative, |value| *value)
    }
}

struct TaylorAssembly<'a, 'b> {
    point: &'a mut TaylorPoint<'b>,
    rows: &'a BoundRows,
    width: usize,
    order: usize,
}

impl Stamp<Series> for TaylorAssembly<'_, '_> {
    fn add(&mut self, row: usize, term: Differential<Series>, storage: bool) -> Result<()> {
        let (residual, jacobian) = if storage {
            (&mut self.point.charge, &mut self.point.capacitance)
        } else {
            (&mut self.point.current, &mut self.point.conductance)
        };
        let plan = self.rows.matrix(storage);
        plan.check_omitted(row, &term.derivative)?;
        let entries = plan.entries();
        for degree in 0..=self.order {
            residual[degree * self.width + row] += term.value.coefficient(degree);
            plan.accumulate(
                row,
                &mut jacobian[degree * entries..(degree + 1) * entries],
                &term.derivative,
                |derivative| derivative.coefficient(degree),
            );
        }
        Ok(())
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

impl<S: AssemblyScalar> OperatingPoint<S> {
    fn new(layout: Layout, x: &[S], ambient: f64) -> Self {
        let mut coordinates = [Coordinate::constant(S::literal(0.)); MAX_ROWS];
        for (index, (slot, &value)) in coordinates.iter_mut().zip(x).enumerate() {
            *slot = Coordinate::bound(value, index);
        }
        let [d, g, s] = layout.intrinsic.map(|index| coordinates[index]);
        let [de, _, se] = layout.external.map(|index| coordinates[index]);
        let vgs = g.minus(s);
        let vds = d.minus(s);
        let external_vds = de.minus(se);
        let diode = coordinates[layout.diode].minus(de);
        let recovery = layout
            .recovery
            .map_or_else(|| Coordinate::constant(S::literal(0.)), |i| coordinates[i]);
        let temperature = layout.thermal.map_or_else(
            || Coordinate::constant(S::literal(ambient)),
            |[j, _]| coordinates[j],
        );
        let bias = Bias {
            vgs: vgs.value,
            vds: vds.value,
            vds_external: external_vds.value,
            vdiode: diode.value,
            recovery_node: recovery.value,
            temperature: temperature.value,
        };
        Self {
            bias,
            vgs,
            vds,
            external_vds,
            diode,
            recovery,
            temperature,
            coordinates,
        }
    }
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
        if let Some([_, case]) = self.layout.thermal
            && (!x[case].is_finite() || x[case].value() <= 0.)
        {
            return Err(Error::Domain("VDMOS case temperature".into()));
        }
        Ok(OperatingPoint::new(self.layout, x, prepared.ambient_kelvin))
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
}

impl Layout {
    fn intrinsic<S: AssemblyScalar>(
        &self,
        point: &OperatingPoint<S>,
        evaluation: &Evaluation<S>,
        out: &mut impl Stamp<S>,
    ) -> Result<()> {
        let [drain, gate, source] = self.intrinsic;
        let de = self.external[0];
        let dp = self.diode;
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
        match (self.recovery, evaluation.diode.recovery) {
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
                diode = diode.minus(gain.times(residual));
                out.add(row, residual, false)?;
                out.add(row, stored, true)?;
            }
            (None, None) => {}
            _ => {
                return Err(Error::Domain(
                    "temperature changed recovery topology".into(),
                ));
            }
        }
        out.branch(dp, de, diode, false)?;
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

    fn series_and_heat<S: AssemblyScalar>(
        &self,
        point: &OperatingPoint<S>,
        evaluation: &Evaluation<S>,
        ambient: f64,
        out: &mut impl Stamp<S>,
    ) -> Result<()> {
        let [de, ge, se] = self.external;
        let [drain, gate, source] = self.intrinsic;
        let mut power = Differential::compose(
            evaluation.heat.intrinsic,
            [
                (point.vgs, evaluation.heat.d_vgs),
                (point.vds, evaluation.heat.d_vds),
                (point.diode, evaluation.heat.d_vdiode),
                (point.temperature, evaluation.heat.d_temperature),
            ],
        );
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
                .scale(S::literal(1.));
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
                power = power.plus(current.times(drop));
            }
            Ok(())
        };
        branch(de, drain, evaluation.series.drain, true)?;
        branch(ge, gate, evaluation.series.gate, false)?;
        branch(se, source, evaluation.series.source, true)?;
        branch(se, self.diode, evaluation.series.body, true)?;
        out.branch(
            de,
            se,
            point.external_vds.scale(evaluation.series.shunt),
            false,
        )?;
        if let Some([junction, case]) = self.thermal {
            let tcase = point.coordinates[case];
            let heat = point
                .temperature
                .minus(tcase)
                .scale(evaluation.heat.junction_to_case);
            out.branch(junction, case, heat, false)?;
            out.add(junction, power.scale(S::literal(-1.)), false)?;
            out.add(
                case,
                tcase
                    .minus(Coordinate::constant(S::literal(ambient)))
                    .scale(evaluation.heat.case_to_ambient),
                false,
            )?;
            out.add(
                junction,
                point
                    .temperature
                    .scale(evaluation.heat.junction_capacitance),
                true,
            )?;
        }
        Ok(())
    }
}

impl Kernel for VdmosKernel {
    type Prepared = VdmosInstance;

    fn prepare(&self, values: &[f64], ambient_kelvin: f64) -> Result<Self::Prepared> {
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
            ambient_kelvin,
        })
    }

    fn evaluate(
        &self,
        prepared: &Self::Prepared,
        coordinates: &[f64],
        out: &mut Point<'_>,
    ) -> Result<()> {
        out.check_shape(self.shape)?;
        let point = self.operating_point(prepared, coordinates)?;
        let evaluation = self.evaluation(prepared, point.bias)?;
        out.current.fill(0.);
        out.charge.fill(0.);
        out.conductance.fill(0.);
        out.capacitance.fill(0.);
        let mut assembly = Assembly {
            point: out,
            rows: &self.rows,
        };
        self.layout.intrinsic(&point, &evaluation, &mut assembly)?;
        self.layout
            .series_and_heat(&point, &evaluation, prepared.ambient_kelvin, &mut assembly)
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
        let g_entries = self.shape.conductance_entries();
        let c_entries = self.shape.capacitance_entries();
        if out.current.len() != rows
            || out.charge.len() != rows
            || out.conductance.len() != (input.order + 1) * g_entries
            || out.capacitance.len() != (input.order + 1) * c_entries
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
            rows: &self.rows,
            width,
            order: input.order,
        };
        self.layout.intrinsic(&point, &evaluation, &mut assembly)?;
        self.layout
            .series_and_heat(&point, &evaluation, prepared.ambient_kelvin, &mut assembly)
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
