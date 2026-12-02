//! Native BSIM3SOI setup and temperature preparation, prior to terminal laws.
//! Copyright 1990, 1999 Regents of the University of California; see package LICENSE.
mod body_charge;
mod electrostatics;
mod gate;
mod junction;
mod transport;

use super::{
    Bsim3SoiOccurrenceGeometry, Bsim3SoiTopology, OXIDE_PERMITTIVITY, PreparedBsim3SoiModel,
    geometry::{finite, positive, real, slot},
    prepare_bsim3_soi_geometry, topology,
};
use crate::{BoundParameters, ModelError, MosPolarity, ParameterScope, ParameterValue};

pub use electrostatics::{Bsim3SoiElectrostatics, Bsim3SoiPdCoefficients};
pub use gate::{Bsim3SoiGatePoint, Bsim3SoiLeakagePoint};
pub use junction::{Bsim3SoiDiffusionCharge, Bsim3SoiJunction};
pub use transport::Bsim3SoiTransport;

// Local constants in b3soi{fd,dd,pd}temp.c and set.c, not the modern SI values.
const SILICON_PERMITTIVITY: f64 = 1.035_94e-10;
const CHARGE: f64 = 1.602_19e-19;
const KB_OVER_Q: f64 = 8.617_087e-5;
const REFERENCE_TEMPERATURE: f64 = 300.15;
const MIN_EXP: f64 = 3.720_075_976e-44;
const MAX_EXP: f64 = 2.688_117_142e43;
const EXP_LIMIT: f64 = 100.0;

/// Film corrections specific to fully and dynamically depleted devices.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bsim3SoiFdFilm {
    /// Effective film capacitance density.
    pub effective_capacitance: f64,
    /// Effective film depletion charge density.
    pub effective_charge: f64,
    /// Front-oxide and effective-film series capacitance density.
    pub front_series_capacitance: f64,
    /// Buried-oxide and effective-film series capacitance density.
    pub back_series_capacitance: f64,
    /// Backgate coupling factor.
    pub backgate_coupling: f64,
    /// Drain-induced charge effect coefficient.
    pub drain_charge_effect: f64,
}

/// Model-wide material coefficients, in native units, at ambient temperature.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bsim3SoiMaterial {
    /// Gate oxide capacitance per area.
    pub oxide_capacitance: f64,
    /// Buried oxide capacitance per area.
    pub box_capacitance: f64,
    /// Silicon film capacitance per area.
    pub film_capacitance: f64,
    /// Setup-time film charge density (before size-dependent doping derivation).
    pub film_charge: f64,
    /// FD/DD film corrections; PD does not calculate these.
    pub fd_film: Option<Bsim3SoiFdFilm>,
    /// Nominal bandgap, in eV.
    pub nominal_bandgap: f64,
    /// Ambient temperature, in kelvin.
    pub ambient_kelvin: f64,
    /// Ambient thermal voltage, in V.
    pub thermal_voltage: f64,
    /// Nominal thermal voltage, in V.
    pub nominal_thermal_voltage: f64,
    /// Intrinsic carrier density, in cm^-3.
    pub intrinsic_density: f64,
    /// Ambient/nominal temperature ratio.
    pub temperature_ratio: f64,
    /// Native critical junction voltage.
    pub critical_voltage: f64,
    /// Oxide/depletion length scaling factor.
    pub length_factor: f64,
}

/// Prepared occurrence at an ambient temperature; no bias-dependent law is evaluated.
#[derive(Clone, Debug, PartialEq)]
pub struct Bsim3SoiPreparedOccurrence {
    /// Geometry and original occurrence-card presence.
    pub geometry: Bsim3SoiOccurrenceGeometry,
    /// Material coefficients and ambient temperature state.
    pub material: Bsim3SoiMaterial,
    /// Mobility, resistance, overlap and thermal-network coefficients.
    pub transport: Bsim3SoiTransport,
    /// Body effect, threshold and electrostatic coefficients.
    pub electrostatics: Bsim3SoiElectrostatics,
    /// Diffusion currents, bottom-charge interpolation and edge capacitance.
    pub junction: Bsim3SoiJunction,
    /// Partially depleted bipolar and capacitance-mode-three coefficients.
    pub pd: Option<Bsim3SoiPdCoefficients>,
    topology: Bsim3SoiTopology,
    body_charge: body_charge::BodyChargeLaw,
    gate: gate::GateLaw,
    model: BoundParameters,
    instance: BoundParameters,
    size: BoundParameters,
    model_given: Box<[bool]>,
    polarity: MosPolarity,
}

/// Frozen surface potential for one trial or predictor interval.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bsim3SoiSurfaceState {
    phi: f64,
}

impl Bsim3SoiSurfaceState {
    /// Surface potential in volts, independent of the current trial temperature.
    #[must_use = "surface potential determines the channel electrostatics"]
    pub const fn potential(self) -> f64 {
        self.phi
    }
}

impl Bsim3SoiPreparedOccurrence {
    /// Initial surface state from native ambient preparation.
    #[must_use = "the solver owns the frozen surface state"]
    pub const fn initial_surface_state(&self) -> Bsim3SoiSurfaceState {
        Bsim3SoiSurfaceState {
            phi: self.electrostatics.phi,
        }
    }

    /// Refresh the frozen predictor surface potential from the preceding
    /// accepted device temperature, in kelvin.
    ///
    /// The native self-heated load uses a rounded carrier-density coefficient
    /// distinct from ambient temperature preparation. Without active heating
    /// the surface remains at its ambient value. The caller chooses when to
    /// commit this state; evaluating a trial does not mutate it.
    ///
    /// # Errors
    /// Nonpositive or nonfinite active temperature or surface potential.
    pub fn surface_state_at_temperature(
        &self,
        accepted_kelvin: f64,
    ) -> Result<Bsim3SoiSurfaceState, ModelError> {
        if self.topology.thermal.is_none() {
            return Ok(self.initial_surface_state());
        }
        let temperature = positive(accepted_kelvin, "SOI predictor temperature")?;
        let vt = KB_OVER_Q * temperature;
        let ni = 1.45e10
            * temperature
            * temperature.sqrt()
            * 1.923_058_4e-4
            * (21.556_598_1 - bandgap(temperature) / (2.0 * vt)).exp();
        let nch = real(&self.size, "nch")?;
        let phi = 2.0 * vt * (nch / positive(ni, "SOI predictor intrinsic density")?).ln();
        Ok(Bsim3SoiSurfaceState {
            phi: positive(phi, "SOI predictor surface potential")?,
        })
    }

    /// Resolved source-order physical and diagnostic topology.
    #[must_use = "topology determines the occurrence coordinates"]
    pub const fn topology(&self) -> &Bsim3SoiTopology {
        &self.topology
    }

    /// Resolved source MOS polarity.
    #[must_use = "polarity selects the terminal equations"]
    pub const fn polarity(&self) -> MosPolarity {
        self.polarity
    }

    /// Original model-card presence before defaults or ambient preparation.
    #[must_use = "given bits select original model-law branches"]
    pub fn model_explicitly_given(&self, slot: u16) -> bool {
        self.model_given
            .get(usize::from(slot))
            .copied()
            .unwrap_or(false)
    }

    /// Prepared model-card slots, including local model-check mutations.
    #[must_use = "temperature model slots supply physical laws"]
    pub const fn model_parameters(&self) -> &BoundParameters {
        &self.model
    }

    /// Occurrence slots after native perimeter correction.
    #[must_use = "corrected instance slots supply physical laws"]
    pub const fn instance_parameters(&self) -> &BoundParameters {
        &self.instance
    }

    /// Size-resolved slots, including ambient-temperature updates.
    #[must_use = "size-dependent slots supply physical laws"]
    pub const fn size_parameters(&self) -> &BoundParameters {
        &self.size
    }
}

struct Context<'a> {
    source: &'a PreparedBsim3SoiModel,
    geometry: Bsim3SoiOccurrenceGeometry,
    model: BoundParameters,
    instance: BoundParameters,
    size: BoundParameters,
}

impl Context<'_> {
    fn m(&self, name: &str) -> Result<f64, ModelError> {
        real(&self.model, name)
    }
    fn i(&self, name: &str) -> Result<f64, ModelError> {
        real(&self.instance, name)
    }
    fn s(&self, name: &str) -> Result<f64, ModelError> {
        real(&self.size, name)
    }
    fn given(&self, name: &str) -> Result<bool, ModelError> {
        Ok(self.source.explicitly_given(slot(&self.model, name)?))
    }
    fn set_size(&mut self, name: &'static str, value: f64) -> Result<(), ModelError> {
        set_real(&mut self.size, name, value)
    }
    fn set_model(&mut self, name: &'static str, value: f64) -> Result<(), ModelError> {
        set_real(&mut self.model, name, value)?;
        set_real(&mut self.size, name, value)
    }
    fn set_instance(&mut self, name: &'static str, value: f64) -> Result<(), ModelError> {
        set_real(&mut self.instance, name, value)
    }
    const fn polarity(&self) -> f64 {
        match self.source.polarity() {
            MosPolarity::Nmos => 1.0,
            MosPolarity::Pmos => -1.0,
        }
    }
    const fn pd(&self) -> bool {
        self.geometry.geometry().pd.is_some()
    }
    fn checked(&self) -> Result<bool, ModelError> {
        Ok(matches!(
            self.model.get_slot(slot(&self.model, "paramchk")?),
            Some(ParameterValue::Integer(1))
        ))
    }
}

fn set_real(
    parameters: &mut BoundParameters,
    name: &'static str,
    value: f64,
) -> Result<(), ModelError> {
    let index = slot(parameters, name)?;
    parameters.values[usize::from(index)] = Some(ParameterValue::Real(finite(value, name)?));
    Ok(())
}

fn all_finite<const N: usize>(values: [f64; N], stage: &'static str) -> Result<(), ModelError> {
    if values.into_iter().all(f64::is_finite) {
        Ok(())
    } else {
        Err(ModelError::InvalidPhysicalParameter(stage))
    }
}

// PD uses the source's linear positive tail and constant negative tail.
fn limited_exp(x: f64) -> f64 {
    if x > EXP_LIMIT {
        MAX_EXP * (1.0 + x - EXP_LIMIT)
    } else if x < -EXP_LIMIT {
        MIN_EXP
    } else {
        x.exp()
    }
}

fn bandgap(t: f64) -> f64 {
    1.16 - 7.02e-4 * t * t / (t + 1108.0)
}

fn fd_film(
    ctx: &Context<'_>,
    gate_capacitance: f64,
    buried_capacitance: f64,
    film_capacitance: f64,
    film_charge: f64,
) -> Result<Bsim3SoiFdFilm, ModelError> {
    let film_thickness = ctx.m("tsi")?;
    let doping = ctx.m("nch")? * 1e6;
    let reduction = 2.0 * SILICON_PERMITTIVITY * ctx.m("vbsa")? / CHARGE / doping;
    let squared = film_thickness * film_thickness;
    let (effective_capacitance, effective_charge) = if squared < reduction {
        (film_capacitance, film_charge)
    } else {
        let thickness = positive((squared - reduction).sqrt(), "effective film thickness")?;
        (
            SILICON_PERMITTIVITY / thickness,
            CHARGE * ctx.m("nch")? * 1e6 * thickness,
        )
    };
    let front_series_capacitance = 1.0 / (1.0 / gate_capacitance + 1.0 / effective_capacitance);
    let back_series_capacitance = 1.0 / (1.0 / buried_capacitance + 1.0 / effective_capacitance);
    let backgate_coupling =
        ctx.m("kb3")? * (1.0 / (1.0 + buried_capacitance / front_series_capacitance));
    let series = buried_capacitance * film_capacitance / (buried_capacitance + film_capacitance);
    let drain_charge_effect = ctx.m("adice0")? / (1.0 + series / gate_capacitance);
    all_finite(
        [
            effective_capacitance,
            effective_charge,
            front_series_capacitance,
            back_series_capacitance,
            backgate_coupling,
            drain_charge_effect,
        ],
        "FD film",
    )?;
    Ok(Bsim3SoiFdFilm {
        effective_capacitance,
        effective_charge,
        front_series_capacitance,
        back_series_capacitance,
        backgate_coupling,
        drain_charge_effect,
    })
}

fn material(ctx: &Context<'_>, temperature: f64) -> Result<Bsim3SoiMaterial, ModelError> {
    positive(temperature, "ambient temperature")?;
    let nominal = positive(ctx.m("tnom")?, "tnom")?;
    let oxide_thickness = positive(ctx.m("tox")?, "tox")?;
    let buried_thickness = positive(ctx.m("tbox")?, "tbox")?;
    let film_thickness = positive(ctx.m("tsi")?, "tsi")?;
    let oxide_capacitance = OXIDE_PERMITTIVITY / oxide_thickness;
    let box_capacitance = OXIDE_PERMITTIVITY / buried_thickness;
    let film_capacitance = SILICON_PERMITTIVITY / film_thickness;
    let film_charge = CHARGE * ctx.m("nch")? * 1e6 * film_thickness;
    let fd_film = if ctx.pd() {
        None
    } else {
        Some(fd_film(
            ctx,
            oxide_capacitance,
            box_capacitance,
            film_capacitance,
            film_charge,
        )?)
    };
    let nominal_bandgap = bandgap(nominal);
    let thermal_voltage = KB_OVER_Q * temperature;
    let nominal_thermal_voltage = KB_OVER_Q * nominal;
    let t = temperature / REFERENCE_TEMPERATURE;
    let intrinsic_density = 1.45e10
        * t
        * t.sqrt()
        * (21.556_598_1 - bandgap(temperature) / (2.0 * thermal_voltage)).exp();
    let temperature_ratio = temperature / nominal;
    // CONSTvt0 uses ngspice-wide constants, unlike the local KboQ constant.
    let vt0 = 1.380_648_52e-23 * REFERENCE_TEMPERATURE / 1.602_176_620_8e-19;
    let root2 = f64::from_bits(0x3ff6_a09e_667f_3bcd);
    let critical_voltage = vt0 * (vt0 / (root2 * 1e-14)).ln();
    let length_factor = (SILICON_PERMITTIVITY / OXIDE_PERMITTIVITY * oxide_thickness).sqrt();
    all_finite(
        [
            oxide_capacitance,
            box_capacitance,
            film_capacitance,
            film_charge,
            nominal_bandgap,
            thermal_voltage,
            nominal_thermal_voltage,
            intrinsic_density,
            temperature_ratio,
            critical_voltage,
            length_factor,
        ],
        "SOI material",
    )?;
    positive(intrinsic_density, "intrinsic density")?;
    Ok(Bsim3SoiMaterial {
        oxide_capacitance,
        box_capacitance,
        film_capacitance,
        film_charge,
        fd_film,
        nominal_bandgap,
        ambient_kelvin: temperature,
        thermal_voltage,
        nominal_thermal_voltage,
        intrinsic_density,
        temperature_ratio,
        critical_voltage,
        length_factor,
    })
}

/// Prepare one occurrence from its model, instance, ambient kelvin and source
/// terminal count (4 through 7).
///
/// Native topology is selected before temperature
/// preparation, including the local PD body-resistance override.
/// Per-occurrence mutations are local; no size cache with incomplete layout keys
/// or mutable shared model is involved.
/// # Errors
/// Invalid geometry, temperature, physical parameter domains or nonfinite
/// derived coefficients, and native fatal model-check conditions.
pub fn prepare_bsim3_soi_occurrence(
    source: &PreparedBsim3SoiModel,
    instance: &BoundParameters,
    temperature_kelvin: f64,
    terminal_count: usize,
) -> Result<Bsim3SoiPreparedOccurrence, ModelError> {
    let geometry = prepare_bsim3_soi_geometry(source, instance)?;
    let topology = topology::prepare(source, &geometry, terminal_count)?;
    let mut model = source.parameters().clone();
    if topology.body_resistance_defaulted {
        set_real(&mut model, "rbody", 1.0)?;
    }
    let mut size = model.clone();
    for spec in model.variant().parameters(ParameterScope::Model) {
        if let Some(value) = geometry.raw_binned_model_slot(spec.slot) {
            size.values[usize::from(spec.slot)] = Some(ParameterValue::Real(value));
        }
    }
    let instance = geometry.parameters().clone();
    let mut ctx = Context {
        source,
        geometry,
        model,
        instance,
        size,
    };
    // Native zero-initialized, not-yet-derived fields.
    for name in ["gamma1", "gamma2", "vbx"] {
        if !ctx.given(name)? {
            ctx.set_size(name, 0.0)?;
        }
    }
    let material = material(&ctx, temperature_kelvin)?;
    let pbswg = ctx.m("pbswg")?.max(0.1);
    ctx.set_model("pbswg", pbswg)?;
    let transport = transport::prepare(&mut ctx, &material)?;
    let electrostatics = electrostatics::prepare(&mut ctx, &material)?;
    let junction = junction::prepare(&mut ctx, &material)?;
    let pd = if ctx.pd() {
        Some(electrostatics::prepare_pd(
            &mut ctx,
            &material,
            &electrostatics,
        )?)
    } else {
        None
    };
    let body_charge =
        body_charge::BodyChargeLaw::prepare(&ctx, &junction, pd, topology.thermal.is_some())?;
    let gate = gate::GateLaw::prepare(&ctx, &material, &electrostatics)?;
    Ok(Bsim3SoiPreparedOccurrence {
        geometry: ctx.geometry,
        topology,
        body_charge,
        gate,
        material,
        transport,
        electrostatics,
        junction,
        pd,
        model: ctx.model,
        instance: ctx.instance,
        size: ctx.size,
        model_given: source.given.clone(),
        polarity: source.polarity(),
    })
}
