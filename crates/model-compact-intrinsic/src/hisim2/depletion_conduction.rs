//! `HiSIM2` depletion-mode projected-charge and conduction law.
//! Copyright (C) 2014 Hiroshima University & STARC; see package LICENSE.

mod charge;
mod math;
mod mobility;

use super::{
    PreparedHiSim2Instance,
    channel::{Inputs, SILICON_PERMITTIVITY},
    integer,
    temperature::ELECTRON_CHARGE,
};
use crate::{ModelError, differential::Jet};
use charge::Sheets;
use mobility::{Mobility, Transport};

type D<const N: usize> = Jet<f64, N>;

/// Number of independent local bias and projected-potential coordinates.
pub const HISIM2_DEPLETION_CONDUCTION_COORDINATES: usize = 13;

/// Local projected potentials after solving the endpoint Poisson law.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2ProjectedEndpoint {
    /// Surface, film and film/substrate junction potentials, in volts.
    pub potentials_v: [f64; 3],
    /// Native full-depletion projection active (fully depleted junction in region 1 or 3).
    pub fully_projected: bool,
}

/// Local channel coordinates after gate/body correction and endpoint solution.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2DepletionConductionInput {
    /// Original, polarity- and orientation-normalized drain voltage.
    pub drain_v: f64,
    /// Symmetry-adjusted drain voltage (VDSZ).
    pub drain_symmetry_v: f64,
    /// Symmetry-adjusted body voltage (VBSZ).
    pub body_symmetry_v: f64,
    /// Confined body voltage used by the Poisson equations (VBSC).
    pub body_v: f64,
    /// Effective oxide capacitance per area, in F/m².
    pub oxide_capacitance_f_m2: f64,
    /// Resistive effective drain voltage (VDSEFF0).
    pub resistive_drain_v: f64,
    /// Source projected endpoint, with zero quasi-Fermi potential.
    pub source: HiSim2ProjectedEndpoint,
    /// Drain projected endpoint.
    pub drain: HiSim2ProjectedEndpoint,
    /// Drain endpoint quasi-Fermi potential.
    pub drain_quasi_fermi_v: f64,
}

/// Differentiated value in a local conduction result.
///
/// Partial order: VDSORG, VDSZ, VBSZ, VBSC, Cox, VDSEFF0, source S/B/J,
/// drain S/B/J, drain quasi-Fermi potential. These are independent coordinates;
/// compose with the endpoint and drain-map derivatives for terminal Jacobians.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2ConductionDifferential {
    /// Physical value in the units of the containing result field.
    pub value: f64,
    /// Local analytic partial derivatives.
    pub partials: [f64; HISIM2_DEPLETION_CONDUCTION_COORDINATES],
}

impl From<D<HISIM2_DEPLETION_CONDUCTION_COORDINATES>> for HiSim2ConductionDifferential {
    fn from(value: D<HISIM2_DEPLETION_CONDUCTION_COORDINATES>) -> Self {
        Self {
            value: value.value,
            partials: value.gradient,
        }
    }
}

/// Projected endpoint sheet charges, in C/m², with native signed conventions.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2DepletionSheets {
    /// Total signed surface sheet.
    pub surface: HiSim2ConductionDifferential,
    /// Surface electron sheet.
    pub electrons: HiSim2ConductionDifferential,
    /// Surface film-depletion sheet.
    pub surface_depletion: HiSim2ConductionDifferential,
    /// Minority-carrier substrate sheet.
    pub minority: HiSim2ConductionDifferential,
    /// Film junction depletion sheet.
    pub film: HiSim2ConductionDifferential,
    /// Substrate junction depletion sheet.
    pub substrate: HiSim2ConductionDifferential,
    /// Front transport mobile sheet (distinct from total surface charge).
    pub front: HiSim2ConductionDifferential,
}

impl From<Sheets<HISIM2_DEPLETION_CONDUCTION_COORDINATES>> for HiSim2DepletionSheets {
    fn from(s: Sheets<HISIM2_DEPLETION_CONDUCTION_COORDINATES>) -> Self {
        Self {
            surface: s.surface.into(),
            electrons: s.electrons.into(),
            surface_depletion: s.surface_depletion.into(),
            minority: s.minority.into(),
            film: s.film.into(),
            substrate: s.substrate.into(),
            front: s.front.into(),
        }
    }
}

/// Intrinsic depletion channel contribution before occurrence scaling and polarity conversion.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2DepletionConductionPoint {
    /// Projected sheet charge at source and drain respectively.
    pub endpoints: [HiSim2DepletionSheets; 2],
    /// Source residual-film and back-channel mobile sheets (C/m²).
    pub parallel_sheets: [HiSim2ConductionDifferential; 2],
    /// Internal guarded surface potential difference in volts.
    pub channel_drop: HiSim2ConductionDifferential,
    /// Smoothed channel drop for the effective-field law, in volts.
    pub smoothed_drop: HiSim2ConductionDifferential,
    /// Drift/diffusion balance before mobility and geometry multiplication, C/m².
    pub drift_diffusion: HiSim2ConductionDifferential,
    /// Front, residual-film and back-channel mobilities (m²/(V s)).
    pub mobility: [HiSim2ConductionDifferential; 3],
    /// Front, residual-film and back-channel currents in amperes.
    pub currents: [HiSim2ConductionDifferential; 3],
    /// PTL/GDL parasitic channel contribution, in amperes.
    pub parasitic_current: HiSim2ConductionDifferential,
    /// Sum of intrinsic and parasitic channel currents, in amperes.
    pub total_current: HiSim2ConductionDifferential,
    /// Current after the native intrinsic series-resistance correction, in amperes.
    pub corrected_current: HiSim2ConductionDifferential,
    /// Native Qbu and Qiu sheet densities in C/m².
    pub charge_density: [HiSim2ConductionDifferential; 2],
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct ConductionPreparation {
    thickness: f64,
    front_phonon_power: f64,
    parallel_phonon_power: f64,
    front_velocity_power: f64,
    parallel_velocity_power: f64,
    roughness_scale: f64,
    symmetry_root: f64,
    parasitic_power: f64,
    parasitic_drain_power: f64,
    intrinsic_series: bool,
}

impl ConductionPreparation {
    pub(super) fn prepare(input: &Inputs<'_>) -> Result<Self, ModelError> {
        use super::instance::positive;
        Ok(Self {
            thickness: positive(input.model("tndep")?, "depletion film thickness")?,
            front_phonon_power: positive(input.model("mueph0")?, "front phonon power")?,
            parallel_phonon_power: positive(input.model("depmueph0")?, "depletion phonon power")?,
            front_velocity_power: positive(input.model("bb")?, "front velocity power")?,
            parallel_velocity_power: positive(input.model("depbb")?, "depletion velocity power")?,
            roughness_scale: positive(input.bin("muesr1")?, "roughness mobility")?,
            symmetry_root: positive(input.model("vzadd0")?, "symmetry voltage")?.sqrt(),
            parasitic_power: input.model("ptp")?,
            parasitic_drain_power: input.model("pt2")?,
            intrinsic_series: integer(input.model, "corsrd")? == 2,
        })
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct Material {
    beta: f64,
    thickness: f64,
    film_charge: f64,
    substrate_charge: f64,
    film_width_factor: f64,
    substrate_width_factor: f64,
    film_drop: f64,
    built_in: f64,
    bulk_charge: f64,
    log_carrier_ratio: f64,
}

/// Frozen projected-charge and conduction law for a depletion-mode occurrence.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2DepletionConduction {
    material: Material,
    mobility: [Mobility; 3],
    width: f64,
    length: f64,
    beta_width_length: f64,
    drift_smoothing: f64,
    inversion_field: f64,
    inversion_length: f64,
    roughness_power: f64,
    roughness_scale: f64,
    symmetry_root: f64,
    parasitic_coefficients: [f64; 3],
    parasitic_power: f64,
    parasitic_drain_power: f64,
    series_resistance: Option<f64>,
}

impl PreparedHiSim2Instance {
    /// Obtain the independent depletion-mode constitutive law.
    #[must_use = "enhancement devices use a distinct channel law"]
    pub fn depletion_conduction(&self) -> Option<HiSim2DepletionConduction> {
        let c = self.channel();
        let mode = c.depletion_mode?;
        let prep = mode.conduction;
        let vt = self.temperature().thermal_voltage_v;
        let beta = vt.recip();
        let film_charge = ELECTRON_CHARGE * mode.doping_m3;
        let substrate_charge = ELECTRON_CHARGE * c.doping.substrate_m3;
        let bulk_charge = c.electrostatics.bulk_charge[0];
        let material = Material {
            beta,
            thickness: prep.thickness,
            film_charge,
            substrate_charge,
            film_width_factor: 2. * SILICON_PERMITTIVITY / film_charge,
            substrate_width_factor: 2. * SILICON_PERMITTIVITY / substrate_charge,
            film_drop: film_charge * prep.thickness * prep.thickness / (2. * SILICON_PERMITTIVITY),
            built_in: mode.potentials_v[1],
            bulk_charge,
            log_carrier_ratio: c.electrostatics.bulk_charge[1].ln(),
        };
        let parallel = mode.mobility.map(|coulomb| Mobility {
            coulomb,
            phonon: mode.phonon_temperature[0],
            phonon_power: prep.parallel_phonon_power,
            velocity: mode.velocity_m_s,
            velocity_power: prep.parallel_velocity_power,
        });
        let front = Mobility {
            coulomb: c.mobility.coulomb,
            phonon: c.mobility.phonon_temperature[0],
            phonon_power: prep.front_phonon_power,
            velocity: self.temperature().saturation_velocity_m_s,
            velocity_power: prep.front_velocity_power,
        };
        let g = self.geometry();
        Some(HiSim2DepletionConduction {
            material,
            mobility: [front, parallel[0], parallel[1]],
            width: g.effective_width_m,
            length: g.effective_length_m,
            beta_width_length: g.effective_width_m * vt / g.effective_length_m,
            drift_smoothing: bulk_charge
                * math::positive_root_remainder(D::<0>::constant(beta * 0.08)).value,
            inversion_field: c.mobility.effective_field[1],
            inversion_length: c.mobility.inversion_length,
            roughness_power: c.mobility.roughness,
            roughness_scale: prep.roughness_scale,
            symmetry_root: prep.symmetry_root,
            parasitic_coefficients: c.transport.parasitic_channel,
            parasitic_power: prep.parasitic_power,
            parasitic_drain_power: prep.parasitic_drain_power,
            series_resistance: prep
                .intrinsic_series
                .then_some(self.resistance().series_resistance_ohm[0]),
        })
    }
}

#[derive(Clone, Copy)]
struct Endpoint<const N: usize> {
    surface: D<N>,
    layer: D<N>,
    junction: D<N>,
    quasi_fermi: D<N>,
    fully_projected: bool,
}

struct Bias<const N: usize> {
    drain: D<N>,
    drain_symmetry: D<N>,
    body_symmetry: D<N>,
    body: D<N>,
    oxide: D<N>,
    resistive_drain: D<N>,
    source: Endpoint<N>,
    drain_endpoint: Endpoint<N>,
}

impl Bias<HISIM2_DEPLETION_CONDUCTION_COORDINATES> {
    fn new(input: HiSim2DepletionConductionInput) -> Result<Self, ModelError> {
        let [ss, sb, sj] = input.source.potentials_v;
        let [ds, db, dj] = input.drain.potentials_v;
        let values = [
            input.drain_v,
            input.drain_symmetry_v,
            input.body_symmetry_v,
            input.body_v,
            input.oxide_capacitance_f_m2,
            input.resistive_drain_v,
            ss,
            sb,
            sj,
            ds,
            db,
            dj,
            input.drain_quasi_fermi_v,
        ];
        if !values.into_iter().all(f64::is_finite)
            || input.drain_v < 0.
            || input.resistive_drain_v < 0.
            || input.oxide_capacitance_f_m2 <= 0.
        {
            return Err(ModelError::InvalidPhysicalParameter(
                "depletion conduction coordinates",
            ));
        }
        let [
            drain,
            drain_symmetry,
            body_symmetry,
            body,
            oxide,
            resistive_drain,
            ss,
            sb,
            sj,
            ds,
            db,
            dj,
            du,
        ] = std::array::from_fn(|i| D::coordinate(values[i], i));
        Ok(Self {
            drain,
            drain_symmetry,
            body_symmetry,
            body,
            oxide,
            resistive_drain,
            source: Endpoint {
                surface: ss,
                layer: sb,
                junction: sj,
                quasi_fermi: D::constant(0.),
                fully_projected: input.source.fully_projected,
            },
            drain_endpoint: Endpoint {
                surface: ds,
                layer: db,
                junction: dj,
                quasi_fermi: du,
                fully_projected: input.drain.fully_projected,
            },
        })
    }
}

impl HiSim2DepletionConduction {
    /// Evaluate the local constitutive law and independent analytic partials.
    ///
    /// This is the native internal law, including its surface-drop rounding
    /// guard. The complete physical terminal law must enforce exact zero-drain
    /// conduction after composing the two endpoint solutions.
    ///
    /// # Errors
    /// Nonfinite or nonphysical projected coordinates, invalid preparation or result.
    pub fn evaluate(
        &self,
        input: HiSim2DepletionConductionInput,
    ) -> Result<HiSim2DepletionConductionPoint, ModelError> {
        let bias = Bias::new(input)?;
        let (source, parallel) = self.source_sheets(bias.source, bias.body)?;
        let drain = self.drain_sheets(bias.drain_endpoint, bias.body)?;
        let transport = self.transport(&bias, source, drain, parallel);
        let bulk = -(source.minority + drain.minority + source.substrate + drain.substrate) * 0.5;
        let inversion = -(source.electrons
            + drain.electrons
            + source.surface_depletion
            + drain.surface_depletion
            + source.film
            + drain.film)
            * 0.5;
        let Transport {
            drop,
            balance,
            mobility,
            currents,
            smoothed_drop,
            parasitic,
            total,
            corrected,
        } = transport;
        if !source
            .fields()
            .into_iter()
            .chain(drain.fields())
            .chain(parallel)
            .chain(mobility)
            .chain(currents)
            .chain([
                drop,
                balance,
                smoothed_drop,
                parasitic,
                total,
                corrected,
                bulk,
                inversion,
            ])
            .all(D::finite)
        {
            return Err(ModelError::InvalidPhysicalParameter(
                "depletion conduction result",
            ));
        }
        Ok(HiSim2DepletionConductionPoint {
            endpoints: [source.into(), drain.into()],
            parallel_sheets: parallel.map(Into::into),
            channel_drop: drop.into(),
            smoothed_drop: smoothed_drop.into(),
            drift_diffusion: balance.into(),
            mobility: mobility.map(Into::into),
            currents: currents.map(Into::into),
            parasitic_current: parasitic.into(),
            total_current: total.into(),
            corrected_current: corrected.into(),
            charge_density: [bulk.into(), inversion.into()],
        })
    }
}
