//! `HiSIM2` occurrence setup, binning and passive topology.
//! Copyright (C) 2014 Hiroshima University & STARC; see package LICENSE.

use super::{
    HiSim2EnhancementChannel, HiSim2SeriesMode, PreparedHiSim2Model,
    additional_charge::{AdditionalCharge, prepare_additional_charge},
    bias::{HiSim2BiasPreparation, prepare_bias},
    channel::{HiSim2ChannelPreparation, prepare_channel},
    channel_charge::{HiSim2ChannelCharge, prepare_charge},
    conduction::{HiSim2Conduction, prepare_conduction},
    coupled::HiSim2Enhancement,
    electrostatic::{HiSim2GateElectrostatics, prepare_gate_electrostatics},
    impact::HiSim2ImpactIonization,
    integer,
    junction::{HiSim2Junction, prepare_junctions},
    leakage::{AuxiliaryCurrents, HiSim2Leakage, prepare_auxiliary_currents},
    nqs::{NqsPreparation, prepare_nqs},
    poisson::{HiSim2ChannelPoisson, prepare_poisson},
    post_gate::{HiSim2EffectiveDrain, HiSim2PolyDepletion, prepare_post_gate},
    real, rules, slot,
    sti::{HiSim2Sti, prepare_sti},
    temperature::{HiSim2Temperature, prepare_temperature},
    terminal_core::{HiSim2EnhancementCore, TerminalScale},
    threshold::{HiSim2Threshold, prepare_threshold},
};
use crate::{BoundParameters, ModelError, ModelVariant, ParameterScope, ParameterValue};

/// Source-defined gate and metallurgical dimensions in meters.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2Geometry {
    /// Gate length after XL adjustment.
    pub gate_length_m: f64,
    /// Gate width per finger after XW adjustment.
    pub gate_width_per_finger_m: f64,
    /// Metallurgical effective channel length.
    pub effective_length_m: f64,
    /// Metallurgical effective width per finger.
    pub effective_width_per_finger_m: f64,
    /// Effective width across all fingers.
    pub effective_width_m: f64,
    /// Length bin divisor.
    pub length_bin: f64,
    /// Width bin divisor.
    pub width_bin: f64,
}

/// Original source passive-network parameters, including explicit topology.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2Resistance {
    /// Native series-resistance treatment.
    pub mode: HiSim2SeriesMode,
    /// Drain and source prime-node allocation, respectively.
    pub series_prime: [bool; 2],
    /// Drain and source external series conductance in siemens.
    pub series_conductance_s: [f64; 2],
    /// Drain and source resistance used in intrinsic correction, in ohms.
    pub series_resistance_ohm: [f64; 2],
    /// Internal series noise conductances for positive CORSRD.
    pub internal_noise_conductance_s: [f64; 2],
    /// Gate prime-node allocation.
    pub gate_prime: bool,
    /// Gate conductance when CORG is active.
    pub gate_conductance_s: f64,
    /// Body network branches DB-B, BP-B, BP-SB, SB-B, BP-DB.
    pub body_conductance_s: Option<[f64; 5]>,
}

/// Resolved occurrence before nonlinear electrostatics.
#[derive(Clone, Debug, PartialEq)]
pub struct PreparedHiSim2Instance {
    parameters: BoundParameters,
    given: Box<[bool]>,
    geometry: HiSim2Geometry,
    resistance: HiSim2Resistance,
    binned: Box<[Option<f64>]>,
    temperature: HiSim2Temperature,
    junctions: [HiSim2Junction; 2],
    channel: HiSim2ChannelPreparation,
    bias: HiSim2BiasPreparation,
    gate: HiSim2GateElectrostatics,
    poisson: Option<HiSim2ChannelPoisson>,
    charge: Option<HiSim2ChannelCharge>,
    conduction: Option<HiSim2Conduction>,
    sti: Option<HiSim2Sti>,
    auxiliary_currents: AuxiliaryCurrents,
    terminal_scale: TerminalScale,
    additional_charge: AdditionalCharge,
    nqs: Option<NqsPreparation>,
    poly: HiSim2PolyDepletion,
    drain: Option<HiSim2EffectiveDrain>,
    threshold: HiSim2Threshold,
    surface_symmetry: f64,
    initial_conditions: [Option<f64>; 3],
}

impl PreparedHiSim2Instance {
    /// All occurrence-card inputs and resolved defaults in source units.
    #[must_use = "the parameter block contains the resolved occurrence"]
    pub const fn parameters(&self) -> &BoundParameters {
        &self.parameters
    }

    /// Original occurrence given bit.
    #[must_use = "given bits distinguish inherited values from explicit overrides"]
    pub fn explicitly_given(&self, slot: u16) -> bool {
        self.given.get(usize::from(slot)).copied().unwrap_or(false)
    }

    /// Source-defined gate and effective geometry.
    #[must_use = "the dimensions determine the constitutive laws"]
    pub const fn geometry(&self) -> HiSim2Geometry {
        self.geometry
    }

    /// Passive series, gate and body network configuration.
    #[must_use = "the network determines the device topology"]
    pub const fn resistance(&self) -> HiSim2Resistance {
        self.resistance
    }

    /// Size-binned model coefficient after native unit conversions.
    #[must_use = "the lookup distinguishes binned from non-binned parameters"]
    pub fn binned_model_slot(&self, slot: u16) -> Option<f64> {
        self.binned.get(usize::from(slot)).copied().flatten()
    }

    /// Absolute occurrence temperature (TEMP override plus DTEMP).
    #[must_use = "temperature determines the physical model laws"]
    pub const fn temperature_kelvin(&self) -> f64 {
        self.temperature.kelvin
    }

    /// Temperature-dependent material and junction coefficients.
    #[must_use = "these coefficients define the temperature-dependent constitutive laws"]
    pub const fn temperature(&self) -> &HiSim2Temperature {
        &self.temperature
    }

    /// Frozen polarity-normalized drain and source junction laws.
    #[must_use = "these laws contribute to the terminal current and charge residuals"]
    pub const fn junctions(&self) -> &[HiSim2Junction; 2] {
        &self.junctions
    }

    /// Layout- and temperature-dependent channel preparation.
    #[must_use = "these coefficients define the surface-potential and transport equations"]
    pub const fn channel(&self) -> &HiSim2ChannelPreparation {
        &self.channel
    }

    /// Frozen native bias-confinement and symmetry coefficients.
    #[must_use = "the coefficients determine bias-dependent surface-potential evaluation"]
    pub const fn bias(&self) -> HiSim2BiasPreparation {
        self.bias
    }

    /// Frozen gate oxide and symmetry electrostatics.
    #[must_use = "the coefficients determine the bias-dependent gate electrostatics"]
    pub const fn gate(&self) -> HiSim2GateElectrostatics {
        self.gate
    }

    /// Channel-end Poisson coefficients for enhancement-mode devices.
    #[must_use = "depletion-mode devices use a distinct electrostatic equation"]
    pub const fn poisson(&self) -> Option<HiSim2ChannelPoisson> {
        self.poisson
    }

    /// Frozen polysilicon depletion law.
    #[must_use = "the voltage drop contributes to the effective gate bias"]
    pub const fn poly_depletion(&self) -> HiSim2PolyDepletion {
        self.poly
    }

    /// Enhancement-mode effective drain-voltage law.
    #[must_use = "the drain-end Poisson equation uses the effective drain bias"]
    pub const fn effective_drain(&self) -> Option<HiSim2EffectiveDrain> {
        self.drain
    }

    /// Frozen short-channel, pocket and narrow-width threshold laws.
    #[must_use = "these corrections determine the effective gate bias"]
    pub const fn threshold(&self) -> HiSim2Threshold {
        self.threshold
    }

    /// Complete coupled electrostatic law for enhancement-mode occurrences.
    #[must_use = "depletion-mode occurrences use a different physical law"]
    pub fn enhancement(&self) -> Option<HiSim2Enhancement> {
        Some(HiSim2Enhancement {
            gate: self.gate,
            threshold: self.threshold,
            poly: self.poly,
            drain: self.drain?,
            poisson: self.poisson?,
            surface_symmetry: self.surface_symmetry,
        })
    }

    /// Intrinsic enhancement-mode channel charge and drift-diffusion integrals.
    #[must_use = "depletion-mode occurrences use a different physical charge law"]
    pub const fn channel_charge(&self) -> Option<HiSim2ChannelCharge> {
        self.charge
    }

    /// Frozen enhancement-mode channel-length modulation and mobility law.
    #[must_use = "depletion-mode occurrences require their own transport law"]
    pub const fn conduction(&self) -> Option<HiSim2Conduction> {
        self.conduction
    }

    /// Optional enhancement-mode STI edge-channel law.
    #[must_use = "the edge current is added before intrinsic series resistance is solved"]
    pub const fn sti(&self) -> Option<HiSim2Sti> {
        self.sti
    }

    /// Complete enhancement channel and intrinsic series-resistance solver.
    #[must_use = "depletion-mode occurrences require a distinct channel law"]
    pub fn enhancement_channel(&self) -> Option<HiSim2EnhancementChannel> {
        Some(HiSim2EnhancementChannel {
            bias: self.bias,
            electrostatics: self.enhancement()?,
            charge: self.charge?,
            conduction: self.conduction?,
            sti: self.sti,
            resistance: self.resistance,
        })
    }

    /// Prepare the physical enhancement channel and junction residual evaluator.
    #[must_use = "the enhancement core supplies conservative physical residuals"]
    pub fn enhancement_core(&self) -> Option<HiSim2EnhancementCore> {
        Some(HiSim2EnhancementCore {
            channel: self.enhancement_channel()?,
            geometry: self.geometry,
            impact: self.auxiliary_currents.impact,
            leakage: self.auxiliary_currents.leakage,
            junctions: self.junctions,
            scale: self.terminal_scale,
            additional_charge: self.additional_charge,
            nqs: self.nqs,
        })
    }

    /// Optional enhancement-mode impact-ionization and bulk-potential correction law.
    #[must_use = "impact ionization contributes to substrate and channel currents"]
    pub const fn impact(&self) -> Option<HiSim2ImpactIonization> {
        self.auxiliary_currents.impact
    }

    /// Frozen gate and gate-induced junction leakage laws.
    #[must_use = "leakage currents contribute to the terminal residuals"]
    pub const fn leakage(&self) -> HiSim2Leakage {
        self.auxiliary_currents.leakage
    }

    /// Integrate intrinsic quasi-static channel charges over the metallurgical area.
    ///
    /// The result excludes overlap, junction, lateral-field and NQS terms.
    /// The supplied solution must belong to this occurrence.
    #[must_use = "terminal charge is needed for conservative transient stamping"]
    pub fn intrinsic_terminal_charges(
        &self,
        solution: &super::HiSim2ChannelSolution,
    ) -> super::HiSim2IntrinsicChargePoint {
        super::terminal_charge::integrate(self.geometry, solution)
    }

    /// Explicit initial conditions in VDS, VGS, VBS order.
    /// Missing components are inherited from circuit terminal voltages by
    /// the consumer during initialization, not silently replaced by zero.
    #[must_use = "the values determine the initial device state"]
    pub const fn initial_conditions(&self) -> [Option<f64>; 3] {
        self.initial_conditions
    }
}

fn instance_slot(name: &str) -> Result<u16, ModelError> {
    ModelVariant::HiSim2
        .parameter(ParameterScope::Instance, name)
        .map(|spec| spec.slot)
        .ok_or_else(|| ModelError::UnknownParameter(name.to_owned()))
}

pub(super) fn occurrence_real(parameters: &BoundParameters, name: &str) -> Result<f64, ModelError> {
    let index = instance_slot(name)?;
    match parameters.get_slot(index) {
        Some(ParameterValue::Real(value)) => Ok(*value),
        _ => Err(ModelError::MissingDefaultDependency(index)),
    }
}

fn occurrence_integer(parameters: &BoundParameters, name: &str) -> Result<i32, ModelError> {
    let index = instance_slot(name)?;
    match parameters.get_slot(index) {
        Some(ParameterValue::Integer(value)) => Ok(*value),
        _ => Err(ModelError::MissingDefaultDependency(index)),
    }
}

fn defaults(
    model: &BoundParameters,
    source: &BoundParameters,
) -> Result<BoundParameters, ModelError> {
    let mut result = source.clone();
    for (name, value) in [
        ("l", 5e-6),
        ("w", 5e-6),
        ("ad", 0.),
        ("as", 0.),
        ("pd", 0.),
        ("ps", 0.),
        ("nrd", 0.),
        ("nrs", 0.),
        ("ngcon", 1.),
        ("xgw", 0.),
        ("xgl", 0.),
        ("nf", 1.),
        ("sa", 0.),
        ("sb", 0.),
        ("sd", 0.),
        ("temp", 27.),
        ("dtemp", 0.),
        ("m", 1.),
        ("sca", 0.),
        ("scb", 0.),
        ("scc", 0.),
        ("nsubcdfm", 0.),
    ] {
        let target = &mut result.values[usize::from(instance_slot(name)?)];
        if target.is_none() {
            *target = Some(ParameterValue::Real(value));
        }
    }
    for name in [
        "corbnet", "corg", "rbdb", "rbsb", "rbpb", "rbps", "rbpd", "mphdfm",
    ] {
        let target = &mut result.values[usize::from(instance_slot(name)?)];
        if let Some(ParameterValue::Integer(value)) = target
            && !(0..=1).contains(value)
        {
            return Err(ModelError::InvalidSelector {
                name: name.to_owned(),
                value: *value,
            });
        }
        if target.is_none() {
            *target = Some(
                model
                    .get_slot(slot(name)?)
                    .ok_or(ModelError::MissingDefaultDependency(slot(name)?))?
                    .clone(),
            );
        }
    }
    let off = &mut result.values[usize::from(instance_slot("off")?)];
    if off.is_none() {
        *off = Some(ParameterValue::Flag(false));
    }
    Ok(result)
}

pub(super) fn positive(value: f64, name: &'static str) -> Result<f64, ModelError> {
    if value.is_finite() && value > 0. {
        Ok(value)
    } else {
        Err(ModelError::InvalidPhysicalParameter(name))
    }
}

fn geometry(
    model: &BoundParameters,
    occurrence: &BoundParameters,
) -> Result<HiSim2Geometry, ModelError> {
    let fingers = positive(occurrence_real(occurrence, "nf")?, "nf")?;
    let length = positive(occurrence_real(occurrence, "l")?, "l")?;
    let width = positive(occurrence_real(occurrence, "w")?, "w")?;
    let gate_length_m = positive(length + real(model, "xl")?, "gate length")?;
    let gate_width_per_finger_m = positive(width / fingers + real(model, "xw")?, "gate width")?;
    let length_bin = positive(
        (gate_length_m * 1e6).powf(real(model, "lbinn")?),
        "length bin",
    )?;
    let width_bin = positive(
        (gate_width_per_finger_m * 1e6).powf(real(model, "wbinn")?),
        "width bin",
    )?;
    positive(length_bin * width_bin, "cross bin")?;
    let reduction = |base, offset, coefficient, shift, exponent| -> Result<f64, ModelError> {
        let power = real(model, exponent)?;
        Ok(real(model, offset)?
            + real(model, coefficient)?
                / 100_f64.powf(power)
                / positive(base + real(model, shift)?, "metallurgical geometry")?.powf(power))
    };
    let effective_length_m = (-2_f64).mul_add(
        reduction(gate_length_m, "xld", "ll", "lld", "lln")?,
        gate_length_m,
    );
    if !effective_length_m.is_finite() || effective_length_m <= 1e-9 {
        return Err(ModelError::InvalidPhysicalParameter(
            "effective channel length",
        ));
    }
    let effective_width_per_finger_m = positive(
        (-2_f64).mul_add(
            reduction(gate_width_per_finger_m, "xwd", "wl", "wld", "wln")?,
            gate_width_per_finger_m,
        ),
        "effective channel width",
    )?;
    Ok(HiSim2Geometry {
        gate_length_m,
        gate_width_per_finger_m,
        effective_length_m,
        effective_width_per_finger_m,
        effective_width_m: positive(
            effective_width_per_finger_m * fingers,
            "total effective width",
        )?,
        length_bin,
        width_bin,
    })
}

fn binning(
    model: &BoundParameters,
    geometry: HiSim2Geometry,
) -> Result<Box<[Option<f64>]>, ModelError> {
    let mut output = vec![None; model.values.len()];
    let value = |index| match model.get_slot(index) {
        Some(ParameterValue::Real(value)) => Ok(*value),
        _ => Err(ModelError::MissingDefaultDependency(index)),
    };
    for &[base, length, width, cross] in rules::BINNING {
        output[usize::from(base)] = Some(
            value(base)?
                + value(length)? / geometry.length_bin
                + value(width)? / geometry.width_bin
                + value(cross)? / (geometry.length_bin * geometry.width_bin),
        );
    }
    let vfbc = usize::from(slot("vfbc")?);
    let factor =
        1. + real(model, "vfbcl")? / (geometry.gate_length_m * 1e6).powf(real(model, "vfbclp")?);
    output[vfbc] = output[vfbc].map(|value| value * factor);
    // hsm2set.c converts only these binned fields to MKS.
    for (names, scale) in [
        (&["nsubc", "nsubp", "nsti", "nover"][..], 1e6),
        (
            &[
                "nsubpsti1",
                "nsubcsti1",
                "muesti1",
                "vmax",
                "glksd1",
                "nfalp",
            ][..],
            1e-2,
        ),
        (&["wfc", "nftrp"][..], 1e4),
        (&["glksd2", "gleak2", "glkb2", "gidl2"][..], 1e2),
        (&["gidl1"][..], 1e-1),
    ] {
        for name in names {
            let index = usize::from(slot(name)?);
            output[index] = output[index].map(|value| value * scale);
        }
    }
    for &[base, ..] in rules::BINNING {
        if !output[usize::from(base)].is_some_and(f64::is_finite) {
            return Err(ModelError::InvalidBinningParameter(base));
        }
    }
    Ok(output.into_boxed_slice())
}

fn resistance(
    model: &BoundParameters,
    occurrence: &BoundParameters,
    geometry: HiSim2Geometry,
) -> Result<HiSim2Resistance, ModelError> {
    let multiplier = positive(occurrence_real(occurrence, "m")?, "m")?;
    let sheet = real(model, "rsh")?.max(0.);
    let mode = integer(model, "corsrd")?;
    let mut series_prime = [false; 2];
    let mut series_resistance_ohm = [0.; 2];
    let mut series_conductance_s = [0.; 2];
    let mut internal_noise_conductance_s = [0.; 2];
    for (index, (terminal, squares)) in [("rd", "nrd"), ("rs", "nrs")].into_iter().enumerate() {
        let contact = real(model, terminal)?.max(0.);
        let resistance = sheet.mul_add(
            occurrence_real(occurrence, squares)?,
            contact / geometry.effective_width_m,
        );
        series_prime[index] = mode < 0 && (sheet > 0. || contact > 0.);
        series_resistance_ohm[index] = resistance;
        if resistance > 0. {
            if mode < 0 {
                series_conductance_s[index] = multiplier / resistance;
            }
            if mode > 0 && integer(model, "cothrml")? != 0 {
                internal_noise_conductance_s[index] = multiplier / resistance;
            }
        }
    }
    let gate_active = occurrence_integer(occurrence, "corg")? == 1;
    let gate_sheet = real(model, "rshg")?;
    let gate_conductance_s = if gate_active {
        let contacts = positive(occurrence_real(occurrence, "ngcon")?, "ngcon")?;
        let spacing = occurrence_real(occurrence, "xgw")?
            + geometry.effective_width_per_finger_m / (3. * contacts);
        let gate_length = positive(
            geometry.gate_length_m - occurrence_real(occurrence, "xgl")?,
            "gate contact length",
        )?;
        let gate_r =
            gate_sheet * spacing / (contacts * gate_length * occurrence_real(occurrence, "nf")?);
        multiplier / gate_r.max(1e-3)
    } else {
        0.
    };
    let body_conductance_s = if occurrence_integer(occurrence, "corbnet")? == 1 {
        let mut branches = [0.; 5];
        let minimum = real(model, "gbmin")?;
        for (conductance, name) in branches
            .iter_mut()
            .zip(["rbdb", "rbpb", "rbps", "rbsb", "rbpd"])
        {
            let resistance = occurrence_real(occurrence, name)?;
            *conductance = if resistance < 1e-3 {
                multiplier * 1e3
            } else {
                multiplier * (minimum + resistance.recip())
            };
        }
        Some(branches)
    } else {
        None
    };
    if series_resistance_ohm
        .iter()
        .chain(&series_conductance_s)
        .chain(&internal_noise_conductance_s)
        .chain(std::iter::once(&gate_conductance_s))
        .chain(body_conductance_s.iter().flatten())
        .any(|value| !value.is_finite())
    {
        return Err(ModelError::InvalidPhysicalParameter("resistance network"));
    }
    Ok(HiSim2Resistance {
        mode: match mode {
            1 => HiSim2SeriesMode::Implicit,
            2 => HiSim2SeriesMode::DrainCorrection,
            mode if mode < 0 => HiSim2SeriesMode::External,
            _ => HiSim2SeriesMode::Ignored,
        },
        series_prime,
        series_conductance_s,
        series_resistance_ohm,
        internal_noise_conductance_s,
        gate_prime: gate_active && gate_sheet > 0.,
        gate_conductance_s,
        body_conductance_s,
    })
}

fn occurrence_initial_conditions(source: &BoundParameters) -> Result<[Option<f64>; 3], ModelError> {
    let mut initial_conditions = [None; 3];
    if let Some(ParameterValue::RealVector(values)) = source.get_slot(instance_slot("ic")?) {
        if !(1..=3).contains(&values.len()) {
            return Err(ModelError::InvalidInitialConditions(values.len()));
        }
        for (target, &value) in initial_conditions.iter_mut().zip(values) {
            *target = Some(value);
        }
    }
    Ok(initial_conditions)
}

fn occurrence_temperature(
    source: &BoundParameters,
    parameters: &BoundParameters,
    circuit_temperature_kelvin: f64,
) -> Result<f64, ModelError> {
    positive(
        if source.get_slot(instance_slot("temp")?).is_some() {
            occurrence_real(parameters, "temp")? + 273.15
        } else {
            circuit_temperature_kelvin
        } + occurrence_real(parameters, "dtemp")?,
        "instance temperature",
    )
}

fn surface_symmetry(parameters: &BoundParameters) -> Result<f64, ModelError> {
    positive(real(parameters, "pzadd0")?, "surface symmetry voltage")
}

type EnhancementLaws = (
    Option<HiSim2ChannelPoisson>,
    Option<HiSim2ChannelCharge>,
    Option<HiSim2Conduction>,
);

fn prepare_enhancement_laws(
    model: &BoundParameters,
    binned: &[Option<f64>],
    channel: &HiSim2ChannelPreparation,
    geometry: HiSim2Geometry,
    temperature: &HiSim2Temperature,
) -> Result<EnhancementLaws, ModelError> {
    if channel.depletion_mode.is_some() {
        return Ok((None, None, None));
    }
    Ok((
        Some(prepare_poisson(&channel.electrostatics, temperature)?),
        Some(prepare_charge(&channel.electrostatics, temperature)),
        Some(prepare_conduction(
            model,
            binned,
            channel,
            geometry,
            temperature,
        )?),
    ))
}

/// Resolve occurrence defaults, size binning, geometry, temperature and passive topology.
///
/// Source dimensions are already scaled by the upstream netlist binding layer.
/// Invalid explicit body/gate selectors are rejected rather than silently reset.
///
/// # Errors
/// Wrong model/scope, invalid geometry, selectors, initial conditions, or nonfinite preparation.
pub fn prepare_hisim2_instance(
    model: &PreparedHiSim2Model,
    source: &BoundParameters,
    circuit_temperature_kelvin: f64,
) -> Result<PreparedHiSim2Instance, ModelError> {
    if source.variant() != ModelVariant::HiSim2 || source.scope() != ParameterScope::Instance {
        return Err(ModelError::WrongModelScope);
    }
    positive(circuit_temperature_kelvin, "circuit temperature")?;
    let parameters = defaults(model.parameters(), source)?;
    let initial_conditions = occurrence_initial_conditions(source)?;
    let temperature_kelvin =
        occurrence_temperature(source, &parameters, circuit_temperature_kelvin)?;
    let geometry = geometry(model.parameters(), &parameters)?;
    let binned = binning(model.parameters(), geometry)?;
    let resistance = resistance(model.parameters(), &parameters, geometry)?;
    let temperature = prepare_temperature(
        model.parameters(),
        &parameters,
        geometry,
        &binned,
        temperature_kelvin,
    )?;
    let junctions = prepare_junctions(
        model.parameters(),
        &parameters,
        geometry,
        &binned,
        temperature,
        circuit_temperature_kelvin,
    )?;
    let channel = prepare_channel(
        model.parameters(),
        &parameters,
        source,
        &binned,
        geometry,
        &temperature,
        model.polarity(),
    )?;
    let bias = prepare_bias(model.parameters(), &channel.electrostatics)?;
    let gate = prepare_gate_electrostatics(
        model.parameters(),
        &binned,
        &channel.electrostatics,
        &temperature,
        model.polarity(),
    )?;
    let (poisson, charge, conduction) = prepare_enhancement_laws(
        model.parameters(),
        &binned,
        &channel,
        geometry,
        &temperature,
    )?;
    let (poly, drain) = prepare_post_gate(model.parameters(), &binned, &channel, &temperature)?;
    let sti = prepare_sti(
        model.parameters(),
        &binned,
        &channel,
        &temperature,
        occurrence_real(&parameters, "nf")?,
    )?;
    let threshold = prepare_threshold(model.parameters(), &binned, &channel, geometry)?;
    let auxiliary_currents = prepare_auxiliary_currents(
        model.parameters(),
        &binned,
        &channel,
        geometry,
        &temperature,
        threshold.flatband(),
    )?;
    Ok(PreparedHiSim2Instance {
        nqs: prepare_nqs(model.parameters())?,
        additional_charge: prepare_additional_charge(
            model,
            &binned,
            &channel,
            geometry,
            &temperature,
        )?,
        terminal_scale: TerminalScale::new(model.polarity(), occurrence_real(&parameters, "m")?),
        parameters,
        given: source.values.iter().map(Option::is_some).collect(),
        geometry,
        resistance,
        binned,
        temperature,
        junctions,
        channel,
        bias,
        gate,
        poisson,
        charge,
        conduction,
        sti,
        auxiliary_currents,
        poly,
        drain,
        threshold,
        surface_symmetry: surface_symmetry(model.parameters())?,
        initial_conditions,
    })
}
