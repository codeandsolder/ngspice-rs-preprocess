//! Occurrence-local native BSIM4 stress and well-proximity corrections.
//!
//! The native reference's final MULU0 assignment deliberately uses the
//! original size-level mobility, not the earlier stress/WPE mobility.

mod layout;

use crate::bsim4_numeric::{finite, positive};
use crate::{
    Bsim4Bias, Bsim4EffectiveSize, Bsim4Electrostatics, Bsim4InstanceDefaults, Bsim4ModelDefaults,
    Bsim4PrimaryCoefficients, ModelError, MosPolarity, PreparedBsim4PhysicalOccurrence,
};

use model_kernel_api::taylor::{GuardRecorder, arithmetic::Scalar};

type Result<T> = std::result::Result<T, ModelError>;

/// Native local coefficients after layout stress, WPE and instance inputs.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bsim4NativeChannelCoefficients {
    pub threshold_v: f64,
    pub flatband_v: f64,
    pub k2: f64,
    pub dibl: f64,
    pub saturation_velocity_m_per_s: f64,
    pub mobility_m2_per_vs: f64,
    pub k2_oxide_scaled: f64,
    pub body_bias_limit_v: f64,
    pub flatband_surface_factors_v: [f64; 2],
    pub zero_bias_flatband_v: f64,
}

/// Exact native size-level and instance-specific prepared channel inputs.
#[derive(Clone, Debug, PartialEq)]
pub struct Bsim4NativeChannel {
    pub size: Bsim4Electrostatics,
    pub local: Bsim4NativeChannelCoefficients,
    pub layout: Bsim4LayoutEffects,
}

/// Resolved layout effects, including diagnostic information for the
/// native mobility corrections overwritten by the later MULU0 assignment.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bsim4LayoutEffects {
    pub stress_active: bool,
    pub stress_mobility_factor: f64,
    pub stress_velocity_factor: f64,
    pub threshold_shift_v: f64,
    pub k2_shift: f64,
    pub dibl_shift: f64,
    /// Resolved SCA, SCB, SCC, and SC, preserving release-specific clamps.
    pub well_coefficients: [f64; 4],
    pub well_effective: f64,
    pub well_mobility_factor: f64,
    pub stress_velocity_parameter_clamped: bool,
    pub well_clamped: [bool; 4],
    pub well_mobility_clamped: bool,
}

impl Default for Bsim4LayoutEffects {
    fn default() -> Self {
        Self {
            stress_active: false,
            stress_mobility_factor: 1.,
            stress_velocity_factor: 1.,
            threshold_shift_v: 0.,
            k2_shift: 0.,
            dibl_shift: 0.,
            well_coefficients: [0.; 4],
            well_effective: 0.,
            well_mobility_factor: 1.,
            stress_velocity_parameter_clamped: false,
            well_clamped: [false; 4],
            well_mobility_clamped: false,
        }
    }
}

fn local(
    model: &Bsim4ModelDefaults,
    instance: &Bsim4InstanceDefaults<'_>,
    size: &Bsim4Electrostatics,
    layout: Bsim4LayoutEffects,
) -> Result<Bsim4NativeChannelCoefficients> {
    let sign: f64 = if model.polarity() == MosPolarity::Nmos {
        1.
    } else {
        -1.
    };
    let shift = instance.required("delvto")?;
    let threshold = finite(
        size.body.threshold_v + layout.threshold_shift_v + shift,
        "VTH0",
    )?;
    let flatband = finite(sign.mul_add(shift, size.body.flatband_v), "VFB")?;
    let k2 = finite(size.body.k2 + layout.k2_shift, "K2")?;
    let phi = size.depletion.surface_potential_v;
    let surface = sign.mul_add(threshold, -flatband) - phi;
    let limit = if k2 < 0. {
        let t0 = 0.5 * size.body.k1 / k2;
        (0.9 * t0.mul_add(-t0, phi)).clamp(-30., -3.)
    } else {
        -30.
    }
    .min(size.body.vbm_v);
    let oxide = size.material.oxide;
    Ok(Bsim4NativeChannelCoefficients {
        threshold_v: threshold,
        flatband_v: flatband,
        k2,
        dibl: finite(size.transport.offsets.dibl + layout.dibl_shift, "ETA0")?,
        saturation_velocity_m_per_s: finite(
            size.transport.mobility.saturation_velocity_m_per_s * layout.stress_velocity_factor,
            "VSAT",
        )?,
        mobility_m2_per_vs: finite(
            size.transport.mobility.operating_low_field_si * instance.required("mulu0")?,
            "MULU0",
        )?,
        k2_oxide_scaled: finite(
            k2 * oxide.electrical_thickness_m / oxide.mobility_reference_thickness_m,
            "K2OX",
        )?,
        body_bias_limit_v: finite(limit, "VBSC")?,
        flatband_surface_factors_v: [
            finite(
                (if sign > 0. { 2. } else { 2.5 } * surface).max(0.),
                "VTFBPHI1",
            )?,
            finite((4. * surface).max(0.), "VTFBPHI2")?,
        ],
        zero_bias_flatband_v: finite(
            sign.mul_add(threshold, size.bias.zero_bias_flatband_factor_v),
            "VFBZB",
        )?,
    })
}

/// A prepared physical stage providing the germ needed by a downstream law.
pub trait Bsim4Prerequisite {
    type Point<S: Scalar>;

    /// Evaluate this stage for the supplied normalized terminal coordinates.
    ///
    /// # Errors
    /// The physical stage cannot represent the requested germ.
    fn evaluate_stage<S: Scalar>(
        &self,
        voltages: Bsim4Bias<S>,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<Self::Point<S>>;
}

/// A constitutive law evaluated using the germ of its prerequisite stage.
pub trait Bsim4DependentLaw<P: Bsim4Prerequisite> {
    type Point<S: Scalar>;

    /// Evaluate the downstream physical law without recomputing its stage.
    ///
    /// # Errors
    /// The constitutive law cannot represent the requested germ.
    fn evaluate_law<S: Scalar>(
        &self,
        voltages: Bsim4Bias<S>,
        point: P::Point<S>,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<Self::Point<S>>;
}

/// A constitutive law with its already-prepared prerequisite stage.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct PreparedBsim4Pair<P, L> {
    stage: P,
    law: L,
}

impl<P: Bsim4Prerequisite, L: Bsim4DependentLaw<P>> PreparedBsim4Pair<P, L> {
    /// Evaluate the common physical germ, then the dependent law.
    ///
    /// # Errors
    /// Nonrepresentable bias, prerequisite stage or dependent law germ.
    pub fn evaluate<S: Scalar>(
        &self,
        voltages: Bsim4Bias<S>,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<L::Point<S>> {
        let point = self.stage.evaluate_stage(voltages, guards)?;
        self.law.evaluate_law(voltages, point, guards)
    }
}

impl Bsim4InstanceDefaults<'_> {
    pub(super) fn prepare_native_pair<P, L>(
        &self,
        temperature_k: f64,
        prepare_stage: impl FnOnce(&Bsim4ModelDefaults, &Bsim4NativeChannel) -> Result<P>,
        prepare_law: impl FnOnce(&Bsim4ModelDefaults, &Bsim4NativeChannel) -> Result<L>,
    ) -> Result<PreparedBsim4Pair<P, L>> {
        let native = self.prepare_native_channel(temperature_k)?;
        let model = self.model();
        Ok(PreparedBsim4Pair {
            stage: prepare_stage(model, &native)?,
            law: prepare_law(model, &native)?,
        })
    }

    /// Resolve native occurrence-local channel coefficients from its original
    /// model and the requested circuit temperature.
    ///
    /// # Errors
    /// Invalid model or instance geometry, temperature, or layout arithmetic.
    pub fn prepare_native_channel(&self, temperature_k: f64) -> Result<Bsim4NativeChannel> {
        positive(self.required("m")?, "M")?;
        let model = self.model();
        let size = model.prepare_electrostatics(
            self.required("l")?,
            self.required("w")?,
            self.required("nf")?,
            temperature_k,
        )?;
        self.complete_channel(size)
    }

    /// Compose an independently selected physical occurrence policy with
    /// the exact channel before computing dependent electrostatics.
    ///
    /// # Errors
    /// Invalid physical inputs, inconsistent policy, or native instance
    /// modifiers duplicated by the supplied occurrence policy.
    pub fn prepare_composed_channel<E: From<ModelError>>(
        &self,
        temperature_k: f64,
        policy: impl FnOnce(
            Bsim4EffectiveSize,
            Bsim4PrimaryCoefficients,
        ) -> std::result::Result<PreparedBsim4PhysicalOccurrence, E>,
    ) -> std::result::Result<(Bsim4NativeChannel, PreparedBsim4PhysicalOccurrence), E> {
        positive(self.required("m")?, "M")?;
        if !matches!(self.required("delvto")?, 0.) || !matches!(self.required("mulu0")?, 1.) {
            return Err(ModelError::InvalidPhysicalParameter(
                "duplicate BSIM4 occurrence modifiers",
            )
            .into());
        }
        let primary = self.model().prepare_primary_electrostatics(
            self.required("l")?,
            self.required("w")?,
            self.required("nf")?,
            temperature_k,
        )?;
        let physical = policy(primary.size(), primary.coefficients())?;
        let channel = self.complete_channel(primary.complete_modified(physical.channel)?)?;
        Ok((channel, physical))
    }

    fn complete_channel(&self, size: Bsim4Electrostatics) -> Result<Bsim4NativeChannel> {
        let model = self.model();
        let layout = layout::effects(model, self, &size)?;
        let local = local(model, self, &size, layout)?;
        Ok(Bsim4NativeChannel {
            size,
            local,
            layout,
        })
    }
}
