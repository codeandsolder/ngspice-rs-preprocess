//! Source-instance geometry and temperature binding. Defaults must not turn
//! an omitted automatic diffusion geometry into an explicit zero.

use super::{HspiceBsim3JunctionInput, HspiceBsim3Junctions, JunctionLaw, finite_coefficient};
use anyhow::{Result, bail, ensure};
use model_compact_intrinsic::{
    BoundParameters, ModelVariant, MosDiffusionRule, MosDiffusionTerminal,
    MosLinearReverseGeometry, ParameterScope, ParameterValue, PreparedMosJunction,
    bsim3v33::{
        Error as ChannelError, JunctionGeometry, OccurrenceModifiers, OccurrencePreparation,
    },
};
use model_normalize_ngspice::model_card::ModelParameter;

/// Global element options resolved in their own lexical scope.
///
/// Explicit option dimensions are already SI; SCALE applies to raw instance fields.
/// The absent area/perimeter defaults are distinct from explicit zeroes.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HspiceBsim3OccurrenceOptions {
    pub element_scale: f64,
    pub default_width_m: f64,
    /// Drain, source order.
    pub default_area_m2: [Option<f64>; 2],
    pub default_perimeter_m: [Option<f64>; 2],
    pub default_squares: [f64; 2],
    /// Circuit operating temperature before the occurrence DTEMP offset.
    pub temperature_k: f64,
}

impl Default for HspiceBsim3OccurrenceOptions {
    fn default() -> Self {
        Self {
            element_scale: 1.,
            default_width_m: 1e-4,
            default_area_m2: [None; 2],
            default_perimeter_m: [None; 2],
            default_squares: [0.; 2],
            temperature_k: 298.15,
        }
    }
}

fn scaled(value: Option<f64>, scale: f64) -> Result<Option<f64>> {
    value
        .map(|raw| {
            let physical = raw * scale;
            ensure!(
                physical.is_finite(),
                "nonrepresentable scaled MOS instance geometry"
            );
            Ok(physical)
        })
        .transpose()
}

fn resolve_sharing(geo: f64) -> Result<[bool; 2]> {
    // HSPICE MOSFET Models Manual X-2005.09, pp. 53–54.
    match geo {
        0. => Ok([false, false]),
        1. => Ok([true, false]),
        2. => Ok([false, true]),
        3. => Ok([true, true]),
        _ => bail!("unsupported HSPICE BSIM3 GEO selector {geo}"),
    }
}

impl HspiceBsim3Junctions {
    const fn takes_default_geometry(&self) -> bool {
        match self.law {
            JunctionLaw::Berkeley { rules, .. } => {
                matches!(rules.diffusion, MosDiffusionRule::ExplicitPhysical)
            }
            JunctionLaw::LinearReverse { mode, .. } => {
                matches!(mode, MosLinearReverseGeometry::Explicit)
            }
        }
    }

    /// Resolve raw element coefficients in the occurrence scope, without
    /// applying the selected model's width multiplier twice. The caller
    /// supplies the effective electrical channel width from channel prep.
    /// ACM2/3 (and Berkeley automatic area calculation) ignore global area
    /// and perimeter defaults. Explicit element zeroes remain present.
    ///
    /// # Errors
    /// Invalid or duplicate instance coefficients, geometry, temperature,
    /// scaling or GEO selector.
    pub fn bind_occurrence_geometry(
        &self,
        fields: &[ModelParameter],
        options: HspiceBsim3OccurrenceOptions,
        gate_width_m: f64,
        mut evaluate: impl FnMut(&str) -> Result<f64>,
    ) -> Result<HspiceBsim3JunctionInput> {
        let scale = options.element_scale;
        let area_scale = scale * scale;
        ensure!(
            scale.is_finite() && scale > 0. && area_scale.is_finite() && area_scale > 0.,
            "invalid HSPICE MOS element scale"
        );
        let mut coefficient = |name| finite_coefficient(fields, &[name], &mut evaluate);
        let drawn_width_m = scaled(coefficient("W")?, scale)?.unwrap_or(options.default_width_m);
        let shared = resolve_sharing(coefficient("GEO")?.unwrap_or(0.))?;
        let mut diffusion = [MosDiffusionTerminal::default(); 2];
        for (index, (area, perimeter)) in [("AD", "PD"), ("AS", "PS")].into_iter().enumerate() {
            diffusion[index] = MosDiffusionTerminal {
                area_m2: scaled(coefficient(area)?, area_scale)?,
                perimeter_m: scaled(coefficient(perimeter)?, scale)?,
                shared: shared[index],
            };
        }
        let squares = [coefficient("NRD")?, coefficient("NRS")?];
        let operating_temperature_k = options.temperature_k + coefficient("DTEMP")?.unwrap_or(0.);
        self.apply_geometry_defaults(
            HspiceBsim3JunctionInput {
                drawn_width_m,
                gate_width_m,
                diffusion,
                squares,
                default_squares: options.default_squares,
                operating_temperature_k,
            },
            options,
        )
    }

    fn apply_geometry_defaults(
        &self,
        mut input: HspiceBsim3JunctionInput,
        options: HspiceBsim3OccurrenceOptions,
    ) -> Result<HspiceBsim3JunctionInput> {
        if self.takes_default_geometry() {
            for (index, terminal) in input.diffusion.iter_mut().enumerate() {
                terminal.area_m2 = terminal.area_m2.or(options.default_area_m2[index]);
                terminal.perimeter_m = terminal.perimeter_m.or(options.default_perimeter_m[index]);
            }
        }
        let HspiceBsim3JunctionInput {
            drawn_width_m,
            gate_width_m,
            diffusion,
            squares,
            operating_temperature_k,
            ..
        } = input;
        ensure!(
            drawn_width_m.is_finite()
                && drawn_width_m > 0.
                && gate_width_m.is_finite()
                && gate_width_m > 0.,
            "invalid BSIM3 occurrence width"
        );
        ensure!(
            operating_temperature_k.is_finite() && operating_temperature_k > 0.,
            "invalid BSIM3 occurrence temperature"
        );
        ensure!(
            diffusion
                .iter()
                .flat_map(|terminal| [terminal.area_m2, terminal.perimeter_m])
                .chain(squares)
                .flatten()
                .chain(options.default_squares)
                .all(|value| value.is_finite() && value >= 0.),
            "invalid BSIM3 occurrence geometry or diffusion squares"
        );
        Ok(input)
    }

    /// Build a physical junction policy for the selected v3.3 channel.
    /// The caller has already bound channel coefficients, dimensions and
    /// effective occurrence temperature. Supply the actual factor used to
    /// project drawn W into the channel's W (1 when unchanged); junction
    /// geometry must not apply a lithographic multiplier twice.
    ///
    /// # Errors
    /// Unsupported channel revision or invalid width projection.
    pub fn candidate_policy(
        &self,
        options: HspiceBsim3OccurrenceOptions,
        channel_width_multiplier: f64,
        modifiers: OccurrenceModifiers,
    ) -> Result<HspiceBsim3JunctionPolicy> {
        ensure!(
            self.variant == ModelVariant::Bsim3V33,
            "requires qualified BSIM3 v3.3 channel"
        );
        ensure!(
            channel_width_multiplier.is_finite() && channel_width_multiplier > 0.,
            "invalid BSIM3 channel width projection"
        );
        Ok(HspiceBsim3JunctionPolicy {
            junctions: self.clone(),
            options,
            channel_width_multiplier,
            modifiers,
        })
    }
}

/// Source-selected immutable junction coefficients and occurrence default rules.
/// Candidate fields are already SI and preserve explicit-zero/omitted semantics.
#[derive(Clone, Debug)]
pub struct HspiceBsim3JunctionPolicy {
    junctions: HspiceBsim3Junctions,
    options: HspiceBsim3OccurrenceOptions,
    channel_width_multiplier: f64,
    modifiers: OccurrenceModifiers,
}

impl HspiceBsim3JunctionPolicy {
    fn prepare_candidate(
        &self,
        instance: &BoundParameters,
        geometry: JunctionGeometry,
    ) -> Result<[PreparedMosJunction; 2]> {
        ensure!(
            instance.variant() == ModelVariant::Bsim3V33
                && instance.scope() == ParameterScope::Instance,
            "wrong BSIM3 channel candidate"
        );
        let value = |name| -> Result<Option<&ParameterValue>> {
            let slot = instance
                .variant()
                .parameter(ParameterScope::Instance, name)
                .ok_or_else(|| anyhow::anyhow!("unknown BSIM3 occurrence field {name}"))?
                .slot;
            Ok(instance.get_slot(slot))
        };
        let real = |name| -> Result<Option<f64>> {
            match value(name)? {
                None => Ok(None),
                Some(ParameterValue::Real(x)) => Ok(Some(*x)),
                _ => bail!("invalid BSIM3 real occurrence field {name}"),
            }
        };
        let geo = match value("geo")? {
            None => 0.,
            Some(ParameterValue::Integer(geo)) => f64::from(*geo),
            _ => bail!("invalid BSIM3 GEO occurrence field"),
        };
        let shared = resolve_sharing(geo)?;
        let mut diffusion = [MosDiffusionTerminal::default(); 2];
        for (index, (area, perimeter)) in [("ad", "pd"), ("as", "ps")].into_iter().enumerate() {
            diffusion[index] = MosDiffusionTerminal {
                area_m2: real(area)?,
                perimeter_m: real(perimeter)?,
                shared: shared[index],
            };
        }
        let input = self.junctions.apply_geometry_defaults(
            HspiceBsim3JunctionInput {
                drawn_width_m: geometry.drawn_width_m / self.channel_width_multiplier,
                gate_width_m: geometry.effective_width_m,
                diffusion,
                squares: [real("nrd")?, real("nrs")?],
                default_squares: self.options.default_squares,
                operating_temperature_k: geometry.temperature_k,
            },
            self.options,
        )?;
        self.junctions.prepare(input)
    }
}

impl OccurrencePreparation for HspiceBsim3JunctionPolicy {
    fn prepare_junctions(
        &self,
        instance: &BoundParameters,
        geometry: JunctionGeometry,
    ) -> Result<[PreparedMosJunction; 2], ChannelError> {
        self.prepare_candidate(instance, geometry)
            .map_err(|error| ChannelError::Domain(error.to_string()))
    }

    fn modifiers(&self) -> OccurrenceModifiers {
        self.modifiers
    }

    fn noise_compatible(&self) -> bool {
        // The native channel noise oracle does not qualify HSPICE junction
        // or series-resistance noise policies.
        false
    }
}
