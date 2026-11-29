//! The separate linear-reverse source junction modes (ACM 0–3).

use super::{HspiceJunctionSourceOptions, HspiceMosJunctionMode, bsim3_junction::Coefficients};
use anyhow::{Result, bail, ensure};
use model_compact_intrinsic::{
    MosBottomDensity, MosDepletionShape, MosDepletionTemperatureCoefficients,
    MosDepletionThermalLaw, MosJunctionBandgap, MosJunctionDepletion, MosJunctionSaturation,
    MosLinearReverseGeometry, MosLinearReverseModel, MosSaturationFallback,
    mos_abrupt_junction_area_capacitance,
};

/// Family-specific source defaults for the common chapter-2 junction model.
#[derive(Clone, Copy)]
pub(super) struct LinearReverseDefaults {
    pub bottom_capacitance: BottomCapacitanceDefault,
    pub bottom_potential: f64,
    pub sidewall_potential: Option<f64>,
}

/// The source default is selected independently from explicit CJ units.
#[derive(Clone, Copy)]
pub(super) enum BottomCapacitanceDefault {
    Fixed(f64),
    /// Generic area-based MOS diode default, with the selected compact
    /// model family's nominal substrate-doping default.
    DopingOrAspec {
        substrate_doping_cm3: f64,
    },
}

impl HspiceMosJunctionMode {
    pub(super) const fn linear_reverse_geometry(self) -> Option<MosLinearReverseGeometry> {
        match self {
            Self::HspiceExplicit => Some(MosLinearReverseGeometry::Explicit),
            Self::HspiceWidthNormalized => Some(MosLinearReverseGeometry::WidthNormalized),
            Self::HspiceIsolated => Some(MosLinearReverseGeometry::Isolated),
            Self::HspiceStacked => Some(MosLinearReverseGeometry::Stacked),
            _ => None,
        }
    }
}

impl<F: FnMut(&str) -> Result<f64>> Coefficients<'_, F> {
    fn bandgap(&mut self, aspec: bool) -> Result<MosJunctionBandgap> {
        match self.real(&["TLEV"], f64::from(u8::from(aspec)))? {
            0. | 1. => Ok(MosJunctionBandgap::SILICON),
            2. => Ok(MosJunctionBandgap {
                zero_temperature_ev: self.real(&["EG"], 1.16)?,
                alpha_ev_per_k: self.real(&["GAP1"], 7.02e-4)?,
                beta_k: self.real(&["GAP2"], 1108.)?,
            }),
            value => bail!("unsupported MOS TLEV selector {value}"),
        }
    }

    fn depletion_laws(&mut self, aspec: bool) -> Result<[MosDepletionThermalLaw; 3]> {
        let selector = self.real(&["TLEVC"], f64::from(u8::from(aspec)))?;
        let [bottom, side] = match selector {
            0. => [MosDepletionThermalLaw::Semiconductor; 2],
            1. => [
                MosDepletionThermalLaw::Linear(MosDepletionTemperatureCoefficients {
                    capacitance_per_k: self.real(&["CTA"], 0.)?,
                    potential_v_per_k: self.real(&["PTA"], 0.)?,
                }),
                MosDepletionThermalLaw::Linear(MosDepletionTemperatureCoefficients {
                    capacitance_per_k: self.real(&["CTP"], 0.)?,
                    potential_v_per_k: self.real(&["PTP"], 0.)?,
                }),
            ],
            2. => [
                MosDepletionThermalLaw::PotentialPower {
                    potential_v_per_k: self.real(&["PTA"], 0.)?,
                },
                MosDepletionThermalLaw::PotentialPower {
                    potential_v_per_k: self.real(&["PTP"], 0.)?,
                },
            ],
            3. => [MosDepletionThermalLaw::SemiconductorTangent; 2],
            value => bail!("unsupported MOS TLEVC selector {value}"),
        };
        Ok([bottom, side, side])
    }

    fn resolve_bottom_capacitance(
        &mut self,
        default: BottomCapacitanceDefault,
        mode: MosLinearReverseGeometry,
        aspec: bool,
        scale: f64,
        potential: f64,
    ) -> Result<f64> {
        if let Some(raw) = self.optional(&["CJ", "CDB", "CSB", "CJA"])? {
            let density = raw / scale;
            ensure!(density.is_finite(), "nonrepresentable MOS CJ density");
            return Ok(density);
        }
        match default {
            BottomCapacitanceDefault::Fixed(value) => Ok(value),
            BottomCapacitanceDefault::DopingOrAspec {
                substrate_doping_cm3,
            } => {
                // Chapter 2 table 8 defines the generic area-density formula.
                // ACM1 is a different dimensional law (F/m); the area
                // default cannot be converted without a source-defined depth.
                ensure!(
                    mode != MosLinearReverseGeometry::WidthNormalized,
                    "unqualified omitted width-normalized MOS CJ default; supply a resolved F/m density"
                );
                if aspec {
                    // The non-derived area default in table 8, already in SI.
                    Ok(579.11e-6)
                } else {
                    const SILICON_PERMITTIVITY: f64 = 1.035_94e-10;
                    let nominal_doping = self.real(&["NSUB", "DNB", "NB"], substrate_doping_cm3)?;
                    Ok(mos_abrupt_junction_area_capacitance(
                        SILICON_PERMITTIVITY,
                        nominal_doping * 1e6,
                        potential,
                    )?)
                }
            }
        }
    }

    pub(super) fn linear_reverse_model(
        &mut self,
        options: HspiceJunctionSourceOptions,
        scale: f64,
        mode: MosLinearReverseGeometry,
        defaults: LinearReverseDefaults,
    ) -> Result<MosLinearReverseModel> {
        let width_normalized = mode == MosLinearReverseGeometry::WidthNormalized;
        let bottom_scale = if width_normalized {
            scale
        } else {
            scale * scale
        };
        ensure!(
            bottom_scale.is_finite() && bottom_scale > 0.,
            "unrepresentable MOS bottom density scale"
        );
        let density_units = |value| {
            if width_normalized {
                MosBottomDensity::PerMetre(value)
            } else {
                MosBottomDensity::PerSquareMetre(value)
            }
        };
        let nominal_temperature_k = self.nominal_temperature(options.nominal_temperature_k)?;
        let sidewall = self.density(&["CJSW", "CJP"], 0., scale)?;
        let bottom_potential = self.real(
            &["PB", "PHIB", "PHA", "PHS", "PHD"],
            defaults.bottom_potential,
        )?;
        let sidewall_shape = MosDepletionShape {
            potential_v: self.real(
                &["PHP"],
                defaults.sidewall_potential.unwrap_or(bottom_potential),
            )?,
            grading: self.real(&["MJSW", "EXP"], 0.33)?,
        };
        let direct_saturation = self.real(&["IS"], if options.aspec { 0. } else { 1e-14 })?;
        let bottom_capacitance = self.resolve_bottom_capacitance(
            defaults.bottom_capacitance,
            mode,
            options.aspec,
            bottom_scale,
            bottom_potential,
        )?;
        Ok(MosLinearReverseModel {
            saturation: MosJunctionSaturation {
                bottom: density_units(self.density(&["JS"], 0., bottom_scale)?),
                sidewall_a_per_m: self.density(&["JSW"], 0., scale)?,
                fallback: MosSaturationFallback::ZeroCurrent(direct_saturation),
            },
            depletion: MosJunctionDepletion {
                bottom: density_units(bottom_capacitance),
                bottom_shape: MosDepletionShape {
                    potential_v: bottom_potential,
                    grading: self.real(&["MJ", "EXA", "EXJ", "EXS", "EXD"], 0.5)?,
                },
                sidewall_f_per_m: sidewall,
                sidewall_shape,
                gate_edge_f_per_m: self.density(&["CJGATE"], sidewall, scale)?,
                gate_edge_shape: sidewall_shape,
                fallback_f: 0.,
            },
            depletion_temperature: self.depletion_laws(options.aspec)?,
            nominal_temperature_k,
            emission_coefficient: self.real(&["N"], 1.)?,
            saturation_temperature_exponent: self.real(&["XTI"], 3.)?,
            bandgap: self.bandgap(options.aspec)?,
            reverse_transition_v: self.real(&["VNDS"], -1.)?,
            reverse_slope_divisor: self.real(&["NDS"], 1.)?,
            transit_time_s: self.real(&["TT"], 0.)?,
        })
    }
}
