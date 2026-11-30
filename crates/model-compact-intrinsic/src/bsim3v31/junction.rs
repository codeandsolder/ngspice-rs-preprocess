//! Native fixed-voltage Berkeley junction law for BSIM3 v3.1.
//! Common current continuation, physical depletion and geometry primitives
//! remain in the shared MOS junction module.

use super::{ModelDefaults, Result, TemperatureModel};
use crate::{
    Bsim3BerkeleyJunction, ModelError, MosBottomDensity, MosBottomMeasure, MosDepletionShape,
    MosDiffusionGeometry, MosJunctionDepletion, MosJunctionSaturation, MosSaturationFallback,
    MosSidewallRule, PreparedBsim3Junction,
};

#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct JunctionModel {
    saturation: MosJunctionSaturation,
    depletion: MosJunctionDepletion,
    thermal: f64,
}

impl JunctionModel {
    pub(super) fn new(model: &ModelDefaults, temperature: &TemperatureModel) -> Result<Self> {
        let value = |name| model.values.get(name).ok_or(ModelError::WrongModelScope);
        let thermal_value = |name| temperature.get(name).ok_or(ModelError::WrongModelScope);
        let shape = |potential, grading| -> Result<MosDepletionShape> {
            Ok(MosDepletionShape {
                potential_v: thermal_value(potential)?,
                grading: value(grading)?,
            })
        };
        let thermal = thermal_value("vtm")? * value("nj")?;
        if !thermal.is_finite() || thermal <= 0. {
            return Err(ModelError::InvalidPhysicalParameter(
                "BSIM3 v3.1 emission thermal voltage",
            )
            .into());
        }
        let saturation = MosJunctionSaturation {
            bottom: MosBottomDensity::PerSquareMetre(thermal_value("jct_temp_sat_cur_density")?),
            sidewall_a_per_m: thermal_value("jct_sidewall_temp_sat_cur_density")?,
            fallback: MosSaturationFallback::ZeroGeometry(1e-14),
        };
        let depletion = MosJunctionDepletion {
            bottom: MosBottomDensity::PerSquareMetre(thermal_value("unit_area_temp_jct_cap")?),
            bottom_shape: shape("pb", "mj")?,
            sidewall_f_per_m: thermal_value("unit_length_sidewall_temp_jct_cap")?,
            sidewall_shape: shape("pbsw", "mjsw")?,
            gate_edge_f_per_m: thermal_value("unit_length_gate_sidewall_temp_jct_cap")?,
            gate_edge_shape: shape("pbswg", "mjswg")?,
            fallback_f: 0.,
        };
        Ok(Self {
            saturation,
            depletion,
            thermal,
        })
    }

    pub(super) fn prepare(
        self,
        area: f64,
        perimeter: f64,
        effective_width: f64,
        resistance: f64,
    ) -> Result<PreparedBsim3Junction> {
        let geometry = MosDiffusionGeometry {
            bottom: MosBottomMeasure::AreaM2(area),
            perimeter_m: perimeter,
        };
        let saturation = self.saturation.prepare(geometry)?;
        let conduction = Bsim3BerkeleyJunction::with_voltage_knee(saturation, self.thermal, 0.5)?;
        let depletion =
            self.depletion
                .prepare(geometry, MosSidewallRule::SplitPerimeter, effective_width)?;
        Ok(PreparedBsim3Junction::from_coefficients(
            conduction, depletion, resistance,
        )?)
    }
}
