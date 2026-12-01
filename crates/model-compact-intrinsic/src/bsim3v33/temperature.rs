// BSIM3v3.3.0 numerical extraction from codeandsolder/ngspice-rs-fast
// revision 439ea0903380e7f5e2a651653f595150bad61e9e. See package LICENSE.
//! Model-level temperature processing from `b3temp.c::BSIM3temp`.
//!
//! Before per-instance effective geometry, junction-capacitance clamping,
//! saturation currents and potentials follow C order and C constants. No load
//! equations are evaluated here.
#![expect(
    clippy::float_cmp,
    reason = "C device branches compare floating-point values exactly, including nonfinite cases"
)]
#![expect(
    clippy::too_many_lines,
    reason = "a complete translated C numerical routine remains contiguous for equation parity review"
)]

use super::Diagnostic;
use super::defaults::{ModelDefaults, ModelValues};
use super::setup::SizeRevision;
use super::{Error, Result};

// `b3temp.c` local constants, deliberately not the NIST values of `const.h`.
const KB_OVER_Q: f64 = 8.617_087e-5;
const EPS_SI: f64 = 1.035_94e-10;
const EPS_OX: f64 = 3.453_133e-11;
// `main.c`: CONSTvt0 = CONSTboltz * REFTEMP / CHARGE (300.15 K).
const CONST_BOLTZ: f64 = 1.380_648_52e-23;
const CONST_CHARGE: f64 = 1.602_176_620_8e-19;
const REF_TEMP: f64 = 27.0 + 273.15;
const CONST_VT0: f64 = CONST_BOLTZ * REF_TEMP / CONST_CHARGE;
// `const.h` spells this just below binary64 SQRT_2; do not change the bit pattern.
const CONST_ROOT2: f64 = f64::from_bits(0x3ff6_a09e_667f_3bcc);
/// `b3temp.c`'s `Meter2Micron` equivalent used by the size-dependent setup.
pub(super) const METER2MICRON: f64 = 1.0e6;

/// Model fields after `b3temp.c`'s temperature pass, plus the internal
/// constants the size-dependent setup needs.
#[derive(Debug, Clone, PartialEq)]
pub struct TemperatureModel {
    pub(super) pb: f64,
    pub(super) pbsw: f64,
    pub(super) pbswg: f64,
    pub(super) jct_temp_sat_cur_density: f64,
    pub(super) jct_sidewall_temp_sat_cur_density: f64,
    pub(super) unit_area_temp_jct_cap: f64,
    pub(super) unit_length_sidewall_temp_jct_cap: f64,
    pub(super) unit_length_gate_sidewall_temp_jct_cap: f64,
    pub(super) vcrit: f64,
    pub(super) factor1: f64,
    pub(super) vtm: f64,
    pub(super) vtm0: f64,
    pub(super) ni: f64,
    pub(super) eg0: f64,
    pub(super) eg: f64,
    pub(super) phi_b: f64,
    pub(super) phi_bsw: f64,
    pub(super) phi_bswg: f64,
    pub(super) temp: f64,
    pub(super) tnom: f64,
    /// Nonfatal `b3temp.c` messages in C order.
    pub warnings: Vec<Diagnostic>,
}

impl TemperatureModel {
    /// Native critical junction voltage.
    #[must_use = "the critical voltage defines junction limiting"]
    pub const fn critical_voltage(&self) -> f64 {
        self.vcrit
    }

    /// Apply C's model-level temperature pass. `temperature` is the circuit
    /// temperature in absolute Kelvin (`CKTtemp` in C).
    ///
    /// # Errors
    /// Nonfinite or nonphysical temperature, or nonfinite derived quantities.
    pub fn new(defaults: &ModelDefaults, temp: f64) -> Result<Self> {
        Self::from_values(&defaults.values, temp, SizeRevision::V33)
    }

    pub(crate) fn from_values(
        values: &ModelValues,
        temp: f64,
        revision: SizeRevision,
    ) -> Result<Self> {
        let tnom = values.tnom.value;
        if tnom <= 0. || !temp.is_finite() || temp <= 0. {
            return Err(Error::Domain(
                "BSIM3 temperature processing needs positive temperatures".into(),
            ));
        }
        let mut warnings = Vec::new();
        let early = revision == SizeRevision::V31;

        // Junction potentials are clamped before anything uses them.
        let mut clamp_potential = |given: f64, message: &'static str| {
            if given < 0.1 {
                if !early {
                    warnings.push(Diagnostic::warning(
                        message,
                        "src/spicelib/devices/bsim3/b3temp.c",
                    ));
                }
                0.1
            } else {
                given
            }
        };
        let pb = clamp_potential(
            values.pb.value,
            "Given pb is less than 0.1. Pb is set to 0.1.",
        );
        let pbsw = clamp_potential(
            values.pbsw.value,
            "Given pbsw is less than 0.1. Pbsw is set to 0.1.",
        );
        let pbswg = clamp_potential(
            values.pbswg.value,
            "Given pbswg is less than 0.1. Pbswg is set to 0.1.",
        );

        let vcrit = CONST_VT0 * (CONST_VT0 / (CONST_ROOT2 * 1.0e-14)).ln();
        let factor1 = (EPS_SI / EPS_OX * values.tox.value).sqrt();

        let vtm0 = KB_OVER_Q * tnom;
        let eg0 = 1.16 - 7.02e-4 * tnom * tnom / (tnom + 1108.0);
        let ni = 1.45e10
            * (tnom / 300.15)
            * (tnom / 300.15).sqrt()
            * (21.556_598_1 - eg0 / (2.0 * vtm0)).exp();
        let vtm = KB_OVER_Q * temp;
        let eg = 1.16 - 7.02e-4 * temp * temp / (temp + 1108.0);

        let (jct_temp_sat_cur, jct_sidewall_temp_sat_cur) = if temp == tnom {
            (values.js.value, values.jsw.value)
        } else {
            let exponent = values
                .xti
                .value
                .mul_add((temp / tnom).ln(), eg0 / vtm0 - eg / vtm);
            let scale = (exponent / values.nj.value).exp();
            (values.js.value * scale, values.jsw.value * scale)
        };
        if early && (!jct_temp_sat_cur.is_finite() || !jct_sidewall_temp_sat_cur.is_finite()) {
            return Err(Error::Domain(
                "nonfinite BSIM3 v3.1 junction saturation density".into(),
            ));
        }
        let jct_temp_sat_cur_density = jct_temp_sat_cur.max(0.);
        let jct_sidewall_temp_sat_cur_density = jct_sidewall_temp_sat_cur.max(0.);

        let delta_temp = if early { 0. } else { temp - tnom };
        let mut scale_capacitance = |cap: f64, coefficient: f64, message: &'static str| {
            let scaled = coefficient * delta_temp;
            if scaled >= -1.0 {
                cap * (1.0 + scaled)
            } else {
                // C only overwrites the field when the base cap is positive;
                // otherwise a zero-initialized model field is left behind.
                if cap > 0.0 {
                    warnings.push(Diagnostic::warning(
                        message,
                        "src/spicelib/devices/bsim3/b3temp.c",
                    ));
                }
                0.0
            }
        };
        let unit_area_temp_jct_cap = scale_capacitance(
            values.cj.value,
            values.tcj.value,
            "Temperature effect has caused cj to be negative. Cj is clamped to zero.",
        );
        let unit_length_sidewall_temp_jct_cap = scale_capacitance(
            values.cjsw.value,
            values.tcjsw.value,
            "Temperature effect has caused cjsw to be negative. Cjsw is clamped to zero.",
        );
        let unit_length_gate_sidewall_temp_jct_cap = scale_capacitance(
            values.cjswg.value,
            values.tcjswg.value,
            "Temperature effect has caused cjswg to be negative. Cjswg is clamped to zero.",
        );

        let raw_pb = values.tpb.value.mul_add(-delta_temp, pb);
        let raw_pbsw = values.tpbsw.value.mul_add(-delta_temp, pbsw);
        let raw_pbswg = values.tpbswg.value.mul_add(-delta_temp, pbswg);
        let phi_b = raw_pb.max(0.01);
        let phi_bsw = raw_pbsw.max(0.01);
        let phi_bswg = raw_pbswg.max(0.01);
        if raw_pb < 0.01 {
            warnings.push(Diagnostic::warning(
                "Temperature effect has caused pb to be less than 0.01. Pb is clamped to 0.01.",
                "src/spicelib/devices/bsim3/b3temp.c",
            ));
        }
        if raw_pbsw <= 0.01 {
            warnings.push(Diagnostic::warning(
                "Temperature effect has caused pbsw to be less than 0.01. Pbsw is clamped to 0.01.",
                "src/spicelib/devices/bsim3/b3temp.c",
            ));
        }
        if raw_pbswg <= 0.01 {
            warnings.push(Diagnostic::warning(
                "Temperature effect has caused pbswg to be less than 0.01. Pbswg is clamped to 0.01.",
                "src/spicelib/devices/bsim3/b3temp.c",
            ));
        }

        for (name, value) in [
            ("vcrit", vcrit),
            ("factor1", factor1),
            ("vtm", vtm),
            ("vtm0", vtm0),
            ("ni", ni),
            ("eg0", eg0),
            ("eg", eg),
            ("phi_b", phi_b),
            ("phi_bsw", phi_bsw),
            ("phi_bswg", phi_bswg),
            ("temp", temp),
            ("tnom", tnom),
        ] {
            if !value.is_finite() {
                return Err(Error::Domain(format!(
                    "BSIM3 temperature processing produced nonfinite {name}"
                )));
            }
        }
        Ok(Self {
            pb,
            pbsw,
            pbswg,
            jct_temp_sat_cur_density,
            jct_sidewall_temp_sat_cur_density,
            unit_area_temp_jct_cap,
            unit_length_sidewall_temp_jct_cap,
            unit_length_gate_sidewall_temp_jct_cap,
            vcrit,
            factor1,
            vtm,
            vtm0,
            ni,
            eg0,
            eg,
            phi_b,
            phi_bsw,
            phi_bswg,
            temp,
            tnom,
            warnings,
        })
    }

    pub(super) fn set_v32_depletion(
        &mut self,
        depletion: crate::MosJunctionDepletion,
    ) -> Result<()> {
        let crate::MosBottomDensity::PerSquareMetre(bottom) = depletion.bottom else {
            return Err(Error::Domain(
                "invalid BSIM3 v3.2 junction density units".into(),
            ));
        };
        self.unit_area_temp_jct_cap = bottom;
        self.unit_length_sidewall_temp_jct_cap = depletion.sidewall_f_per_m;
        self.unit_length_gate_sidewall_temp_jct_cap = depletion.gate_edge_f_per_m;
        self.phi_b = depletion.bottom_shape.potential_v;
        self.phi_bsw = depletion.sidewall_shape.potential_v;
        self.phi_bswg = depletion.gate_edge_shape.potential_v;
        Ok(())
    }

    /// A processed value by its stable name (a model keyword or an internal
    /// name such as `vcrit`, `phi_b`).
    #[must_use = "the returned option distinguishes a processed temperature-dependent quantity from an unknown name"]
    pub fn get(&self, name: &str) -> Option<f64> {
        match name {
            "pb" => Some(self.pb),
            "pbsw" => Some(self.pbsw),
            "pbswg" => Some(self.pbswg),
            "jct_temp_sat_cur_density" => Some(self.jct_temp_sat_cur_density),
            "jct_sidewall_temp_sat_cur_density" => Some(self.jct_sidewall_temp_sat_cur_density),
            "unit_area_temp_jct_cap" => Some(self.unit_area_temp_jct_cap),
            "unit_length_sidewall_temp_jct_cap" => Some(self.unit_length_sidewall_temp_jct_cap),
            "unit_length_gate_sidewall_temp_jct_cap" => {
                Some(self.unit_length_gate_sidewall_temp_jct_cap)
            }
            "vcrit" => Some(self.vcrit),
            "factor1" => Some(self.factor1),
            "vtm" => Some(self.vtm),
            "vtm0" => Some(self.vtm0),
            "ni" => Some(self.ni),
            "eg0" => Some(self.eg0),
            "eg" => Some(self.eg),
            "phi_b" => Some(self.phi_b),
            "phi_bsw" => Some(self.phi_bsw),
            "phi_bswg" => Some(self.phi_bswg),
            "temp" => Some(self.temp),
            "tnom" => Some(self.tnom),
            _ => None,
        }
    }
}
