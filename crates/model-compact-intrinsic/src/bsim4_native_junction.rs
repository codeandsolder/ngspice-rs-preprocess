//! Native BSIM4 junction source binding and effective diffusion geometry.
//! The existing physical junction and layout kernels own all equations.

use crate::{
    Bsim4DiodeLaw, Bsim4InstanceDefaults, Bsim4JunctionComponent, Bsim4JunctionModel,
    Bsim4ModelDefaults, Bsim4NativeDiffusion, Bsim4NativeLayout, Bsim4PerimeterMode, Bsim4Revision,
    Bsim4Tunneling, ModelError, MosDepletionShape, MosDepletionTemperatureCoefficients,
    MosJunctionBandgap, PreparedBsim4Junction,
};

type Result<T> = std::result::Result<T, ModelError>;

/// Drain/source diffusion measures and prepared native diode/storage laws.
/// All quantities precede parallel instance multiplicity.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PreparedBsim4NativeJunctions {
    pub diffusion: Bsim4NativeDiffusion,
    pub junctions: [PreparedBsim4Junction; 2],
}

struct ComponentNames {
    // J, C, potential, grading, TAT density, exponent and threshold.
    drain: [&'static str; 7],
    source: [&'static str; 7],
    emission: [&'static str; 2],
    emission_tc: [&'static str; 2],
    temperature: [&'static str; 2],
}

const COMPONENTS: [ComponentNames; 3] = [
    ComponentNames {
        drain: ["jsd", "cjd", "pbd", "mjd", "jtsd", "xtsd", "vtsd"],
        source: ["jss", "cjs", "pbs", "mjs", "jtss", "xtss", "vtss"],
        emission: ["njtsd", "njts"],
        emission_tc: ["tnjtsd", "tnjts"],
        temperature: ["tcj", "tpb"],
    },
    ComponentNames {
        drain: [
            "jswd", "cjswd", "pbswd", "mjswd", "jtsswd", "xtsswd", "vtsswd",
        ],
        source: [
            "jsws", "cjsws", "pbsws", "mjsws", "jtssws", "xtssws", "vtssws",
        ],
        emission: ["njtsswd", "njtssw"],
        emission_tc: ["tnjtsswd", "tnjtssw"],
        temperature: ["tcjsw", "tpbsw"],
    },
    ComponentNames {
        drain: [
            "jswgd", "cjswgd", "pbswgd", "mjswgd", "jtsswgd", "xtsswgd", "vtsswgd",
        ],
        source: [
            "jswgs", "cjswgs", "pbswgs", "mjswgs", "jtsswgs", "xtsswgs", "vtsswgs",
        ],
        emission: ["njtsswgd", "njtsswg"],
        emission_tc: ["tnjtsswgd", "tnjtsswg"],
        temperature: ["tcjswg", "tpbswg"],
    },
];

impl ComponentNames {
    fn bind(&self, model: &Bsim4ModelDefaults, drain: bool) -> Result<Bsim4JunctionComponent> {
        let get = |name| model.source_value(name);
        let [j, c, pb, mj, jts, xts, vts] = if drain { self.drain } else { self.source };
        let emission_index = usize::from(!drain || model.revision() == Bsim4Revision::V450);
        Ok(Bsim4JunctionComponent {
            saturation_density: get(j)?,
            capacitance_density: get(c)?,
            depletion_shape: MosDepletionShape {
                potential_v: get(pb)?,
                grading: get(mj)?,
            },
            depletion_temperature: MosDepletionTemperatureCoefficients {
                capacitance_per_k: get(self.temperature[0])?,
                potential_v_per_k: get(self.temperature[1])?,
            },
            tunneling: Bsim4Tunneling {
                density: get(jts)?,
                emission_coefficient: get(self.emission[emission_index])?,
                emission_temperature_coefficient: get(self.emission_tc[emission_index])?,
                saturation_temperature_exponent: get(xts)?,
                threshold_v: get(vts)?,
            },
        })
    }
}

fn diode_law(model: &Bsim4ModelDefaults, drain: bool) -> Result<Bsim4DiodeLaw> {
    let get = |name| model.source_value(name);
    let [bv, xjbv, forward, reverse] = if drain {
        ["bvd", "xjbvd", "ijthdfwd", "ijthdrev"]
    } else {
        ["bvs", "xjbvs", "ijthsfwd", "ijthsrev"]
    };
    let legacy = model.revision() == Bsim4Revision::V450;
    // The native temperature stage resets nonpositive limits to 0.1 A in
    // v4.5, but to zero in the two later releases.
    let reset = |value: f64, old: f64| {
        if value > 0. {
            value
        } else if legacy {
            old
        } else {
            0.
        }
    };
    let mode = get("diomod")?;
    let forward_limit_a = reset(get(forward)?, 0.1);
    if matches!(mode, 1.) {
        return Ok(Bsim4DiodeLaw::ForwardLimited { forward_limit_a });
    }
    let breakdown_voltage_v = reset(get(bv)?, 10.);
    let coefficient = get(xjbv)?;
    let breakdown_coefficient = if coefficient < 0. || (matches!(mode, 2.) && coefficient == 0.) {
        if legacy { 1. } else { 0. }
    } else {
        coefficient
    };
    match mode {
        0. => Ok(Bsim4DiodeLaw::ExponentialBreakdown {
            breakdown_voltage_v,
            breakdown_coefficient,
        }),
        2. => Ok(Bsim4DiodeLaw::BidirectionalLimited {
            breakdown_voltage_v,
            breakdown_coefficient,
            forward_limit_a,
            reverse_limit_a: reset(get(reverse)?, 0.1),
        }),
        _ => Err(ModelError::InvalidPhysicalParameter("DIOMOD")),
    }
}

impl Bsim4ModelDefaults {
    /// Resolve native asymmetric junction coefficients from the exact
    /// model setup. Source aliases and omitted values are already resolved.
    ///
    /// # Errors
    /// Invalid or unsupported model selector or physical coefficient.
    pub fn native_junction_models(&self) -> Result<[Bsim4JunctionModel; 2]> {
        let get = |name| self.source_value(name);
        let legacy = self.revision() == Bsim4Revision::V450;
        let bandgap = if legacy || get("mtrlmod")? == 0. {
            MosJunctionBandgap::SILICON
        } else {
            MosJunctionBandgap {
                zero_temperature_ev: get("bg0sub")?,
                alpha_ev_per_k: get("tbgasub")?,
                beta_k: get("tbgbsub")?,
            }
        };
        let width = if legacy { 0. } else { get("jtweff")? };
        let terminal = |drain| -> Result<_> {
            let [emission, exponent] = if drain {
                ["njd", "xtid"]
            } else {
                ["njs", "xtis"]
            };
            let [bottom, sidewall, gate] = &COMPONENTS;
            Ok(Bsim4JunctionModel {
                revision: self.revision(),
                law: diode_law(self, drain)?,
                nominal_temperature_k: get("tnom")?,
                bandgap,
                emission_coefficient: get(emission)?,
                saturation_temperature_exponent: get(exponent)?,
                components: [
                    bottom.bind(self, drain)?,
                    sidewall.bind(self, drain)?,
                    gate.bind(self, drain)?,
                ],
                tunneling_width_m: width,
            })
        };
        Ok([terminal(true)?, terminal(false)?])
    }
}

impl Bsim4InstanceDefaults<'_> {
    /// Bind native diffusion measures and sheet resistance to the same
    /// effective junction width used by channel preparation.
    ///
    /// # Errors
    /// Invalid effective dimensions, unsupported selector or junction law.
    pub fn prepare_native_junctions(
        &self,
        temperature_k: f64,
    ) -> Result<PreparedBsim4NativeJunctions> {
        let size = self.bin()?.size;
        self.prepare_native_junctions_at_width(size.junction_width_per_finger_m, temperature_k)
    }

    pub(crate) fn native_layout(&self, width: f64, fingers: f64) -> Result<Bsim4NativeLayout> {
        let model = self.model();
        let geometry_mode = match self.required("geomod")? {
            v @ (0. | 1. | 2. | 3. | 4. | 5. | 6. | 7. | 8. | 9. | 10.) => {
                // All values above are exact integers in the u8 range.
                #[expect(
                    clippy::cast_possible_truncation,
                    clippy::cast_sign_loss,
                    reason = "the selector is matched against the complete nonnegative integer domain"
                )]
                {
                    v as u8
                }
            }
            _ => return Err(ModelError::InvalidPhysicalParameter("GEOMOD")),
        };
        let perimeter_mode = match model.required("permod")? {
            0. => Bsim4PerimeterMode::SidewallOnly,
            1. => Bsim4PerimeterMode::IncludesGateEdge,
            _ => return Err(ModelError::InvalidPhysicalParameter("PERMOD")),
        };
        Ok(Bsim4NativeLayout {
            revision: model.revision(),
            junction_width_per_finger_m: width,
            fingers,
            geometry_mode,
            minimize_source: matches!(self.required("min")?, 1.),
            perimeter_mode,
            automatic_resistance: self.required("rgeomod")? != 0.,
            contact_gate_spacing_m: model.required("dmcg")?,
            contact_isolation_spacing_m: model.required("dmci")?,
            merged_gate_spacing_m: model.required("dmdg")?,
            test_spacing_correction_m: model.required("dmcgt")?,
            sheet_resistance_ohm: model.required("sheetresistance")?,
        })
    }

    pub(crate) fn prepare_native_junctions_at_width(
        &self,
        width: f64,
        temperature_k: f64,
    ) -> Result<PreparedBsim4NativeJunctions> {
        let layout = self.native_layout(width, self.required("nf")?)?;
        let diffusion = layout.prepare(self.diffusion_overrides())?;
        let [drain, source] = self.model().native_junction_models()?;
        let junctions = [
            drain.prepare(diffusion.junctions[0], temperature_k)?,
            source.prepare(diffusion.junctions[1], temperature_k)?,
        ];
        Ok(PreparedBsim4NativeJunctions {
            diffusion,
            junctions,
        })
    }
}
