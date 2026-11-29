//! Source binding of the asymmetric Berkeley BSIM4 junction parameters.
//!
//! The physical release determines the junction equations. HSPICE table 124
//! and 125 supply the source defaults, including RGEOMOD=1 from table 113.
//! The later TAT and material parameters follow the exact Berkeley release
//! catalog. Vendor-specific extensions are not implicitly interpreted.

use super::{Bsim4SeriesInput, DiffusionResistance, HspiceBsim4Occurrence};
use crate::source_dialect::model_mapping::{
    HspiceJunctionSourceOptions, HspiceMosJunctionMode, ModelSelection,
    bsim3_junction::{Coefficients, JunctionGeometry},
    finite_coefficient,
    mos_linear_reverse::LinearReverseDefaults,
};
use anyhow::{Context, Result, bail, ensure};
use model_compact_intrinsic::{
    Bsim4DiffusionOverrides, Bsim4DiodeLaw, Bsim4JunctionComponent, Bsim4JunctionGeometry,
    Bsim4JunctionModel, Bsim4JunctionPerimeter, Bsim4JunctionRevision, Bsim4ModifiedChannel,
    Bsim4ModifiedSeries, Bsim4NativeDiffusion, Bsim4NativeLayout, Bsim4PerimeterMode,
    Bsim4PrimaryCoefficients, Bsim4Tunneling, MosDepletionShape,
    MosDepletionTemperatureCoefficients, MosDiffusionGeometry, MosDiffusionTerminal,
    MosJunctionBandgap, MosLinearReverseGeometry, MosLinearReverseModel,
    PreparedBsim4PhysicalJunction,
};
use model_normalize_ngspice::model_card::ModelParameter;

#[derive(Clone, Copy)]
struct Names {
    saturation: [&'static str; 2],
    capacitance: [&'static str; 2],
    potential: [&'static str; 2],
    grading: [&'static str; 2],
    tunneling: [&'static str; 2],
    trap_emission: [&'static str; 2],
    trap_emission_tc: [&'static str; 2],
    trap_exponent: [&'static str; 2],
    trap_threshold: [&'static str; 2],
    tc: &'static str,
    tp: &'static str,
}

const COMPONENT_NAMES: [Names; 3] = [
    Names {
        saturation: ["JSD", "JSS"],
        capacitance: ["CJD", "CJS"],
        potential: ["PBD", "PBS"],
        grading: ["MJD", "MJS"],
        tunneling: ["JTSD", "JTSS"],
        trap_emission: ["NJTSD", "NJTS"],
        trap_emission_tc: ["TNJTSD", "TNJTS"],
        trap_exponent: ["XTSD", "XTSS"],
        trap_threshold: ["VTSD", "VTSS"],
        tc: "TCJ",
        tp: "TPB",
    },
    Names {
        saturation: ["JSWD", "JSWS"],
        capacitance: ["CJSWD", "CJSWS"],
        potential: ["PBSWD", "PBSWS"],
        grading: ["MJSWD", "MJSWS"],
        tunneling: ["JTSSWD", "JTSSWS"],
        trap_emission: ["NJTSSWD", "NJTSSW"],
        trap_emission_tc: ["TNJTSSWD", "TNJTSSW"],
        trap_exponent: ["XTSSWD", "XTSSWS"],
        trap_threshold: ["VTSSWD", "VTSSWS"],
        tc: "TCJSW",
        tp: "TPBSW",
    },
    Names {
        saturation: ["JSWGD", "JSWGS"],
        capacitance: ["CJSWGD", "CJSWGS"],
        potential: ["PBSWGD", "PBSWGS"],
        grading: ["MJSWGD", "MJSWGS"],
        tunneling: ["JTSSWGD", "JTSSWGS"],
        trap_emission: ["NJTSSWGD", "NJTSSWG"],
        trap_emission_tc: ["TNJTSSWGD", "TNJTSSWG"],
        trap_exponent: ["XTSSWGD", "XTSSWGS"],
        trap_threshold: ["VTSSWGD", "VTSSWGS"],
        tc: "TCJSWG",
        tp: "TPBSWG",
    },
];

#[derive(Clone, Copy, Debug, PartialEq)]
struct NativeLayoutSettings {
    revision: Bsim4JunctionRevision,
    geometry_mode: u8,
    minimize_source: bool,
    perimeter_mode: Bsim4PerimeterMode,
    automatic_resistance: bool,
    contact_gate_spacing_m: f64,
    contact_isolation_spacing_m: f64,
    merged_gate_spacing_m: f64,
    test_spacing_correction_m: f64,
    sheet_resistance_ohm: f64,
}

impl NativeLayoutSettings {
    const fn resolve(self, width: f64, fingers: f64) -> Bsim4NativeLayout {
        Bsim4NativeLayout {
            revision: self.revision,
            junction_width_per_finger_m: width,
            fingers,
            geometry_mode: self.geometry_mode,
            minimize_source: self.minimize_source,
            perimeter_mode: self.perimeter_mode,
            automatic_resistance: self.automatic_resistance,
            contact_gate_spacing_m: self.contact_gate_spacing_m,
            contact_isolation_spacing_m: self.contact_isolation_spacing_m,
            merged_gate_spacing_m: self.merged_gate_spacing_m,
            test_spacing_correction_m: self.test_spacing_correction_m,
            sheet_resistance_ohm: self.sheet_resistance_ohm,
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
struct BerkeleyJunctionPolicy {
    models: [Bsim4JunctionModel; 2],
    geometry: BerkeleyGeometry,
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum BerkeleyGeometry {
    Native(NativeLayoutSettings),
    Explicit,
}

#[derive(Clone, Debug, PartialEq)]
struct LinearReversePolicy {
    model: MosLinearReverseModel,
    geometry: JunctionGeometry,
    mode: MosLinearReverseGeometry,
    direct_capacitance_f: [f64; 2],
}

#[derive(Clone, Debug, PartialEq)]
enum JunctionPolicy {
    Berkeley(Box<BerkeleyJunctionPolicy>),
    LinearReverse(Box<LinearReversePolicy>),
}

/// Source-selected physical junction, geometry, and extrinsic modifier policy.
#[derive(Clone, Debug, PartialEq)]
pub struct HspiceBsim4PhysicalPolicy {
    law: JunctionPolicy,
    occurrence: HspiceBsim4Occurrence,
}

/// Inputs from the selected, physically binned channel and occurrence.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bsim4PhysicalOccurrenceInput {
    pub drawn_width_m: f64,
    pub junction_width_per_finger_m: f64,
    /// Total electrical gate width for the legacy Berkeley perimeter split.
    pub electrical_gate_width_m: f64,
    pub fingers: f64,
    /// Drain/source order, preserving omitted dimensions and squares.
    pub diffusion: [Bsim4DiffusionOverrides; 2],
    /// Explicit shared contacts for chapter-2 ACM3.
    pub shared_diffusion: [bool; 2],
    pub default_squares: [f64; 2],
    pub operating_temperature_k: [f64; 2],
    pub channel: Bsim4PrimaryCoefficients,
}

/// Resolved measures depend on the selected source geometry law.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Bsim4PreparedGeometry {
    Native(Bsim4NativeDiffusion),
    LegacyBerkeley([Bsim4JunctionGeometry; 2]),
    LinearReverse([MosDiffusionGeometry; 2]),
}

/// Prepared physical junctions, extrinsic series resistance and channel shifts.
///
/// The consumer prepares dependent channel coefficients and electrical topology.
#[derive(Clone, Debug, PartialEq)]
pub struct PreparedBsim4PhysicalOccurrence {
    pub channel: Bsim4ModifiedChannel,
    pub geometry: Bsim4PreparedGeometry,
    pub series: Bsim4ModifiedSeries,
    pub junctions: [PreparedBsim4PhysicalJunction; 2],
}

impl BerkeleyJunctionPolicy {
    fn prepare(
        &self,
        input: &Bsim4PhysicalOccurrenceInput,
    ) -> Result<(Bsim4PreparedGeometry, [PreparedBsim4PhysicalJunction; 2])> {
        let (geometry, junctions) = match self.geometry {
            BerkeleyGeometry::Native(settings) => {
                let diffusion = settings
                    .resolve(input.junction_width_per_finger_m, input.fingers)
                    .prepare(input.diffusion)?;
                (
                    Bsim4PreparedGeometry::Native(diffusion),
                    diffusion.junctions,
                )
            }
            BerkeleyGeometry::Explicit => {
                // CALCACM only applies to ACM12. For ACM10/11/13 the
                // source area/perimeter are explicit physical SI values;
                // do not apply the chapter-2 geometry rules or WMLT.
                let junctions = input.diffusion.map(|fields| Bsim4JunctionGeometry {
                    area_m2: fields.area_m2.unwrap_or_default(),
                    perimeter: Bsim4JunctionPerimeter::LegacyTotal {
                        length_m: fields.perimeter_m.unwrap_or_default(),
                        effective_gate_width_m: input.electrical_gate_width_m,
                    },
                    junction_width_per_finger_m: input.junction_width_per_finger_m,
                    fingers: input.fingers,
                });
                (Bsim4PreparedGeometry::LegacyBerkeley(junctions), junctions)
            }
        };
        let prepare = |i: usize| {
            self.models[i]
                .prepare(junctions[i], input.operating_temperature_k[i])
                .map(PreparedBsim4PhysicalJunction::Berkeley)
        };
        Ok((geometry, [prepare(0)?, prepare(1)?]))
    }
}

impl LinearReversePolicy {
    fn prepare(
        &self,
        input: &Bsim4PhysicalOccurrenceInput,
    ) -> Result<(Bsim4PreparedGeometry, [PreparedBsim4PhysicalJunction; 2])> {
        let dimensions = self.geometry.dimensions(input.drawn_width_m);
        let prepare = |i: usize| {
            let mut model = self.model;
            model.depletion.fallback_f = self.direct_capacitance_f[i];
            model.prepare_law(
                self.mode,
                dimensions,
                MosDiffusionTerminal {
                    area_m2: input.diffusion[i].area_m2,
                    perimeter_m: input.diffusion[i].perimeter_m,
                    shared: input.shared_diffusion[i],
                },
                input.operating_temperature_k[i],
            )
        };
        let (drain_geometry, drain) = prepare(0)?;
        let (source_geometry, source) = prepare(1)?;
        Ok((
            Bsim4PreparedGeometry::LinearReverse([drain_geometry, source_geometry]),
            [drain, source].map(PreparedBsim4PhysicalJunction::LinearReverse),
        ))
    }
}

impl HspiceBsim4PhysicalPolicy {
    /// Compose selected physical geometry, junctions and modifiers.
    ///
    /// # Errors
    /// Invalid binned coefficients, geometry, temperature or physical laws.
    pub fn prepare(
        &self,
        input: Bsim4PhysicalOccurrenceInput,
    ) -> Result<PreparedBsim4PhysicalOccurrence> {
        let (geometry, junctions) = match &self.law {
            JunctionPolicy::Berkeley(policy) => policy.prepare(&input)?,
            JunctionPolicy::LinearReverse(policy) => policy.prepare(&input)?,
        };
        let series = self.occurrence.prepare_series(
            Bsim4SeriesInput {
                drawn_width_m: input.drawn_width_m,
                finger_count: input.fingers,
                squares: input.diffusion.map(|part| part.squares),
                default_squares: input.default_squares,
                operating_temperature_k: input.operating_temperature_k,
            },
            || match geometry {
                Bsim4PreparedGeometry::Native(diffusion) => Ok(diffusion.nominal_resistance_ohm),
                Bsim4PreparedGeometry::LegacyBerkeley(_)
                | Bsim4PreparedGeometry::LinearReverse(_) => {
                    bail!("internal BSIM4 geometry/resistance policy mismatch")
                }
            },
        )?;
        Ok(PreparedBsim4PhysicalOccurrence {
            channel: self.occurrence.channel_modifiers().apply(input.channel)?,
            geometry,
            series,
            junctions,
        })
    }

    /// The resolved asymmetric model coefficients, if selected.
    #[must_use = "inspect the bound asymmetric coefficients"]
    pub fn berkeley_models(&self) -> Option<&[Bsim4JunctionModel; 2]> {
        match &self.law {
            JunctionPolicy::Berkeley(policy) => Some(&policy.models),
            JunctionPolicy::LinearReverse(_) => None,
        }
    }
}

fn revision(selection: &ModelSelection) -> Result<Bsim4JunctionRevision> {
    Ok(match selection.effective_version.as_deref() {
        Some("4.5") => Bsim4JunctionRevision::V450,
        Some("4.64") => Bsim4JunctionRevision::V464,
        Some("4.70") => Bsim4JunctionRevision::V470,
        _ => bail!("unqualified BSIM4 physical junction revision"),
    })
}

#[expect(
    clippy::float_cmp,
    reason = "source structural codes are exact small integers, never tolerance-rounded"
)]
fn selector(value: f64, maximum: u8, name: &str) -> Result<u8> {
    // All supported structural codes are small, exactly represented integers.
    (0..=maximum)
        .find(|candidate| f64::from(*candidate) == value)
        .with_context(|| format!("unsupported BSIM4 {name} selector {value}"))
}

impl<F: FnMut(&str) -> Result<f64>> Coefficients<'_, F> {
    fn terminal_pair(&mut self, names: [&str; 2], default: f64) -> Result<[f64; 2]> {
        let source = self.real(&[names[1]], default)?;
        Ok([self.real(&[names[0]], source)?, source])
    }

    fn density_pair(
        &mut self,
        names: [&str; 2],
        default: [f64; 2],
        scale: f64,
        inherit_source: bool,
    ) -> Result<[f64; 2]> {
        let source = self.density(&[names[1]], default[1], scale)?;
        let drain_default = if inherit_source { source } else { default[0] };
        Ok([self.density(&[names[0]], drain_default, scale)?, source])
    }

    fn shape_pair(
        &mut self,
        names: [&str; 2],
        default: [f64; 2],
        inherit_source: bool,
    ) -> Result<[f64; 2]> {
        let source = self.real(&[names[1]], default[1])?;
        let drain_default = if inherit_source { source } else { default[0] };
        Ok([self.real(&[names[0]], drain_default)?, source])
    }

    fn trap_emissions(
        &mut self,
        names: &Names,
        revision: Bsim4JunctionRevision,
    ) -> Result<([f64; 2], [f64; 2])> {
        if revision == Bsim4JunctionRevision::V450 {
            ensure!(
                self.optional(&[names.trap_emission[0]])?.is_none()
                    && self.optional(&[names.trap_emission_tc[0]])?.is_none(),
                "BSIM4 4.5.0 has shared TAT emission parameters"
            );
            Ok((
                [self.real(&[names.trap_emission[1]], 20.)?; 2],
                [self.real(&[names.trap_emission_tc[1]], 0.)?; 2],
            ))
        } else {
            Ok((
                self.terminal_pair(names.trap_emission, 20.)?,
                self.terminal_pair(names.trap_emission_tc, 0.)?,
            ))
        }
    }

    fn components(
        &mut self,
        index: usize,
        scale: f64,
        revision: Bsim4JunctionRevision,
        sidewall: Option<&[Bsim4JunctionComponent; 2]>,
    ) -> Result<[Bsim4JunctionComponent; 2]> {
        let names = &COMPONENT_NAMES[index];
        let base = index == 0;
        let gate = index == 2;
        let scale = if base { scale * scale } else { scale };
        ensure!(
            scale.is_finite() && scale > 0.,
            "unrepresentable BSIM4 density scale"
        );
        let saturation = self.density_pair(
            names.saturation,
            [if base { 1e-4 } else { 0. }; 2],
            scale,
            true,
        )?;
        let sidewall = sidewall.map(|values| values[1]);
        // Table 124 assigns both omitted gate-edge C/P/M defaults to the
        // source isolation-edge values, not the explicit source gate edge.
        let capacitance = self.density_pair(
            names.capacitance,
            [sidewall.map_or(if base { 5e-4 } else { 5e-10 }, |p| p.capacitance_density); 2],
            scale,
            !gate,
        )?;
        let potential = self.shape_pair(
            names.potential,
            [sidewall.map_or(1., |p| p.depletion_shape.potential_v); 2],
            !gate,
        )?;
        let grading = self.shape_pair(
            names.grading,
            [sidewall.map_or(if base { 0.5 } else { 0.33 }, |p| p.depletion_shape.grading); 2],
            !gate,
        )?;
        let density = self.density_pair(names.tunneling, [0.; 2], scale, true)?;
        let (emission, emission_tc) = self.trap_emissions(names, revision)?;
        let exponent = self.terminal_pair(names.trap_exponent, 0.02)?;
        let threshold = self.terminal_pair(names.trap_threshold, 10.)?;
        let depletion_temperature = MosDepletionTemperatureCoefficients {
            capacitance_per_k: self.real(&[names.tc], 0.)?,
            potential_v_per_k: self.real(&[names.tp], 0.)?,
        };
        Ok(std::array::from_fn(|i| Bsim4JunctionComponent {
            saturation_density: saturation[i],
            capacitance_density: capacitance[i],
            depletion_shape: MosDepletionShape {
                potential_v: potential[i],
                grading: grading[i],
            },
            depletion_temperature,
            tunneling: Bsim4Tunneling {
                density: density[i],
                emission_coefficient: emission[i],
                emission_temperature_coefficient: emission_tc[i],
                saturation_temperature_exponent: exponent[i],
                threshold_v: threshold[i],
            },
        }))
    }

    fn diode_laws(&mut self, revision: Bsim4JunctionRevision) -> Result<[Bsim4DiodeLaw; 2]> {
        let selector = selector(self.real(&["DIOMOD"], 1.)?, 2, "DIOMOD")?;
        let reset = if revision == Bsim4JunctionRevision::V450 {
            0.1
        } else {
            0.
        };
        let reset_limit = |value: f64| if value <= 0. { reset } else { value };
        let forward = self
            .terminal_pair(["IJTHDFWD", "IJTHSFWD"], 0.1)?
            .map(reset_limit);
        if selector == 1 {
            return Ok(
                forward.map(|forward_limit_a| Bsim4DiodeLaw::ForwardLimited { forward_limit_a })
            );
        }
        let reset_bv = if revision == Bsim4JunctionRevision::V450 {
            10.
        } else {
            0.
        };
        let reset_xjbv = if revision == Bsim4JunctionRevision::V450 {
            1.
        } else {
            0.
        };
        let breakdown = self
            .terminal_pair(["BVD", "BVS"], 10.)?
            .map(|v| if v <= 0. { reset_bv } else { v });
        let coefficient = self.terminal_pair(["XJBVD", "XJBVS"], 1.)?.map(|v| {
            if v < 0. || (selector == 2 && v == 0.) {
                reset_xjbv
            } else {
                v
            }
        });
        if selector == 0 {
            return Ok(std::array::from_fn(|i| {
                Bsim4DiodeLaw::ExponentialBreakdown {
                    breakdown_voltage_v: breakdown[i],
                    breakdown_coefficient: coefficient[i],
                }
            }));
        }
        let reverse = self
            .terminal_pair(["IJTHDREV", "IJTHSREV"], 0.1)?
            .map(reset_limit);
        Ok(std::array::from_fn(|i| {
            Bsim4DiodeLaw::BidirectionalLimited {
                breakdown_voltage_v: breakdown[i],
                breakdown_coefficient: coefficient[i],
                forward_limit_a: forward[i],
                reverse_limit_a: reverse[i],
            }
        }))
    }

    fn bsim4_bandgap(&mut self, revision: Bsim4JunctionRevision) -> Result<MosJunctionBandgap> {
        let material = selector(self.real(&["MTRLMOD"], 0.)?, 1, "MTRLMOD")?;
        if material == 0 {
            return Ok(MosJunctionBandgap::SILICON);
        }
        ensure!(
            revision != Bsim4JunctionRevision::V450,
            "BSIM4 4.5.0 does not support MTRLMOD"
        );
        Ok(MosJunctionBandgap {
            zero_temperature_ev: self.real(&["BG0SUB"], 1.16)?,
            alpha_ev_per_k: self.real(&["TBGASUB"], 7.02e-4)?,
            beta_k: self.real(&["TBGBSUB"], 1108.)?,
        })
    }

    fn bsim4_models(
        &mut self,
        revision: Bsim4JunctionRevision,
        options: HspiceJunctionSourceOptions,
        scale: f64,
    ) -> Result<[Bsim4JunctionModel; 2]> {
        let nominal_temperature_k = self.nominal_temperature(options.nominal_temperature_k)?;
        let bandgap = self.bsim4_bandgap(revision)?;
        let law = self.diode_laws(revision)?;
        let emission = self.terminal_pair(["NJD", "NJS"], 1.)?;
        let exponent = self.terminal_pair(["XTID", "XTIS"], 3.)?;
        let bottom = self.components(0, scale, revision, None)?;
        let side = self.components(1, scale, revision, None)?;
        let gate = self.components(2, scale, revision, Some(&side))?;
        let width = self.real(&["JTWEFF"], 0.)? * scale;
        ensure!(
            revision != Bsim4JunctionRevision::V450 || width == 0.,
            "BSIM4 4.5.0 does not support JTWEFF"
        );
        Ok(std::array::from_fn(|i| Bsim4JunctionModel {
            revision,
            law: law[i],
            nominal_temperature_k,
            bandgap,
            emission_coefficient: emission[i],
            saturation_temperature_exponent: exponent[i],
            components: [bottom[i], side[i], gate[i]],
            tunneling_width_m: width,
        }))
    }

    fn native_layout(
        &mut self,
        revision: Bsim4JunctionRevision,
        scale: f64,
        instance: &[ModelParameter],
        mut evaluate_instance: impl FnMut(&str) -> Result<f64>,
    ) -> Result<NativeLayoutSettings> {
        let mut occurrence =
            |name: &str| finite_coefficient(instance, &[name], &mut evaluate_instance);
        let mut overridden =
            |name: &str, default| occurrence(name)?.map_or_else(|| self.real(&[name], default), Ok);
        let geometry_mode = selector(overridden("GEOMOD", 0.)?, 10, "GEOMOD")?;
        let automatic_resistance = selector(overridden("RGEOMOD", 1.)?, 1, "RGEOMOD")? == 1;
        let minimize_source = selector(occurrence("MIN")?.unwrap_or(0.), 1, "MIN")? == 1;
        let perimeter_mode = match selector(self.real(&["PERMOD"], 1.)?, 1, "PERMOD")? {
            0 => Bsim4PerimeterMode::SidewallOnly,
            _ => Bsim4PerimeterMode::IncludesGateEdge,
        };
        let contact_gate_spacing_m = self.real(&["DMCG"], 0.)? * scale;
        let contact_isolation_spacing_m = self
            .optional(&["DMCI"])?
            .map_or(contact_gate_spacing_m, |value| value * scale);
        Ok(NativeLayoutSettings {
            revision,
            geometry_mode,
            minimize_source,
            perimeter_mode,
            automatic_resistance,
            contact_gate_spacing_m,
            contact_isolation_spacing_m,
            merged_gate_spacing_m: self.real(&["DMDG"], 0.)? * scale,
            test_spacing_correction_m: self.real(&["DMCGT"], 0.)? * scale,
            sheet_resistance_ohm: self.real(&["RSH", "RL"], 0.)?,
        })
    }
}

impl ModelSelection {
    /// Bind a qualified BSIM4 junction/geometry policy.
    ///
    /// # Errors
    /// Unsupported source selector or release, duplicate parameters, or
    /// invalid coefficient binding. The omitted non-Berkeley CJ default remains unqualified.
    pub fn bind_hspice_bsim4_physical_policy(
        &self,
        instance: &[ModelParameter],
        options: HspiceJunctionSourceOptions,
        mut evaluate_model: impl FnMut(&str) -> Result<f64>,
        mut evaluate_instance: impl FnMut(&str) -> Result<f64>,
    ) -> Result<HspiceBsim4PhysicalPolicy> {
        let selected = self
            .hspice_mos_junction()?
            .context("missing BSIM4 ACM selector")?;
        let occurrence = self.bind_hspice_bsim4_occurrence(
            instance,
            options,
            &mut evaluate_model,
            &mut evaluate_instance,
        )?;
        let revision = revision(self)?;
        let mut coefficients = Coefficients {
            selection: self,
            evaluate: evaluate_model,
        };
        let scale = coefficients.model_scale(options.model_scale)?;
        let law = if let Some(mode) = selected.mode.linear_reverse_geometry() {
            let DiffusionResistance::Calculated { geometry, .. } = occurrence.diffusion else {
                bail!("internal BSIM4 geometry/resistance policy mismatch");
            };
            let model = coefficients.linear_reverse_model(
                options,
                scale,
                mode,
                LinearReverseDefaults {
                    // The chapter-2 area-density default and doping-derived
                    // default do not establish the exact level-54 default
                    // across releases or the width-normalized mode.
                    bottom_capacitance: None,
                    bottom_potential: 0.8,
                    sidewall_potential: None,
                },
            )?;
            JunctionPolicy::LinearReverse(Box::new(LinearReversePolicy {
                model,
                geometry,
                mode,
                direct_capacitance_f: [
                    coefficients.real(&["CBD"], 0.)?,
                    coefficients.real(&["CBS"], 0.)?,
                ],
            }))
        } else {
            let geometry = if selected.mode == HspiceMosJunctionMode::BerkeleyIsolated {
                BerkeleyGeometry::Native(coefficients.native_layout(
                    revision,
                    scale,
                    instance,
                    evaluate_instance,
                )?)
            } else {
                BerkeleyGeometry::Explicit
            };
            JunctionPolicy::Berkeley(Box::new(BerkeleyJunctionPolicy {
                models: coefficients.bsim4_models(revision, options, scale)?,
                geometry,
            }))
        };
        Ok(HspiceBsim4PhysicalPolicy { law, occurrence })
    }
}
