//! BSIM4 folded-layout diffusion geometry and physical sheet resistance.
//!
//! The layout equations are shared by native 4.5.0, 4.6.4 and 4.7.0
//! (b4v5geo.c, b4v6geo.c and b4v7geo.c). Explicit perimeter handling
//! differs by revision. No circuit nodes or artificial conductance are created.

use super::{
    Bsim4JunctionGeometry, Bsim4JunctionPerimeter, Bsim4Revision, finite, nonnegative, positive,
};
use crate::ModelError;

/// Explicit diffusion parameters, already expressed in SI before parallel M.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Bsim4DiffusionOverrides {
    pub area_m2: Option<f64>,
    pub perimeter_m: Option<f64>,
    pub squares: Option<f64>,
}

/// Native PERMOD specifies the interpretation of explicitly supplied perimeters.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Bsim4PerimeterMode {
    SidewallOnly,
    IncludesGateEdge,
}

/// Effective junction width, finger count, and contact spacings (all in SI).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bsim4NativeLayout {
    pub revision: Bsim4Revision,
    pub junction_width_per_finger_m: f64,
    pub fingers: f64,
    /// Native GEOMOD, 0 through 10.
    pub geometry_mode: u8,
    /// Native MIN=1 minimizes the number of source diffusions.
    pub minimize_source: bool,
    pub perimeter_mode: Bsim4PerimeterMode,
    /// Native RGEOMOD=1 enables automatic sheet resistance.
    pub automatic_resistance: bool,
    pub contact_gate_spacing_m: f64,
    pub contact_isolation_spacing_m: f64,
    pub merged_gate_spacing_m: f64,
    /// Layout correction DMCGT, subtracted from DMCG and DMDG.
    pub test_spacing_correction_m: f64,
    pub sheet_resistance_ohm: f64,
}

/// Physical native diffusion preparation, in drain/source order.
/// The reset flags let the source/consumer issue diagnostics at its own boundary.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bsim4NativeDiffusion {
    pub junctions: [Bsim4JunctionGeometry; 2],
    pub nominal_resistance_ohm: [f64; 2],
    pub reset_negative_area: [bool; 2],
    pub reset_negative_perimeter: [bool; 2],
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum EndKind {
    Isolated,
    Shared,
    MergedSingle,
    MergedDistributed,
}

#[derive(Clone, Copy)]
struct Counts {
    end: f64,
    interior: f64,
}

#[derive(Clone, Copy)]
struct Spacings {
    contact: f64,
    isolated: f64,
    merged: f64,
}

impl Spacings {
    fn new(layout: &Bsim4NativeLayout) -> Result<Self, ModelError> {
        let correction = finite(layout.test_spacing_correction_m, "BSIM4 DMCGT")?;
        let contact = nonnegative(
            layout.contact_gate_spacing_m - correction,
            "BSIM4 effective DMCG",
        )?;
        let isolation = nonnegative(layout.contact_isolation_spacing_m, "BSIM4 DMCI")?;
        Ok(Self {
            contact,
            isolated: nonnegative(contact + isolation, "BSIM4 isolated diffusion length")?,
            merged: nonnegative(
                layout.merged_gate_spacing_m - correction,
                "BSIM4 effective DMDG",
            )?,
        })
    }

    const fn length(self, end: EndKind) -> f64 {
        match end {
            EndKind::Isolated => self.isolated,
            EndKind::Shared => self.contact,
            EndKind::MergedSingle | EndKind::MergedDistributed => self.merged,
        }
    }
}

fn folded_counts(fingers: f64, minimize_source: bool) -> [Counts; 2] {
    if fingers.trunc() % 2. == 0. {
        let minimum = Counts {
            end: 0.,
            interior: fingers,
        };
        let maximum = Counts {
            end: 2.,
            interior: (fingers - 2.).max(0.),
        };
        if minimize_source {
            [maximum, minimum]
        } else {
            [minimum, maximum]
        }
    } else {
        [Counts {
            end: 1.,
            interior: fingers - 1.,
        }; 2]
    }
}

/// All modes below 9 share the same interior contact. End geometries alone
/// distinguish modes 0 through 8.
const fn end_kinds(mode: u8) -> Result<[EndKind; 2], ModelError> {
    use EndKind::{Isolated, MergedDistributed, MergedSingle, Shared};
    Ok(match mode {
        0 => [Isolated, Isolated],
        1 | 9 => [Shared, Isolated],
        2 | 10 => [Isolated, Shared],
        3 => [Shared, Shared],
        4 => [MergedSingle, Isolated],
        5 => [MergedDistributed, Shared],
        6 => [Isolated, MergedSingle],
        7 => [Shared, MergedDistributed],
        8 => [MergedSingle, MergedSingle],
        _ => return Err(ModelError::InvalidPhysicalParameter("BSIM4 GEOMOD")),
    })
}

fn terminal_counts(
    mode: u8,
    fingers: f64,
    minimize_source: bool,
) -> Result<[Counts; 2], ModelError> {
    if mode < 9 {
        return Ok(folded_counts(fingers, minimize_source));
    }
    // The asymmetric isolated/shared layouts are defined for even NF only.
    if fingers < 2. || fingers % 2. != 0. {
        return Err(ModelError::InvalidPhysicalParameter(
            "BSIM4 GEOMOD 9/10 requires even NF",
        ));
    }
    let shared = Counts {
        end: 0.,
        interior: fingers,
    };
    let isolated = Counts {
        end: 1.,
        interior: fingers - 1.,
    };
    Ok(if mode == 9 {
        [shared, isolated]
    } else {
        [isolated, shared]
    })
}

fn automatic_geometry(width: f64, spacings: Spacings, counts: Counts, end: EndKind) -> [f64; 2] {
    let end_length = spacings.length(end);
    let diffusion_length = counts
        .interior
        .mul_add(spacings.contact, counts.end * end_length);
    let isolated_edge = if end == EndKind::Isolated {
        counts.end * width
    } else {
        0.
    };
    [
        diffusion_length * width,
        2f64.mul_add(diffusion_length, isolated_edge),
    ]
}

fn parallel_present(first: f64, second: f64) -> f64 {
    if first == 0. || second == 0. {
        first.max(second)
    } else {
        let smaller = first.min(second);
        smaller / (1. + smaller / first.max(second))
    }
}

fn sheet_leg(sheet: f64, length: f64, width: f64, count: f64) -> f64 {
    if count == 0. {
        0.
    } else {
        sheet * (length / width) / count
    }
}

fn automatic_resistance(
    layout: &Bsim4NativeLayout,
    spacings: Spacings,
    counts: Counts,
    end: EndKind,
) -> f64 {
    let sheet = layout.sheet_resistance_ohm;
    let width = layout.junction_width_per_finger_m;
    if layout.geometry_mode >= 9 {
        // GEO9/10 use the special asymmetric wide-contact equations, not
        // the one-isolated diffusion count used by the area/perimeter formula.
        let (interior, ends) = if end == EndKind::Isolated {
            (layout.fingers - 2., 2.)
        } else {
            (layout.fingers, 0.)
        };
        return parallel_present(
            sheet_leg(sheet, spacings.contact, width, interior),
            sheet_leg(sheet, spacings.contact, width, ends),
        );
    }
    let interior = sheet_leg(sheet, spacings.contact, width, counts.interior);
    let end = match end {
        EndKind::Isolated | EndKind::Shared => {
            sheet_leg(sheet, spacings.contact, width, counts.end)
        }
        EndKind::MergedSingle => sheet_leg(sheet, spacings.merged, width, 1.),
        EndKind::MergedDistributed => sheet_leg(sheet, spacings.merged, width, counts.end),
    };
    parallel_present(interior, end)
}

impl Bsim4NativeLayout {
    fn checked_geometry(&self) -> Result<(Spacings, [Counts; 2], [EndKind; 2]), ModelError> {
        positive(
            self.junction_width_per_finger_m,
            "BSIM4 effective junction width",
        )?;
        let fingers = positive(self.fingers, "BSIM4 finger count")?;
        if fingers < 1. || fingers.trunc() > f64::from(i32::MAX) {
            return Err(ModelError::InvalidPhysicalParameter(
                "BSIM4 native finger count",
            ));
        }
        nonnegative(self.sheet_resistance_ohm, "BSIM4 sheet resistance")?;
        Ok((
            Spacings::new(self)?,
            terminal_counts(self.geometry_mode, fingers, self.minimize_source)?,
            end_kinds(self.geometry_mode)?,
        ))
    }

    fn resistance(
        &self,
        squares: Option<f64>,
        spacings: Spacings,
        counts: Counts,
        kind: EndKind,
    ) -> Result<f64, ModelError> {
        let value = match squares {
            Some(value) => {
                self.sheet_resistance_ohm * nonnegative(value, "BSIM4 explicit diffusion squares")?
            }
            None if self.automatic_resistance => automatic_resistance(self, spacings, counts, kind),
            None => 0.,
        };
        nonnegative(value, "BSIM4 nominal diffusion resistance")
    }

    /// Resolve only the nominal drain/source series resistances. Native
    /// setup uses drawn width and NF*M for node selection, while temperature
    /// preparation uses the effective width and NF for physical resistance.
    /// No artificial geometry is needed to reuse the resistance law.
    ///
    /// # Errors
    /// Invalid geometry, contact spacings, squares or nonrepresentable resistance.
    pub fn nominal_resistances(&self, squares: [Option<f64>; 2]) -> Result<[f64; 2], ModelError> {
        let (spacings, counts, kinds) = self.checked_geometry()?;
        Ok([
            self.resistance(squares[0], spacings, counts[0], kinds[0])?,
            self.resistance(squares[1], spacings, counts[1], kinds[1])?,
        ])
    }

    /// Resolve explicit/automatic geometry and nominal sheet resistance.
    ///
    /// # Errors
    /// Invalid layout selectors, dimensions, or unrepresentable physical values.
    /// Older releases' negative effective geometry is not a physical junction;
    /// it is rejected instead of silently adopting a newer release's clamp.
    pub fn prepare(
        &self,
        explicit: [Bsim4DiffusionOverrides; 2],
    ) -> Result<Bsim4NativeDiffusion, ModelError> {
        let (spacings, counts, kinds) = self.checked_geometry()?;
        let width = self.junction_width_per_finger_m;
        let fingers = self.fingers;
        let edge = positive(width * fingers, "BSIM4 total gate edge")?;
        let mut result = Bsim4NativeDiffusion {
            junctions: [Bsim4JunctionGeometry {
                area_m2: 0.,
                perimeter: Bsim4JunctionPerimeter::NativeSidewall(0.),
                junction_width_per_finger_m: width,
                fingers,
            }; 2],
            nominal_resistance_ohm: [0.; 2],
            reset_negative_area: [false; 2],
            reset_negative_perimeter: [false; 2],
        };
        for (index, ((fields, counts), kind)) in
            explicit.into_iter().zip(counts).zip(kinds).enumerate()
        {
            let [area, perimeter] = automatic_geometry(width, spacings, counts, kind);
            let area = finite(fields.area_m2.unwrap_or(area), "BSIM4 diffusion area")?;
            let perimeter = match fields.perimeter_m {
                Some(value) => {
                    let value = finite(value, "BSIM4 explicit perimeter")?;
                    if self.revision != Bsim4Revision::V450 && value <= 0. {
                        result.reset_negative_perimeter[index] = value < 0.;
                        0.
                    } else if self.perimeter_mode == Bsim4PerimeterMode::IncludesGateEdge {
                        value - edge
                    } else {
                        value
                    }
                }
                None => perimeter,
            };
            result.reset_negative_area[index] = area < 0. && self.revision == Bsim4Revision::V470;
            result.reset_negative_perimeter[index] |=
                perimeter < 0. && self.revision != Bsim4Revision::V450;
            let area = if result.reset_negative_area[index] {
                0.
            } else {
                area
            };
            let perimeter = if result.reset_negative_perimeter[index] {
                0.
            } else {
                perimeter
            };
            result.junctions[index].area_m2 = nonnegative(area, "BSIM4 effective diffusion area")?;
            result.junctions[index].perimeter = Bsim4JunctionPerimeter::NativeSidewall(
                nonnegative(perimeter, "BSIM4 effective sidewall")?,
            );
            result.nominal_resistance_ohm[index] =
                self.resistance(fields.squares, spacings, counts, kind)?;
        }
        Ok(result)
    }
}
