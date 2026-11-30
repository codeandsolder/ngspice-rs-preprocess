//! Typed, history-free BSIM3 observations at the exact evaluated coordinates.
//! Native asks and physical residual rows have distinct conventions.
use model_compact_intrinsic::bsim3v33::{Bias, Point as NativePoint};

/// Physical D/G/S/B values, including polarity and multiplicity.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct IntrinsicTerminals {
    pub voltage: [f64; 4],
    pub current: [f64; 4],
    /// Actual terminal storage, not equilibrium mobile charge in NQS.
    pub charge: Option<[f64; 4]>,
}

/// The internal NQS equation is not an electrical terminal.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DeficitObservation {
    pub coordinate: f64,
    pub residual: f64,
    pub storage: f64,
}

/// One evaluation of the prepared kernel. Native equilibrium observations
/// are distinct from the actual physical intrinsic F/Q and external residual.
#[derive(Clone, Debug, PartialEq)]
pub struct Bsim3Observations {
    pub native: NativePoint,
    pub intrinsic: IntrinsicTerminals,
    /// External electrical residual, including series branches. Displacement
    /// currents are a consumer calculation; hidden-node residuals need not be
    /// zero at a trial point.
    pub external_current: [f64; 4],
    pub deficit: Option<DeficitObservation>,
    pub multiplier: f64,
    pub polarity: i8,
}

/// Immutable occurrence geometry; dimensions in metres, areas in m² and
/// conductances in siemens including multiplicity.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OccurrenceGeometry {
    pub drawn_length: f64,
    pub drawn_width: f64,
    pub effective_length: f64,
    pub effective_width: f64,
    pub cv_length: f64,
    pub cv_width: f64,
    pub drain_area: f64,
    pub source_area: f64,
    pub drain_perimeter: f64,
    pub source_perimeter: f64,
    pub drain_conductance: f64,
    pub source_conductance: f64,
    /// Native L readback can differ from physical drawn length in v3.2.
    pub reported_length: f64,
}

macro_rules! operating_asks {
    ($($name:ident => $keyword:literal,)*) => {
        /// Native history-free operating-point asks. CQG/CQD/CQB require
        /// consumer integration history and are not constitutive values.
        #[derive(Clone, Copy, Debug, Eq, PartialEq, Hash)]
        pub enum OperatingAsk { $($name,)* }

        impl OperatingAsk {
            /// Resolve a source keyword without guessing a physical quantity.
            #[must_use]
            pub const fn from_keyword(keyword: &str) -> Option<Self> {
                $(if keyword.eq_ignore_ascii_case($keyword) { return Some(Self::$name); })*
                None
            }

            #[must_use]
            pub const fn keyword(self) -> &'static str {
                match self { $(Self::$name => $keyword,)* }
            }

            pub const ALL: &[Self] = &[$(Self::$name,)*];
        }
    };
}

operating_asks! {
    DrainCurrent => "id",
    BulkDrainCurrent => "ibd",
    BulkSourceCurrent => "ibs",
    Transconductance => "gm",
    OutputConductance => "gds",
    BodyTransconductance => "gmbs",
    BulkDrainConductance => "gbd",
    BulkSourceConductance => "gbs",
    DrainSourceVoltage => "vds",
    GateSourceVoltage => "vgs",
    BulkSourceVoltage => "vbs",
    BulkDrainVoltage => "vbd",
    Threshold => "vth",
    SaturationVoltage => "vdsat",
    GateCharge => "qg",
    DrainCharge => "qd",
    BulkCharge => "qb",
    BulkDrainCharge => "qbd",
    BulkSourceCharge => "qbs",
    GateGateCapacitance => "cgg",
    GateDrainCapacitance => "cgd",
    GateSourceCapacitance => "cgs",
    DrainGateCapacitance => "cdg",
    DrainDrainCapacitance => "cdd",
    DrainSourceCapacitance => "cds",
    BulkGateCapacitance => "cbg",
    BulkDrainCapacitance => "cbd",
    BulkSourceCapacitance => "cbs",
    BulkDrainJunctionCapacitance => "capbd",
    BulkSourceJunctionCapacitance => "capbs",
}

impl Bsim3Observations {
    /// Original source-referenced, polarity-normalized voltage coordinates,
    /// distinct from the mode-selected coordinates in the transport sample.
    #[must_use]
    pub fn normalized_bias(&self) -> Bias {
        let [drain, gate, source, bulk] = self.intrinsic.voltage;
        let sign = f64::from(self.polarity);
        Bias {
            vds: sign * (drain - source),
            vgs: sign * (gate - source),
            vbs: sign * (bulk - source),
        }
    }

    /// Native ask convention, not a physical terminal-current/Jacobian lookup.
    /// Multiplicity scales currents, conductances and charges, not voltages.
    /// Intrinsic capacitance asks are equilibrium partials, not the augmented
    /// F/Q matrix. Source columns use the corrected physical body derivative
    /// rather than the upstream erroneous readback. Missing storage is absent.
    #[must_use]
    pub fn ask(&self, ask: OperatingAsk) -> Option<f64> {
        use OperatingAsk as A;
        let d = &self.native.dc;
        let m = self.multiplier;
        Some(match ask {
            A::DrainCurrent => d.ids * m,
            A::BulkDrainCurrent => d.cbd * m,
            A::BulkSourceCurrent => d.cbs * m,
            A::Transconductance => d.gm * m,
            A::OutputConductance => d.gds * m,
            A::BodyTransconductance => d.gmbs * m,
            A::BulkDrainConductance => d.gbd * m,
            A::BulkSourceConductance => d.gbs * m,
            A::DrainSourceVoltage => self.normalized_bias().vds,
            A::GateSourceVoltage => self.normalized_bias().vgs,
            A::BulkSourceVoltage => self.normalized_bias().vbs,
            A::BulkDrainVoltage => {
                let b = self.normalized_bias();
                b.vbs - b.vds
            }
            A::Threshold => d.von,
            A::SaturationVoltage => d.vdsat,
            A::GateCharge | A::DrainCharge | A::BulkCharge => {
                let charge = self.intrinsic.charge?;
                let row = match ask {
                    A::GateCharge => 1,
                    A::DrainCharge => 0,
                    _ => 3,
                };
                charge[row] * f64::from(self.polarity)
            }
            other => {
                let c = self.native.charge.as_ref()?;
                m * match other {
                    A::BulkDrainCharge => c.qbd,
                    A::BulkSourceCharge => c.qbs,
                    A::GateGateCapacitance => c.cggb,
                    A::GateDrainCapacitance => c.cgdb,
                    A::GateSourceCapacitance => c.cgsb,
                    A::DrainGateCapacitance => c.cdgb,
                    A::DrainDrainCapacitance => c.cddb,
                    A::DrainSourceCapacitance => c.cdsb,
                    A::BulkGateCapacitance => c.cbgb,
                    A::BulkDrainCapacitance => c.cbdb,
                    A::BulkSourceCapacitance => c.cbsb,
                    A::BulkDrainJunctionCapacitance => c.capbd,
                    A::BulkSourceJunctionCapacitance => c.capbs,
                    _ => return None,
                }
            }
        })
    }
}
