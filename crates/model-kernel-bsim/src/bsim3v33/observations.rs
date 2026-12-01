//! Typed, history-free BSIM3 observations at the exact evaluated coordinates.
//! Native asks and physical residual rows have distinct conventions.
use model_compact_intrinsic::bsim3v33::{Bias, Point as NativePoint};
use model_kernel_api::taylor::arithmetic::Scalar;

/// Physical D/G/S/B values, including polarity and multiplicity.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct IntrinsicTerminals<S = f64> {
    pub voltage: [S; 4],
    pub current: [S; 4],
    /// Actual terminal storage, not equilibrium mobile charge in NQS.
    pub charge: Option<[S; 4]>,
}

/// The internal NQS equation is not an electrical terminal.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct DeficitObservation<S = f64> {
    pub coordinate: S,
    pub residual: S,
    pub storage: S,
}

/// One evaluation of the prepared kernel. Native equilibrium observations
/// are distinct from the actual physical intrinsic F/Q and external residual.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Bsim3Observations<S = f64> {
    pub native: NativePoint<S>,
    pub intrinsic: IntrinsicTerminals<S>,
    /// External electrical residual, including series branches. Displacement
    /// currents are a consumer calculation; hidden-node residuals need not be
    /// zero at a trial point.
    pub external_current: [S; 4],
    pub deficit: Option<DeficitObservation<S>>,
    pub multiplier: S,
    pub polarity: i8,
}

/// Immutable occurrence geometry; dimensions in metres, areas in m² and
/// conductances in siemens including multiplicity.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct OccurrenceGeometry<S = f64> {
    pub drawn_length: S,
    pub drawn_width: S,
    pub effective_length: S,
    pub effective_width: S,
    pub cv_length: S,
    pub cv_width: S,
    pub drain_area: S,
    pub source_area: S,
    pub drain_perimeter: S,
    pub source_perimeter: S,
    pub drain_conductance: S,
    pub source_conductance: S,
    /// Native L readback can differ from physical drawn length in v3.2.
    pub reported_length: S,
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

impl<S: Scalar> Bsim3Observations<S> {
    /// Original source-referenced, polarity-normalized voltage coordinates,
    /// distinct from the mode-selected coordinates in the transport sample.
    #[must_use = "the returned bias has the native polarity convention"]
    pub fn normalized_bias(&self) -> Bias<S> {
        let [drain, gate, source, bulk] = self.intrinsic.voltage;
        let sign = f64::from(self.polarity);
        Bias {
            vds: (drain - source).scale(sign),
            vgs: (gate - source).scale(sign),
            vbs: (bulk - source).scale(sign),
        }
    }

    /// Native ask convention, not a physical terminal-current/Jacobian lookup.
    /// Multiplicity scales currents, conductances and charges, not voltages.
    /// Intrinsic capacitance asks are equilibrium partials, not the augmented
    /// F/Q matrix. Source columns use the corrected physical body derivative
    /// rather than the upstream erroneous readback. Missing storage is absent.
    #[must_use = "the returned observation may be unavailable"]
    pub fn ask(&self, ask: OperatingAsk) -> Option<S> {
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
                charge[row].scale(f64::from(self.polarity))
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
