//! Extrinsic source/drain-to-backgate charge from b3soi{fd,dd,pd}ld.c.
//! Copyright 1990, 1999 Regents of the University of California; see package LICENSE.
use model_kernel_api::taylor::{GuardPredicate, GuardRecorder, arithmetic::Scalar};

use super::temperature::{Bsim3SoiDiffusionCharge, Bsim3SoiJunction};
use crate::ModelError;

/// One capacitive branch charge and its voltage derivative, in C and F.
///
/// Both values use true physical polarity, not internal MOS-normalized bias.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Bsim3SoiChargePoint<S = f64> {
    /// Charge on the first terminal in the voltage difference (opposite charge on the other terminal).
    pub charge: S,
    /// Derivative of charge with respect to branch voltage.
    pub capacitance: S,
}

/// Region selection captured at temperature preparation, independent of bias.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum BottomChargeLaw {
    LinearBox,
    Interpolated {
        origin: f64,
        end: f64,
        box_at_origin: bool,
    },
}

impl BottomChargeLaw {
    pub(super) const fn prepare(
        pd: bool,
        minimum_density: f64,
        same_polarity: bool,
        flat_band: f64,
        threshold: f64,
    ) -> Self {
        if pd && minimum_density == 0.0 {
            Self::LinearBox
        } else {
            let (origin, end) = if same_polarity {
                (flat_band, threshold)
            } else {
                (threshold, flat_band)
            };
            Self::Interpolated {
                origin,
                end,
                box_at_origin: same_polarity,
            }
        }
    }

    fn evaluate<S: Scalar>(
        self,
        terminal: Bsim3SoiDiffusionCharge,
        transition: f64,
        voltage: S,
        site: u16,
        guards: &mut GuardRecorder<'_>,
    ) -> Bsim3SoiChargePoint<S> {
        let (charge, capacitance) = match self {
            Self::LinearBox => (
                voltage.scale(terminal.box_capacitance),
                S::constant(terminal.box_capacitance),
            ),
            Self::Interpolated {
                origin,
                end,
                box_at_origin,
            } => {
                let (low, high) = if box_at_origin {
                    (terminal.box_capacitance, terminal.minimum_capacitance)
                } else {
                    (terminal.minimum_capacitance, terminal.box_capacitance)
                };
                let active = terminal.lower_coefficient != 0.0 || terminal.upper_coefficient != 0.0;
                if guards.select(
                    site,
                    GuardPredicate::Less,
                    voltage,
                    S::constant(origin),
                    active,
                ) {
                    ((voltage - S::constant(origin)).scale(low), S::constant(low))
                } else if guards.select(
                    site + 1,
                    GuardPredicate::Less,
                    voltage,
                    S::constant(transition),
                    active,
                ) {
                    let delta = voltage - S::constant(origin);
                    let square = delta * delta;
                    (
                        delta * (S::constant(low) - square.scale(terminal.lower_coefficient / 3.0)),
                        S::constant(low) - square.scale(terminal.lower_coefficient),
                    )
                } else if guards.select(
                    site + 2,
                    GuardPredicate::Less,
                    voltage,
                    S::constant(end),
                    active,
                ) {
                    let delta = voltage - S::constant(end);
                    let square = delta * delta;
                    (
                        voltage.scale(high).offset(terminal.integration_constant)
                            + delta.scale(terminal.upper_coefficient / 3.0) * square,
                        square.scale(terminal.upper_coefficient).offset(high),
                    )
                } else {
                    (
                        voltage.scale(high).offset(terminal.integration_constant),
                        S::constant(high),
                    )
                }
            }
        };
        Bsim3SoiChargePoint {
            charge: charge + voltage.scale(terminal.edge_capacitance),
            capacitance: capacitance.offset(terminal.edge_capacitance),
        }
    }
}

impl Bsim3SoiJunction {
    /// Evaluate extrinsic bottom and sidewall charge at true drain-to-backgate
    /// and source-to-backgate voltages, in that order.
    ///
    /// A scalar Taylor germ selects its one-sided
    /// region using its first nonzero coefficient at an exact boundary.
    /// # Errors
    /// Nonfinite voltage or nonfinite resulting charge/capacitance.
    pub fn evaluate_bottom_charge<S: Scalar>(
        &self,
        voltage: [S; 2],
        guards: &mut GuardRecorder<'_>,
    ) -> Result<[Bsim3SoiChargePoint<S>; 2], ModelError> {
        if !voltage.into_iter().all(Scalar::is_finite) {
            return Err(ModelError::InvalidPhysicalParameter(
                "SOI bottom charge voltage",
            ));
        }
        // Reserve stable family-local sites 0–2 for drain, 3–5 for source.
        let result = [
            self.bottom_charge_law.evaluate(
                self.diffusion_charge[0],
                self.charge_transition,
                voltage[0],
                0,
                guards,
            ),
            self.bottom_charge_law.evaluate(
                self.diffusion_charge[1],
                self.charge_transition,
                voltage[1],
                3,
                guards,
            ),
        ];
        if result
            .iter()
            .any(|entry| !entry.charge.is_finite() || !entry.capacitance.is_finite())
        {
            return Err(ModelError::InvalidPhysicalParameter("SOI bottom charge"));
        }
        Ok(result)
    }
}

/// Native smooth gate-overlap parameters not included in the base capacitance.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct OverlapLaw {
    pub(super) edge: [f64; 2],
    pub(super) kappa: f64,
}

impl super::Bsim3SoiPreparedOccurrence {
    /// Evaluate physical gate-to-drain, gate-to-source and gate-to-backgate
    /// overlap charge and capacitance, in that order.
    ///
    /// The shared smooth BSIM3
    /// arithmetic uses normalized internal voltage, then restores true charge
    /// polarity. Geometry and edge coefficients are occurrence-specific.
    /// # Errors
    /// Nonfinite input or nonrepresentable output at the requested voltage.
    pub fn evaluate_overlap_charge<S: Scalar>(
        &self,
        voltage: [S; 3],
    ) -> Result<[Bsim3SoiChargePoint<S>; 3], ModelError> {
        if !voltage.into_iter().all(Scalar::is_finite) {
            return Err(ModelError::InvalidPhysicalParameter("SOI overlap voltage"));
        }
        let polarity = match self.polarity() {
            crate::MosPolarity::Nmos => 1.0,
            crate::MosPolarity::Pmos => -1.0,
        };
        let base = self.transport.overlap_capacitance;
        let law = self.transport.overlap_law;
        let overlap = |index: usize| {
            if law.edge[index] == 0.0 {
                Bsim3SoiChargePoint {
                    charge: voltage[index].scale(base[index]),
                    capacitance: S::constant(base[index]),
                }
            } else {
                let (capacitance, charge) = crate::bsim3_common::charge::overlap_cv(
                    voltage[index].scale(polarity),
                    base[index],
                    law.edge[index],
                    law.kappa,
                );
                Bsim3SoiChargePoint {
                    charge: charge.scale(polarity),
                    capacitance,
                }
            }
        };
        let result = [
            overlap(0),
            overlap(1),
            Bsim3SoiChargePoint {
                charge: voltage[2].scale(base[2]),
                capacitance: S::constant(base[2]),
            },
        ];
        if result
            .iter()
            .any(|entry| !entry.charge.is_finite() || !entry.capacitance.is_finite())
        {
            return Err(ModelError::InvalidPhysicalParameter("SOI overlap charge"));
        }
        Ok(result)
    }
}
