//! Projected endpoint charge partition and mobile carrier sheets.

use super::{
    D, Endpoint, HiSim2DepletionConduction,
    math::{
        ceiling, ceiling_gap, floor, front_remainder_difference, positive_root_remainder, remainder,
    },
};
use crate::ModelError;

// Native depletion-charge smoothing widths, in metres or volts as named.
const FILM_DROP_SMOOTHING_V: f64 = 0.1;
const SOURCE_WIDTH_SMOOTHING_M: f64 = 5e-8;
const DRAIN_WIDTH_SMOOTHING_M: f64 = 1e-8;
const RESIDUAL_WIDTH_FLOOR_M: f64 = 1e-20;
const RESIDUAL_WIDTH_SMOOTHING_M: f64 = 1e-14;
const BACK_POTENTIAL_SMOOTHING_V: f64 = 0.8;
pub(super) const FRONT_POTENTIAL_SMOOTHING_V: f64 = 0.06;
const SURFACE_RADICAND_GUARD: f64 = 1e-15;

#[derive(Clone, Copy)]
pub(super) struct Sheets<const N: usize> {
    pub(super) surface: D<N>,
    pub(super) electrons: D<N>,
    pub(super) surface_depletion: D<N>,
    pub(super) minority: D<N>,
    pub(super) film: D<N>,
    pub(super) substrate: D<N>,
    pub(super) front: D<N>,
}

impl<const N: usize> Sheets<N> {
    pub(super) const fn fields(self) -> [D<N>; 7] {
        [
            self.surface,
            self.electrons,
            self.surface_depletion,
            self.minority,
            self.film,
            self.substrate,
            self.front,
        ]
    }
}

impl HiSim2DepletionConduction {
    fn film_width<const N: usize>(&self, drop: D<N>, smoothing: f64) -> D<N> {
        ceiling(
            (drop * self.material.film_width_factor).sqrt(),
            D::constant(self.material.thickness),
            smoothing,
            2.,
        )
    }

    pub(super) fn sheets<const N: usize>(
        &self,
        endpoint: Endpoint<N>,
        body: D<N>,
        smoothing: f64,
    ) -> Result<Sheets<N>, ModelError> {
        let chi = (endpoint.surface - endpoint.layer) * self.material.beta;
        let base = remainder(chi) + SURFACE_RADICAND_GUARD;
        let zero = D::constant(0.);
        let film_drop = endpoint.layer - endpoint.junction;
        let substrate_drop = endpoint.junction - body + self.material.built_in;
        if substrate_drop.value <= 0. || (chi.value >= 0. && film_drop.value <= 0.) {
            return Err(ModelError::InvalidPhysicalParameter(
                "depletion junction width",
            ));
        }
        let (surface, electrons, surface_depletion, minority, drop) = if chi.value >= 0. {
            let charge = base.sqrt() * -self.material.bulk_charge;
            (charge, charge, zero, zero, film_drop)
        } else {
            let minority_rad = ((body - endpoint.surface) * self.material.beta
                + self.material.log_carrier_ratio)
                .exp()
                * -chi.exp_m1();
            let charge = (base + minority_rad).sqrt() * self.material.bulk_charge;
            let (depletion, minority) = if endpoint.fully_projected {
                (zero, zero)
            } else {
                (
                    base.sqrt() * self.material.bulk_charge,
                    minority_rad / ((-chi + minority_rad).sqrt() + (-chi).sqrt())
                        * self.material.bulk_charge,
                )
            };
            (
                charge,
                zero,
                depletion,
                minority,
                floor(film_drop, 0., FILM_DROP_SMOOTHING_V, 2.),
            )
        };
        let film = self.film_width(drop, smoothing) * self.material.film_charge;
        let substrate = (substrate_drop * self.material.substrate_width_factor).sqrt()
            * -self.material.substrate_charge;
        let front = positive_root_remainder(
            floor(
                endpoint.surface - endpoint.quasi_fermi,
                0.,
                FRONT_POTENTIAL_SMOOTHING_V,
                2.,
            ) * self.material.beta,
        ) * -self.material.bulk_charge;
        Ok(Sheets {
            surface,
            electrons,
            surface_depletion,
            minority,
            film,
            substrate,
            front,
        })
    }

    pub(super) fn source_sheets<const N: usize>(
        &self,
        source: Endpoint<N>,
        body: D<N>,
    ) -> Result<(Sheets<N>, [D<N>; 2]), ModelError> {
        let sheets = self.sheets(source, body, SOURCE_WIDTH_SMOOTHING_M)?;
        let unconstrained_width = (floor(
            source.layer - source.junction,
            0.,
            FILM_DROP_SMOOTHING_V,
            2.,
        ) * self.material.film_width_factor)
            .sqrt();
        let width_gap = ceiling_gap(
            unconstrained_width,
            self.material.thickness,
            DRAIN_WIDTH_SMOOTHING_M,
            2.,
        );
        let width = ceiling(
            unconstrained_width,
            D::constant(self.material.thickness),
            DRAIN_WIDTH_SMOOTHING_M,
            2.,
        );
        let surface_width = (floor(source.layer - source.surface, 0., FILM_DROP_SMOOTHING_V, 2.)
            * self.material.film_width_factor)
            .sqrt();
        let residual = floor(
            width_gap - surface_width,
            RESIDUAL_WIDTH_FLOOR_M,
            RESIDUAL_WIDTH_SMOOTHING_M,
            2.,
        ) * -self.material.film_charge;
        let reference = if source.fully_projected {
            source.surface
        } else {
            let d = source.surface - source.junction + self.material.film_drop;
            source.junction + d * d / (4. * self.material.film_drop)
        };
        let back = ((ceiling(
            reference,
            source.quasi_fermi,
            BACK_POTENTIAL_SMOOTHING_V,
            2.,
        ) - source.quasi_fermi)
            * self.material.beta)
            .exp()
            * width
            * -self.material.film_charge;
        Ok((sheets, [residual, back]))
    }

    pub(super) fn drain_sheets<const N: usize>(
        &self,
        drain: Endpoint<N>,
        body: D<N>,
    ) -> Result<Sheets<N>, ModelError> {
        self.sheets(drain, body, DRAIN_WIDTH_SMOOTHING_M)
    }
}

impl HiSim2DepletionConduction {
    pub(super) fn front_diffusion<const N: usize>(
        &self,
        source: Endpoint<N>,
        drain: Endpoint<N>,
    ) -> D<N> {
        let difference = source.surface - drain.surface + drain.quasi_fermi;
        front_remainder_difference(
            source.surface,
            drain.surface - drain.quasi_fermi,
            difference,
            FRONT_POTENTIAL_SMOOTHING_V,
            self.material.beta,
        ) * self.material.bulk_charge
    }
}
