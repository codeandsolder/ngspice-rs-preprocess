//! Shared source/drain endpoint Poisson law for `HiSIM2` CODEP devices.
//! Copyright (C) 2014 Hiroshima University & STARC; see package LICENSE.

mod root;

use super::{PreparedHiSim2Instance, channel::SILICON_PERMITTIVITY, temperature::ELECTRON_CHARGE};
use crate::{ModelError, differential::Jet};
use root::bracketed;

type D<const N: usize> = Jet<f64, N>;

// Source smoothing scales from the depletion endpoint Poisson equation.
const LAYER_POTENTIAL_SMOOTHING: f64 = 0.12;
const LAYER_DROP_SMOOTHING: f64 = 0.1;
const LAYER_WIDTH_SMOOTHING: f64 = 1e-8;
const FULL_DEPLETION_PROJECTION: f64 = 0.04;
const SURFACE_RADICAND_GUARD: f64 = 1e-15;

/// Independent local depletion-endpoint coordinates.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2DepletionInput {
    /// Confined, polarity-normalized body potential in volts.
    pub body_v: f64,
    /// Effective gate potential including native flatband and gate corrections.
    pub gate_v: f64,
    /// Bias-dependent oxide capacitance per area in F/m².
    pub oxide_capacitance_f_m2: f64,
    /// Local electron quasi-Fermi potential: zero at source, effective drain at drain.
    pub endpoint_v: f64,
}

/// A depletion endpoint field and its independent-coordinate partials.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2DepletionDifferential {
    /// Field value in the units of the containing field.
    pub value: f64,
    /// Derivatives in body, gate, oxide capacitance, endpoint order.
    pub partials: [f64; 4],
}

/// Source-defined depletion branch before the channel-transport calculation.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum HiSim2DepletionRegion {
    /// Gate above the native accumulation threshold.
    Accumulation,
    /// Below the native depleted-film threshold (includes inversion).
    DepletionOrInversion,
    /// Intermediate fully depleted film branch.
    FullyDepleted,
}

/// Coupled electrostatic potentials in the original normalized voltage coordinates.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2DepletionPotentials {
    /// Surface potential in volts.
    pub surface: HiSim2DepletionDifferential,
    /// Film potential in volts.
    pub layer: HiSim2DepletionDifferential,
    /// Film/substrate junction potential in volts.
    pub junction: HiSim2DepletionDifferential,
}

/// Converged endpoint electrostatics.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2DepletionPoint {
    /// Potentials satisfying the coupled Poisson and charge-balance equations.
    pub poisson: HiSim2DepletionPotentials,
    /// Potentials after the native fully depleted film projection.
    pub projected: HiSim2DepletionPotentials,
    /// Native gate-region classification.
    pub region: HiSim2DepletionRegion,
    /// Whether the unconstrained junction depletion width exceeds film thickness.
    pub junction_fully_depleted: bool,
    /// Whether the exact neutral-surface continuation of the native guard is active.
    pub neutral_surface: bool,
    /// Surface sheet charge satisfying the unprojected Poisson balance, in C/m².
    pub surface_charge_c_m2: HiSim2DepletionDifferential,
}

/// Frozen depletion-film material coefficients, shared by both endpoints.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2DepletionEndpoint {
    beta: f64,
    built_in: f64,
    thickness: f64,
    film_density: f64,
    substrate_density: f64,
    bulk_charge: f64,
    log_carrier_ratio: f64,
}

#[derive(Clone, Copy)]
struct Bias<const N: usize> {
    body: D<N>,
    gate: D<N>,
    oxide: D<N>,
}

impl Bias<0> {
    fn constants<const N: usize>(self) -> Bias<N> {
        Bias {
            body: D::constant(self.body.value),
            gate: D::constant(self.gate.value),
            oxide: D::constant(self.oxide.value),
        }
    }
}

#[derive(Clone, Copy)]
struct SurfaceRoot {
    offset: f64,
    branch: SurfaceBranch,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum SurfaceBranch {
    Positive,
    Negative,
    Neutral,
}

// The native bounded-power smoothing is a soft ceiling. Near saturation the
// complement is evaluated using expm1/log1p, rather than subtracting two almost
// equal voltages or raising a very large ratio to a high power.
fn ceiling<const N: usize>(value: D<N>, delta: f64, power: f64) -> D<N> {
    if value.value <= -delta {
        return value;
    }
    let t = (value + delta) / delta;
    let exponent = 2. * power;
    if t.value < 1. {
        (t / (t.powf(exponent) + 1.).powf(exponent.recip()) - 1.) * delta
    } else {
        (t.powf(-exponent).ln_1p() / -exponent).exp_m1() * delta
    }
}

impl PreparedHiSim2Instance {
    /// Obtain the shared depletion endpoint law for CODEP occurrences.
    #[must_use = "enhancement devices require a distinct Poisson equation"]
    pub fn depletion_endpoint(&self) -> Option<HiSim2DepletionEndpoint> {
        let channel = self.channel();
        let mode = channel.depletion_mode?;
        Some(HiSim2DepletionEndpoint {
            beta: self.temperature().thermal_voltage_v.recip(),
            built_in: mode.potentials_v[1],
            thickness: mode.layer_thickness_m,
            film_density: ELECTRON_CHARGE * mode.doping_m3,
            substrate_density: ELECTRON_CHARGE * channel.doping.substrate_m3,
            bulk_charge: channel.electrostatics.bulk_charge[0],
            log_carrier_ratio: channel.electrostatics.bulk_charge[1].ln(),
        })
    }
}

impl HiSim2DepletionEndpoint {
    fn junction<const N: usize>(&self, body: D<N>, layer: D<N>) -> D<N> {
        let total = self.film_density + self.substrate_density;
        layer - (layer - (body - self.built_in)) * (self.substrate_density / total)
    }

    fn film_drop(&self) -> f64 {
        self.film_density * self.thickness * self.thickness / (2. * SILICON_PERMITTIVITY)
    }

    fn junction_drops<const N: usize>(&self, body: D<N>, layer: D<N>) -> [D<N>; 2] {
        // Use the two junction drops directly, avoiding cancellation when the
        // layer approaches the lower physical junction bound.
        let total = self.film_density + self.substrate_density;
        let drop = layer - (body - self.built_in);
        [
            drop * (self.substrate_density / total),
            drop * (self.film_density / total),
        ]
    }

    fn depletion_charge<const N: usize>(&self, film_drop: D<N>, substrate_drop: D<N>) -> D<N> {
        let film_width = (film_drop * (2. * SILICON_PERMITTIVITY / self.film_density)).sqrt();
        let film_width =
            ceiling(film_width - self.thickness, LAYER_WIDTH_SMOOTHING, 2.) + self.thickness;
        let substrate_width =
            (substrate_drop * (2. * SILICON_PERMITTIVITY / self.substrate_density)).sqrt();
        film_width * self.film_density - substrate_width * self.substrate_density
    }

    fn fixed_charge<const N: usize>(&self, body: D<N>, layer: D<N>) -> D<N> {
        let [film, substrate] = self.junction_drops(body, layer);
        self.depletion_charge(-ceiling(-film, LAYER_DROP_SMOOTHING, 2.), substrate)
    }

    fn sheet_charge<const N: usize>(
        &self,
        body: D<N>,
        layer: D<N>,
        offset: D<N>,
        branch: SurfaceBranch,
    ) -> D<N> {
        let chi = offset * self.beta;
        let base = chi.exp_m1() - chi + SURFACE_RADICAND_GUARD;
        if branch == SurfaceBranch::Negative {
            // exp(-beta*(surface-body)) * (1-exp(chi)) is the minority
            // carrier difference without subtraction of two exponentials.
            let minority = ((body - layer - offset) * self.beta + self.log_carrier_ratio).exp()
                * -chi.exp_m1();
            (base + minority).sqrt() * self.bulk_charge
        } else {
            base.sqrt() * -self.bulk_charge
        }
    }

    fn solve_surface(&self, bias: Bias<0>, layer: f64) -> Result<SurfaceRoot, ModelError> {
        let fixed = self.fixed_charge(bias.body, D::constant(layer)).value;
        let target = bias.gate.value - layer + fixed / bias.oxide.value;
        let guard = self.bulk_charge * SURFACE_RADICAND_GUARD.sqrt() / bias.oxide.value;
        // The additive source guard creates a small artificial jump in signed
        // surface charge at zero offset. Complete the graph at zero offset:
        // use the charge required by neutrality, rather than choosing a
        // discontinuous branch or inventing a root of a discontinuous residual.
        if target.abs() <= guard {
            return Ok(SurfaceRoot {
                offset: 0.,
                branch: SurfaceBranch::Neutral,
            });
        }
        let branch = if target > 0. {
            SurfaceBranch::Positive
        } else {
            SurfaceBranch::Negative
        };
        let offset = bracketed(target.min(0.), target.max(0.), |offset| {
            let d = D::coordinate(offset, 0);
            let q = self.sheet_charge(
                D::<1>::constant(bias.body.value),
                D::constant(layer),
                d,
                branch,
            );
            let f = -d + target + q / bias.oxide.value;
            Ok((f.value, f.gradient[0]))
        })?;
        Ok(SurfaceRoot { offset, branch })
    }

    fn residual<const N: usize>(
        &self,
        bias: Bias<N>,
        layer: D<N>,
        offset: D<N>,
        branch: SurfaceBranch,
    ) -> [D<N>; 2] {
        let surface = layer + offset;
        let junction = self.junction(bias.body, layer);
        let drop = self.film_drop();
        // Complete the square in the original Poisson geometry expression.
        let width_coordinate = offset + self.junction_drops(bias.body, layer)[0] + drop;
        let reference = junction + width_coordinate * width_coordinate / (4. * drop);
        let geometry = layer - ceiling(reference, LAYER_POTENTIAL_SMOOTHING, 4.);
        let charge_balance = if branch == SurfaceBranch::Neutral {
            offset
        } else {
            bias.gate - surface
                + (self.sheet_charge(bias.body, layer, offset, branch)
                    + self.fixed_charge(bias.body, layer))
                    / bias.oxide
        };
        [geometry, charge_balance]
    }

    fn solve_layer(&self, bias: Bias<0>) -> Result<(f64, SurfaceRoot), ModelError> {
        let layer = bracketed(bias.body.value - self.built_in, 0., |layer| {
            let surface = self.solve_surface(bias, layer)?;
            let [geometry, charge] = self.residual(
                bias.constants(),
                D::<2>::coordinate(layer, 0),
                D::coordinate(surface.offset, 1),
                surface.branch,
            );
            let slope = (-geometry.gradient[1]).mul_add(
                charge.gradient[0] / charge.gradient[1],
                geometry.gradient[0],
            );
            Ok((geometry.value, slope))
        })?;
        Ok((layer, self.solve_surface(bias, layer)?))
    }

    fn implicit_potentials(
        &self,
        bias: Bias<0>,
        layer: f64,
        surface: SurfaceRoot,
    ) -> Result<[D<3>; 2], ModelError> {
        let [a, b] = self.residual(
            Bias {
                body: D::<5>::coordinate(bias.body.value, 2),
                gate: D::coordinate(bias.gate.value, 3),
                oxide: D::coordinate(bias.oxide.value, 4),
            },
            D::coordinate(layer, 0),
            D::coordinate(surface.offset, 1),
            surface.branch,
        );
        let [a0, a1, ..] = a.gradient;
        let [b0, b1, ..] = b.gradient;
        let determinant = a0.mul_add(b1, -a1 * b0);
        if determinant == 0. || !determinant.is_finite() {
            return Err(ModelError::InvalidPhysicalParameter(
                "depletion endpoint Jacobian",
            ));
        }
        let l = D {
            value: layer,
            gradient: std::array::from_fn(|i| {
                a1.mul_add(b.gradient[i + 2], -b1 * a.gradient[i + 2]) / determinant
            }),
        };
        let d = D {
            value: surface.offset,
            gradient: std::array::from_fn(|i| {
                b0.mul_add(a.gradient[i + 2], -a0 * b.gradient[i + 2]) / determinant
            }),
        };
        Ok([l, d])
    }

    fn region(&self, bias: Bias<0>) -> (HiSim2DepletionRegion, bool) {
        let body = bias.body.value;
        let gate = bias.gate.value;
        let ratio = self.film_density / self.substrate_density;
        let width = ((self.built_in - body)
            * (2. * SILICON_PERMITTIVITY / self.film_density / (1. + ratio)))
            .sqrt();
        let fully_depleted = width > self.thickness;
        let threshold = if fully_depleted {
            // Region selection uses the unsmoothed junction drop, unlike
            // the coupled Poisson residual.
            let [film, substrate] = self.junction_drops(bias.body, D::constant(0.));
            -self.depletion_charge(film, substrate).value / bias.oxide.value
        } else {
            0.
        };
        let region = if gate > threshold {
            HiSim2DepletionRegion::Accumulation
        } else if fully_depleted
            && gate > self.film_drop().mul_add(1. + ratio, body - self.built_in)
        {
            HiSim2DepletionRegion::FullyDepleted
        } else {
            HiSim2DepletionRegion::DepletionOrInversion
        };
        (region, fully_depleted)
    }

    /// Solve the shared depletion endpoint equations and their implicit partials.
    ///
    /// # Errors
    /// Invalid physical coordinates, an unbracketed root or a singular Jacobian.
    pub fn evaluate(
        &self,
        input: HiSim2DepletionInput,
    ) -> Result<HiSim2DepletionPoint, ModelError> {
        let body = input.body_v - input.endpoint_v;
        let gate = input.gate_v - input.endpoint_v;
        let oxide = input.oxide_capacitance_f_m2;
        if !body.is_finite()
            || !gate.is_finite()
            || !oxide.is_finite()
            || oxide <= 0.
            || body >= self.built_in
        {
            return Err(ModelError::InvalidPhysicalParameter(
                "depletion endpoint coordinates",
            ));
        }
        let bias = Bias {
            body: D::<0>::constant(body),
            gate: D::constant(gate),
            oxide: D::constant(oxide),
        };
        let (layer, surface_root) = self.solve_layer(bias)?;
        let [layer, offset] = self.implicit_potentials(bias, layer, surface_root)?;
        let surface = layer + offset;
        let body = D::<3>::coordinate(body, 0);
        let (region, fully_depleted) = self.region(bias);
        let projected_layer = if fully_depleted
            && region != HiSim2DepletionRegion::DepletionOrInversion
            && offset.value < FULL_DEPLETION_PROJECTION
        {
            surface + ceiling(-offset, FULL_DEPLETION_PROJECTION, 2.)
        } else {
            layer
        };
        let charge = if surface_root.branch == SurfaceBranch::Neutral {
            (surface - D::<3>::coordinate(gate, 1)) * D::coordinate(oxide, 2)
                - self.fixed_charge(body, layer)
        } else {
            self.sheet_charge(body, layer, offset, surface_root.branch)
        };
        let potentials = |layer| HiSim2DepletionPotentials {
            surface: absolute(surface, input.endpoint_v),
            layer: absolute(layer, input.endpoint_v),
            junction: absolute(self.junction(body, layer), input.endpoint_v),
        };
        if ![layer, surface, projected_layer, charge]
            .into_iter()
            .all(D::finite)
        {
            return Err(ModelError::InvalidPhysicalParameter(
                "depletion endpoint result",
            ));
        }
        Ok(HiSim2DepletionPoint {
            poisson: potentials(layer),
            projected: potentials(projected_layer),
            region,
            junction_fully_depleted: fully_depleted,
            neutral_surface: surface_root.branch == SurfaceBranch::Neutral,
            surface_charge_c_m2: differential(charge, 0.),
        })
    }
}

fn differential(value: D<3>, translation: f64) -> HiSim2DepletionDifferential {
    let [body, gate, oxide] = value.gradient;
    HiSim2DepletionDifferential {
        value: value.value,
        partials: [body, gate, oxide, translation - body - gate],
    }
}

fn absolute(value: D<3>, endpoint: f64) -> HiSim2DepletionDifferential {
    let mut result = differential(value, 1.);
    result.value += endpoint;
    result
}
