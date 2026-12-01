//! Front, residual and back-channel mobility and intrinsic transport.

use super::super::temperature::ELECTRON_CHARGE;
use super::{
    Bias, D, HiSim2DepletionConduction,
    charge::Sheets,
    math::{floor, hypot, smooth_zero, symmetry_add},
};

const NATIVE_SMALL: f64 = 1e-50;
const NATIVE_VOLTAGE_GUARD: f64 = 10. * f64::EPSILON;
const M2_TO_CM2: f64 = 1e4;
const REFERENCE_SHEET_CM2: f64 = 1e11;
const M2_TO_CM: f64 = 100.;
const FRONT_FIELD_FLOOR: f64 = 0.2;

#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct Mobility {
    pub(super) coulomb: [f64; 2],
    pub(super) phonon: f64,
    pub(super) phonon_power: f64,
    pub(super) velocity: f64,
    pub(super) velocity_power: f64,
}

impl Mobility {
    fn universal<const N: usize>(&self, charge: D<N>, field: D<N>, roughness: D<N>) -> D<N> {
        let coulomb = charge
            * (self.coulomb[1] / (ELECTRON_CHARGE * M2_TO_CM2 * REFERENCE_SHEET_CM2))
            + self.coulomb[0];
        let scattering = field.powf(self.phonon_power) * self.phonon + roughness;
        coulomb / M2_TO_CM2 / (coulomb * scattering + 1.)
    }
    fn saturated<const N: usize>(&self, mobility: D<N>, ratio: D<N>) -> D<N> {
        let power = self.velocity_power;
        // Evaluate the saturation factor without a power overflow.
        if ratio.value <= 1. {
            mobility * (-ratio.powf(power).ln_1p() / power).exp()
        } else {
            mobility / ratio * (-(D::constant(1.) / ratio).powf(power).ln_1p() / power).exp()
        }
    }
}

#[derive(Clone, Copy)]
pub(super) struct Transport<const N: usize> {
    pub(super) drop: D<N>,
    pub(super) balance: D<N>,
    pub(super) mobility: [D<N>; 3],
    pub(super) currents: [D<N>; 3],
    pub(super) smoothed_drop: D<N>,
    pub(super) parasitic: D<N>,
    pub(super) total: D<N>,
    pub(super) corrected: D<N>,
}

impl HiSim2DepletionConduction {
    fn parallel<const N: usize>(
        &self,
        law: Mobility,
        charge: D<N>,
        divisor: D<N>,
        field: D<N>,
    ) -> (D<N>, D<N>) {
        let density = -charge;
        let universal = law.universal(density, density / divisor, D::constant(0.));
        let mobility = law.saturated(universal, universal * field / law.velocity + NATIVE_SMALL);
        (mobility, density * mobility * field * self.width)
    }

    fn parasitic<const N: usize>(&self, bias: &Bias<N>, drop: D<N>, front_mobility: D<N>) -> D<N> {
        let [ptl, pt4, gdl] = self.parasitic_coefficients;
        let pt = if ptl == 0. {
            D::constant(0.)
        } else {
            let sym = symmetry_add((bias.drain - drop) * 0.5, 0.01);
            let gate =
                smooth_zero(D::constant(1.1) - bias.source.surface - sym, 0.05) + NATIVE_SMALL;
            let correction = bias.drain_symmetry * self.parasitic_drain_power
                + 1.
                + bias.drain_symmetry * (bias.source.surface + sym - bias.body_symmetry) * pt4;
            gate.powf(self.parasitic_power) * correction * ptl
        };
        let extra = (pt + bias.drain_symmetry * gdl) * bias.oxide * self.material.beta;
        if extra.value > 0. {
            extra * drop * front_mobility * self.beta_width_length
        } else {
            D::constant(0.)
        }
    }

    pub(super) fn transport<const N: usize>(
        &self,
        bias: &Bias<N>,
        source: Sheets<N>,
        drain: Sheets<N>,
        parallel: [D<N>; 2],
    ) -> Transport<N> {
        let drop =
            (bias.drain_endpoint.surface - bias.source.surface + NATIVE_VOLTAGE_GUARD).max(0.);
        let drift = floor(
            -source.surface - drain.surface,
            0.,
            self.drift_smoothing,
            2.,
        );
        let balance = if drop.value > 0. {
            drift * drop * (self.material.beta * 0.5)
                + self.front_diffusion(bias.source, bias.drain_endpoint)
        } else {
            D::constant(0.)
        };
        let root = hypot(drop, D::constant(self.symmetry_root));
        let smoothed_drop = drop * drop / (root + self.symmetry_root);
        let divisor = smoothed_drop * self.inversion_length + 1.;
        let density = -source.front;
        let field = density * (self.inversion_field / M2_TO_CM) / divisor;
        let front = self.mobility[0];
        let universal = front.universal(
            density,
            field,
            field.powf(self.roughness_power) / self.roughness_scale,
        );
        let lateral = balance / (density + NATIVE_SMALL) / (self.material.beta * self.length);
        let normalized = hypot(
            universal * lateral / front.velocity,
            D::constant(FRONT_FIELD_FLOOR),
        );
        let front_mobility = front.saturated(universal, normalized);
        let front_current = balance * front_mobility * self.beta_width_length;
        let field = bias.resistive_drain / self.length;
        let (res_mobility, res_current) =
            self.parallel(self.mobility[1], parallel[0], divisor, field);
        let (back_mobility, back_current) =
            self.parallel(self.mobility[2], parallel[1], divisor, field);
        let parasitic = self.parasitic(bias, drop, front_mobility);
        let total = front_current + res_current + back_current + parasitic;
        let corrected = self.series_resistance.map_or(total, |rd| {
            series_corrected(total, bias.drain + NATIVE_SMALL, rd)
        });
        Transport {
            drop,
            balance,
            mobility: [front_mobility, res_mobility, back_mobility],
            currents: [front_current, res_current, back_current],
            smoothed_drop,
            parasitic,
            total,
            corrected,
        }
    }
}

// Differentiate the rational correction in factored form. Differentiating
// the quotient directly subtracts nearly equal terms as VDS approaches zero.
fn series_corrected<const N: usize>(total: D<N>, drive: D<N>, resistance: f64) -> D<N> {
    if resistance == 0. {
        return total;
    }
    let denominator = resistance.mul_add(total.value, drive.value);
    let drive_share = drive.value / denominator;
    let current_share = total.value / denominator;
    let di = drive_share * drive_share;
    let dv = resistance * current_share * current_share;
    D {
        value: total.value * drive_share,
        gradient: std::array::from_fn(|i| di.mul_add(total.gradient[i], dv * drive.gradient[i])),
    }
}
