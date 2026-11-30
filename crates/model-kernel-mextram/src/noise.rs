//! Independent noise generators, including coherent RF and avalanche injection.
//! Physical spectrum follows definition §4.12. No fictitious noise node.

use model_kernel_api::{
    Error, Result,
    noise::{Injection, Sink, Source},
};

use crate::{Device, Layout, Node, ReverseGain, device::Physical};

use Node::{B, B1, B2, C, C1, C2, C3, C4, E, E1, S};

// The constants are those of the qualified reference revision.
const BOLTZMANN: f64 = 1.380_622_6e-23;
const TWO_Q: f64 = 2. * 1.602_191_8e-19;

struct Generator<'a> {
    layout: Layout,
    sink: &'a mut dyn Sink,
}

impl Generator<'_> {
    fn branch(&mut self, name: &str, nodes: [Node; 2], density: f64) -> Result<()> {
        let [Some(positive), Some(negative)] = nodes.map(|node| self.layout.node(node)) else {
            return Err(Error::Shape("504.12.1 noise terminal"));
        };
        if !density.is_finite() || density < 0. {
            return Err(Error::Domain(format!(
                "invalid 504.12.1 noise density {name}"
            )));
        }
        if positive == negative || density == 0. {
            return Ok(());
        }
        let injections = [
            Injection {
                row: positive,
                re: 1.,
                im: 0.,
            },
            Injection {
                row: negative,
                re: -1.,
                im: 0.,
            },
        ];
        self.sink.push(Source {
            name,
            density,
            injections: &injections,
        })
    }

    fn collector(&mut self, density: f64, multiplication: f64, phase: f64) -> Result<()> {
        if !density.is_finite() || density < 0. || !multiplication.is_finite() || !phase.is_finite()
        {
            return Err(Error::Domain("invalid 504.12.1 transfer noise".into()));
        }
        if density == 0. {
            return Ok(());
        }
        let row = |node| {
            self.layout
                .node(node)
                .ok_or(Error::Shape("504.12.1 intrinsic noise terminal"))
        };
        let injections = [
            Injection {
                row: row(C2)?,
                re: 1. + multiplication,
                im: 0.,
            },
            Injection {
                row: row(B2)?,
                re: -multiplication,
                im: phase,
            },
            Injection {
                row: row(E1)?,
                re: -1.,
                im: -phase,
            },
        ];
        self.sink.push(Source {
            name: "transfer",
            density,
            injections: &injections,
        })
    }
}

/// Partitioned flicker intensity for an extensive subpopulation. An absent
/// population contributes exactly zero, even for zero or negative exponents.
fn flicker(coefficient: f64, fraction: f64, current: f64, exponent: f64) -> f64 {
    if coefficient == 0. || fraction == 0. {
        0.
    } else {
        coefficient * fraction * (current.abs() / fraction).powf(exponent)
    }
}

impl Device {
    /// Enumerate the physical noise generators at a solved bias.
    ///
    /// # Errors
    /// Invalid frequency, constitutive state or sink rejection.
    pub fn noise(&self, coordinates: &[f64], frequency: f64, sink: &mut dyn Sink) -> Result<()> {
        if !frequency.is_finite() || frequency <= 0. {
            return Err(Error::Domain("invalid 504.12.1 noise frequency".into()));
        }
        let physical = self.physical(coordinates)?;
        let mut generator = Generator {
            layout: self.layout(),
            sink,
        };
        thermal_noise(&physical, &mut generator)?;
        self.transfer_noise(&physical, frequency, &mut generator)?;
        self.base_noise(&physical, frequency, &mut generator)
    }

    fn transfer_noise(
        &self,
        physical: &Physical<'_, f64>,
        frequency: f64,
        generator: &mut Generator<'_>,
    ) -> Result<()> {
        let temperature = physical.bias.temperature;
        let intrinsic = physical.intrinsic;
        let field = physical.high_field;
        let model = self.prepared().model();
        let transported = (intrinsic.forward_current + intrinsic.reverse_current)
            / intrinsic.normalized_current_charge;
        let multiplication = if model.avalanche_noise && transported > 0. {
            field.avalanche_current / transported
        } else {
            0.
        };
        let transit = if transported > 0. {
            (intrinsic.forward_base_charge + intrinsic.reverse_base_charge) / transported
        } else {
            let injection = 0.5_f64.mul_add(
                intrinsic.normalized_forward_density + intrinsic.normalized_reverse_density,
                1.,
            );
            temperature.storage.taub * intrinsic.normalized_base_charge / injection
                * intrinsic.normalized_current_charge
        };
        let fraction = match model.rf_noise {
            1 => model.charge.xqb,
            2 => model.noise.ftaun,
            _ => 0.,
        };
        // One generator with complex branch transfers preserves the
        // collector/base covariance without independent-source approximation.
        let phase = std::f64::consts::TAU * frequency * transit * fraction;
        generator.collector(TWO_Q * transported.abs(), multiplication, phase)?;
        if model.avalanche_noise {
            generator.branch(
                "ionization",
                [C2, B2],
                TWO_Q * field.avalanche_current * (1. + multiplication),
            )?;
        }
        Ok(())
    }

    fn base_noise(
        &self,
        physical: &Physical<'_, f64>,
        frequency: f64,
        generator: &mut Generator<'_>,
    ) -> Result<()> {
        let intrinsic = physical.intrinsic;
        let reverse = physical.reverse;
        let field = physical.high_field;
        let model = self.prepared().model();
        let noise = self.prepared().noise();
        let ideal = noise.kf / frequency;
        let nonideal = noise.kfn / frequency;
        let af = model.noise.af;
        let nonideal_exponent = af.mul_add(2. - model.base.mlf, 2. * (model.base.mlf - 1.));
        let bulk = intrinsic.bulk_base_current;
        let nonideal_base = intrinsic.nonideal_base_current;
        generator.branch(
            "bulk_base",
            [B2, E1],
            TWO_Q.mul_add(
                bulk.abs() + nonideal_base.abs() + field.tunneling_current.abs(),
                flicker(ideal, 1. - model.base.xibi, bulk, af),
            ) + flicker(nonideal, 1., nonideal_base, nonideal_exponent),
        )?;
        let sidewall = intrinsic.sidewall_base_current;
        generator.branch(
            "sidewall_base",
            [B1, E1],
            TWO_Q.mul_add(
                sidewall.abs(),
                flicker(ideal, model.base.xibi, sidewall, af),
            ),
        )?;
        let reverse_base = reverse.nonideal_base_current;
        generator.branch(
            "reverse_base",
            [B1, C4],
            TWO_Q.mul_add(reverse_base.abs(), flicker(ideal, 1., reverse_base, af)),
        )?;
        let exterior_fraction = if model.reverse_gain == ReverseGain::Basic {
            0.
        } else {
            model.base.xext
        };
        for (name, nodes, current, fraction) in [
            (
                "internal_extrinsic",
                [B1, C4],
                reverse.internal_base_current,
                1. - exterior_fraction,
            ),
            (
                "external_extrinsic",
                [B, C3],
                reverse.external_base_current,
                exterior_fraction,
            ),
        ] {
            generator.branch(
                name,
                nodes,
                TWO_Q.mul_add(current.abs(), flicker(ideal, fraction, current, af)),
            )?;
        }
        if generator.layout.node(S).is_some() {
            generator.branch(
                "internal_substrate",
                [B1, S],
                TWO_Q * reverse.internal_substrate_current.abs(),
            )?;
            generator.branch(
                "external_substrate",
                [B, S],
                TWO_Q * reverse.external_substrate_current.abs(),
            )?;
        }
        Ok(())
    }
}

fn thermal_noise(physical: &Physical<'_, f64>, generator: &mut Generator<'_>) -> Result<()> {
    let temperature = physical.bias.temperature;
    let intrinsic = physical.intrinsic;
    let common = 4. * BOLTZMANN * temperature.kelvin;
    let resistance = temperature.resistance;
    for (name, nodes, value) in [
        ("emitter_resistance", [E, E1], resistance.re),
        ("base_resistance", [B, B1], resistance.rbc),
        ("collector_resistance", [C, C3], resistance.rcc),
        ("outer_buried_resistance", [C3, C4], resistance.rcblx),
        ("inner_buried_resistance", [C4, C1], resistance.rcbli),
    ] {
        if value > 0. {
            generator.branch(name, nodes, common / value)?;
        }
    }
    let spreading = (physical.bias.voltage(B1, B2) / temperature.vt).exp();
    generator.branch(
        "base_spreading",
        [B1, B2],
        common / intrinsic.base_resistance * 4_f64.mul_add(spreading, 5.) / 3.,
    )?;
    Ok(())
}
