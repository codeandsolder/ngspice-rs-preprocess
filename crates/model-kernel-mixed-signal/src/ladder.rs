//! Binary resistive ladder material and physical thermal covariance.
use super::{require, scaled};
use model_kernel_api::Result;

/// Exact three-terminal reduction of a terminated binary R-2R ladder.
///
/// Positive current flows from the first named terminal to the second.
/// The fields may be signed when the source explicitly selects negative R.
///
/// This reduction is independent of terminal voltages and uses only linear
/// network elimination. It does not create an ideal voltage source or
/// discard reference loading.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct R2rLadder {
    /// Conductance from analog reference to output.
    pub reference_output: f64,
    /// Conductance from analog return to output.
    pub return_output: f64,
    /// Conductance directly between reference and return.
    pub reference_return: f64,
}

impl R2rLadder {
    /// Reduce a binary ladder of the requested width. The least significant
    /// rung is eliminated first, so the recurrence retains small weights
    /// without subtracting two nearly equal aggregate conductances.
    /// # Errors
    /// Invalid width, out-of-range word or nonrepresentable unit resistance.
    pub fn reduce(word: u64, width: u32, high_termination: bool, resistance: f64) -> Result<Self> {
        require(
            (1..=64).contains(&width) && (width == 64 || word >> width == 0),
            "invalid R-2R word width",
        )?;
        let scale = resistance.recip();
        require(scale.is_finite() && scale != 0., "invalid R-2R resistance")?;
        let mut reference = f64::from(u8::from(high_termination));
        let mut return_path = f64::from(u8::from(!high_termination));
        let mut cross = 0.;
        // The previous reduced stage has total output conductance 1/R.
        // Eliminating it through the next series R contributes half of each
        // output coefficient and a nonnegative reference-return term.
        for bit in 0..width {
            let high = word & (1_u64 << bit) != 0;
            cross = f64::mul_add(reference * return_path, 0.5, cross);
            reference = f64::midpoint(reference, f64::from(u8::from(high)));
            return_path = f64::midpoint(return_path, f64::from(u8::from(!high)));
        }
        let scaled = |coefficient: f64| -> Result<f64> {
            let conductance = coefficient * scale;
            require(
                conductance.is_finite() && (coefficient == 0. || conductance != 0.),
                "unrepresentable R-2R conductance",
            )?;
            Ok(conductance)
        };
        Ok(Self {
            reference_output: scaled(reference)?,
            return_output: scaled(return_path)?,
            reference_return: scaled(cross)?,
        })
    }
    /// Reduce the unpowered ladder with finite off conductance. Each
    /// intermediate rung has a series unit resistor and a shunt to the
    /// analog return. The output is separated by a finite isolation switch,
    /// with a separate return shunt. The terminating resistor remains
    /// connected even when the data switches are open.
    ///
    /// The caller supplies the conductances of the off switches; their
    /// dependence on simulation policy belongs to source preparation.
    /// Signed finite switch conductances are allowed in deterministic
    /// execution when the reduction is nonsingular and representable.
    /// # Errors
    /// Invalid dimensions or nonrepresentable/singular network elimination.
    pub fn disconnected(
        width: u32,
        high_termination: bool,
        resistance: f64,
        off_conductance: f64,
        isolation_conductance: f64,
    ) -> Result<Self> {
        require((1..=64).contains(&width), "invalid R-2R width")?;
        let unit = resistance.recip();
        require(
            unit.is_finite()
                && unit != 0.
                && off_conductance.is_finite()
                && isolation_conductance.is_finite(),
            "invalid disconnected R-2R network",
        )?;
        Self::disconnected_network(
            width,
            high_termination,
            unit,
            off_conductance,
            isolation_conductance,
            |_, _| {},
        )
    }

    fn disconnected_network(
        width: u32,
        high_termination: bool,
        unit: f64,
        off_conductance: f64,
        isolation_conductance: f64,
        mut visit: impl FnMut(Elimination, f64),
    ) -> Result<Self> {
        let mut network = Self {
            reference_output: if high_termination { unit } else { 0. },
            return_output: if high_termination { 0. } else { unit },
            reference_return: 0.,
        };
        let mut stage = 1;
        while stage <= width {
            let series = if stage == width {
                isolation_conductance
            } else {
                unit
            };
            if let Some(weights) =
                Elimination::new(network.reference_output, network.return_output, series)?
            {
                network = network.eliminate_star(weights, off_conductance)?;
                visit(weights, series);
                stage += 1;
            } else {
                // A zero scalar pivot in a signed chain need not mean that
                // the internal matrix is singular. Its adjacent 2x2 block
                // has determinant -series² whenever series is nonzero.
                require(
                    stage < width && series != 0.,
                    "singular disconnected R-2R network",
                )?;
                let next = if stage + 1 == width {
                    isolation_conductance
                } else {
                    unit
                };
                network = network.eliminate_zero_pivot(series, next, off_conductance)?;
                // Passive thermal reductions cannot encounter this branch.
                stage += 2;
            }
        }
        Ok(network)
    }

    fn eliminate_star(self, weights: Elimination, shunt: f64) -> Result<Self> {
        let a = self.reference_output;
        let b = self.return_output;
        let reduced = if let Some(ratios) = weights.regular {
            Self {
                reference_return: b.mul_add(ratios.reference, self.reference_return),
                reference_output: a * ratios.series,
                return_output: b.mul_add(ratios.series, shunt),
            }
        } else {
            Self {
                reference_return: weights.product_add(a, b, self.reference_return),
                reference_output: weights.product_add(a, weights.series, 0.),
                return_output: weights.product_add(b, weights.series, shunt),
            }
        };
        reduced.validate_reduction()
    }

    fn eliminate_zero_pivot(self, series: f64, next: f64, shunt: f64) -> Result<Self> {
        // Eliminate two adjacent nodes using the inverse of
        // [0, -s; -s, s + t + r]. Its determinant is -s²; using the
        // identity a + b + s = 0 avoids forming that square or determinant.
        let a = self.reference_output;
        let b = self.return_output;
        let magnitude = series.abs();
        let sign = series.signum();
        let ab_over_s = scaled::ratio(&[a, b, sign], &[magnitude]);
        let ab_r_over_s2 = scaled::ratio(&[a, b, next], &[magnitude, magnitude]);
        let aa_t_over_s2 = scaled::ratio(&[a, a, shunt], &[magnitude, magnitude]);
        Self {
            reference_output: scaled::ratio(&[-a, next, sign], &[magnitude]),
            return_output: shunt - scaled::ratio(&[b, next, sign], &[magnitude]),
            reference_return: ((self.reference_return - ab_over_s) - ab_r_over_s2) + aa_t_over_s2,
        }
        .validate_reduction()
    }

    fn validate_reduction(self) -> Result<Self> {
        require(
            [
                self.reference_return,
                self.reference_output,
                self.return_output,
            ]
            .iter()
            .all(|v| v.is_finite()),
            "nonrepresentable disconnected R-2R stage",
        )?;
        Ok(self)
    }
    /// Equilibrium thermal covariance when every reduced conductance is
    /// dissipative at the same temperature. Multiply by 4*k*T for PSD.
    /// # Errors
    /// The network contains a negative or unrepresentable conductance.
    pub fn thermal_noise(self) -> Result<TerminalNoise> {
        require(
            [
                self.reference_output,
                self.return_output,
                self.reference_return,
            ]
            .iter()
            .all(|v| v.is_finite() && *v >= 0.),
            "thermal noise requires passive ladder conductances",
        )?;
        let noise = TerminalNoise {
            reference: self.reference_output + self.reference_return,
            output: self.reference_output + self.return_output,
            cross: -self.reference_output,
        };
        noise.validate()?;
        Ok(noise)
    }

    /// Reduce the disconnected network and its physical resistor noise.
    ///
    /// Off shunts are noiseless. The terminating, series and isolation
    /// resistors are thermal. This is not equivalent to adding thermal noise
    /// to every conductance of the final three-terminal network.
    /// # Errors
    /// Invalid or nonpassive resistor settings or nonrepresentable reduction.
    pub fn disconnected_with_thermal_noise(
        width: u32,
        high_termination: bool,
        resistance: f64,
        off_conductance: f64,
        isolation_conductance: f64,
    ) -> Result<(Self, TerminalNoise)> {
        require((1..=64).contains(&width), "invalid R-2R width")?;
        let unit = resistance.recip();
        require(
            unit.is_finite()
                && unit > 0.
                && off_conductance.is_finite()
                && off_conductance >= 0.
                && isolation_conductance.is_finite()
                && isolation_conductance >= 0.,
            "invalid passive disconnected ladder",
        )?;
        let mut eliminations = [Elimination::ZERO; 64];
        let mut count = 0;
        let network = Self::disconnected_network(
            width,
            high_termination,
            unit,
            off_conductance,
            isolation_conductance,
            |weights, _| {
                eliminations[count] = weights;
                count += 1;
            },
        )?;

        // Reciprocity gives the terminal noise injection of each physical
        // resistor from two unit terminal voltage excitations. Back-substitute
        // the positive output excitation and the reference excitation on
        // the eliminated chain. For the latter, propagate branch current
        // upstream by adding the shunt currents, not by subtracting nearly
        // equal internal voltages. This also makes a completely open ladder
        // exactly noiseless rather than leaving a rounding residual.
        let mut noise = TerminalNoise::ZERO;
        let mut reference_current = network.reference_output;
        let mut shunt_current = 0.;
        let unit_root = unit.sqrt();
        // Scale the output adjoint by sqrt(unit) before back-substitution.
        // An unweighted voltage ratio can underflow even if the actual
        // resistor-noise amplitude remains representable.
        let mut output_amplitude = unit_root;
        for (index, weights) in eliminations[..count].iter().enumerate().rev() {
            let at_isolation = index + 1 == count;
            let root = if at_isolation {
                isolation_conductance.sqrt()
            } else {
                unit_root
            };
            let adjoint = if at_isolation { root } else { output_amplitude };
            if let Some(ratios) = weights.regular {
                if root != 0. {
                    noise.accumulate(reference_current / root, ratios.internal * adjoint);
                }
                output_amplitude *= ratios.series;
                shunt_current = ratios
                    .series
                    .mul_add(shunt_current, ratios.reference * off_conductance);
            } else {
                if root != 0. {
                    noise.accumulate(reference_current / root, weights.internal_product(adjoint));
                }
                output_amplitude = weights.product_add(weights.series, output_amplitude, 0.);
                // Propagate shunt current directly instead of a potentially
                // underflowing reference voltage multiplied by the shunt.
                shunt_current = weights.product_add(
                    weights.series,
                    shunt_current,
                    weights.product_add(weights.reference, off_conductance, 0.),
                );
            }
            if index != 0 {
                reference_current += shunt_current;
            }
        }
        // The terminating resistor is the final thermal generator.
        noise.accumulate(reference_current / unit_root, output_amplitude);
        noise.validate()?;
        Ok((network, noise))
    }
}

/// Reusable transfer ratios in the ordinary representable domain.
#[derive(Clone, Copy)]
struct Ratios {
    reference: f64,
    series: f64,
    internal: f64,
}

/// A star elimination retains the actual arms, so products of transfer
/// ratios with current or noise scales need not form underflowing ratios
/// first. The denominator is scaled only if its actual sum overflows.
#[derive(Clone, Copy)]
struct Elimination {
    reference: f64,
    return_path: f64,
    series: f64,
    scale: f64,
    denominator: f64,
    regular: Option<Ratios>,
}

impl Elimination {
    const ZERO: Self = Self {
        reference: 0.,
        return_path: 0.,
        series: 0.,
        scale: 1.,
        denominator: 1.,
        regular: Some(Ratios {
            reference: 0.,
            series: 0.,
            internal: 0.,
        }),
    };

    fn new(reference: f64, return_path: f64, series: f64) -> Result<Option<Self>> {
        if reference == 0. && return_path == 0. && series == 0. {
            return Ok(Some(Self::ZERO));
        }
        // In the signed material domain, combine the largest opposing
        // arms before the small remaining arm. Dividing every arm by a
        // large scale first can erase a real nonzero cancellation residual.
        let mut arms = [reference, return_path, series];
        if arms.iter().any(|arm| *arm < 0.) {
            arms.sort_by(|a, b| b.abs().total_cmp(&a.abs()));
            if arms[0].is_sign_negative() == arms[1].is_sign_negative()
                && arms[0].is_sign_negative() != arms[2].is_sign_negative()
            {
                arms.swap(1, 2);
            }
        }
        let [first, second, third] = arms;
        let sum = (first + second) + third;
        let (scale, denominator) = if sum.is_finite() {
            (1., sum)
        } else {
            let scale = first.abs().max(second.abs()).max(third.abs());
            (scale, first / scale + second / scale + third / scale)
        };
        require(
            denominator.is_finite(),
            "nonrepresentable disconnected R-2R denominator",
        )?;
        if denominator == 0. {
            return Ok(None);
        }
        // Ordinary representable transfer ratios are reused by the forward
        // Schur reduction and reciprocal back-substitution. A subnormal or
        // overflowing ratio must instead be applied together with its scale.
        let regular = if scale == 1. {
            let ratios = Ratios {
                reference: reference / denominator,
                series: series / denominator,
                internal: (reference + return_path) / denominator,
            };
            ((reference == 0. || ratios.reference.is_normal())
                && (series == 0. || ratios.series.is_normal())
                && ((reference == 0. && return_path == 0.) || ratios.internal.is_normal()))
            .then_some(ratios)
        } else {
            None
        };
        Ok(Some(Self {
            reference,
            return_path,
            series,
            scale,
            denominator,
            regular,
        }))
    }

    /// x*y / sum + offset. Divide the larger factor first to retain small
    /// but representable Schur products; fuse the accumulation in the
    /// ordinary case. A near-singular signed star may require the other
    /// division order or a product-first expression to avoid overflow.
    fn product_add(self, x: f64, y: f64, offset: f64) -> f64 {
        if x == 0. || y == 0. {
            return offset;
        }
        let (small, large) = if x.abs() <= y.abs() { (x, y) } else { (y, x) };
        let ratio = (large / self.scale) / self.denominator;
        if ratio.is_finite() {
            return small.mul_add(ratio, offset);
        }
        let alternative = (small / self.scale) / self.denominator;
        if alternative.is_finite() {
            large.mul_add(alternative, offset)
        } else {
            ((small * large) / self.scale) / self.denominator + offset
        }
    }

    fn internal_product(self, amplitude: f64) -> f64 {
        self.product_add(
            self.reference,
            amplitude,
            self.product_add(self.return_path, amplitude, 0.),
        )
    }
}

/// Terminal current covariance per 4*k*T of physical resistor noise.
///
/// Coordinates are the analog reference and output entering currents;
/// the return current is the negative sum, retaining coherent KCL.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TerminalNoise {
    /// Reference current variance coefficient.
    pub reference: f64,
    /// Output current variance coefficient.
    pub output: f64,
    /// Reference/output covariance coefficient.
    pub cross: f64,
}

impl TerminalNoise {
    const ZERO: Self = Self {
        reference: 0.,
        output: 0.,
        cross: 0.,
    };

    fn accumulate(&mut self, reference: f64, output: f64) {
        self.reference = reference.mul_add(reference, self.reference);
        self.output = output.mul_add(output, self.output);
        // Both voltage excitations have nonnegative branch-drop magnitudes
        // but flow in opposite directions along the chain.
        self.cross = (-reference).mul_add(output, self.cross);
    }

    fn validate(self) -> Result<()> {
        require(
            self.reference.is_finite()
                && self.output.is_finite()
                && self.cross.is_finite()
                && self.reference >= 0.
                && self.output >= 0.,
            "unrepresentable ladder thermal covariance",
        )
    }
}
