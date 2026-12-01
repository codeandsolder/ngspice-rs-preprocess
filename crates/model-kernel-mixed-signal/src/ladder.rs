//! Binary resistive ladder material and physical thermal covariance.
use super::require;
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
                && off_conductance >= 0.
                && isolation_conductance.is_finite()
                && isolation_conductance >= 0.,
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
        for _ in 1..width {
            visit(network.series_and_shunt(unit, off_conductance)?, unit);
        }
        visit(
            network.series_and_shunt(isolation_conductance, off_conductance)?,
            isolation_conductance,
        );
        Ok(network)
    }

    fn series_and_shunt(&mut self, series: f64, shunt: f64) -> Result<Elimination> {
        let a = self.reference_output;
        let b = self.return_output;
        // Normalize before summing to prevent avoidable intermediate
        // overflow with small resistances and large conductances.
        let scale = series.abs().max(a.abs()).max(b.abs());
        if scale == 0. {
            self.return_output = shunt;
            return Ok(Elimination::ZERO);
        }
        let denominator = series / scale + a / scale + b / scale;
        require(
            denominator.is_finite() && denominator != 0.,
            "singular disconnected R-2R stage",
        )?;
        let reference_ratio = (a / scale) / denominator;
        let series_ratio = (series / scale) / denominator;
        self.reference_return = reference_ratio.mul_add(b, self.reference_return);
        self.reference_output = a * series_ratio;
        self.return_output = b.mul_add(series_ratio, shunt);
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
        Ok(Elimination {
            reference: reference_ratio,
            transfer: series_ratio,
            internal: (a / scale + b / scale) / denominator,
        })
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
        let mut reference_voltage = 0.;
        let mut output_voltage = 1.;
        for (index, weights) in eliminations[..count].iter().enumerate().rev() {
            let series = if index + 1 == count {
                isolation_conductance
            } else {
                unit
            };
            if series != 0. {
                let root = series.sqrt();
                noise.accumulate(
                    reference_current / root,
                    root * weights.internal * output_voltage,
                );
            }
            reference_voltage = weights
                .transfer
                .mul_add(reference_voltage, weights.reference);
            output_voltage *= weights.transfer;
            if index != 0 {
                reference_current = off_conductance.mul_add(reference_voltage, reference_current);
            }
        }
        // The terminating resistor is the final thermal generator. It
        // connects to reference or return; reference excitation vanishes
        // identically if the termination is low.
        let root = unit.sqrt();
        noise.accumulate(reference_current / root, root * output_voltage);
        noise.validate()?;
        Ok((network, noise))
    }
}

#[derive(Clone, Copy)]
struct Elimination {
    reference: f64,
    transfer: f64,
    internal: f64,
}

impl Elimination {
    const ZERO: Self = Self {
        reference: 0.,
        transfer: 0.,
        internal: 0.,
    };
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
