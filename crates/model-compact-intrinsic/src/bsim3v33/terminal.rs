//! Conservative intrinsic terminal equations in physical D/G/S/B order.

use super::{Bias, ChargeEvaluation, DcEvaluation, Point, PreparedInstance, Result};
use model_kernel_api::taylor::arithmetic::Scalar;

/// Static currents, stored charges and their voltage Jacobians.
///
/// All values include instance multiplicity. Rows and columns use the physical
/// intrinsic drain, gate, source, bulk order, regardless of conduction mode.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct TerminalPoint<S = f64> {
    pub current: [S; 4],
    pub conductance: [[S; 4]; 4],
    pub storage: Option<TerminalStorage<S>>,
}

/// Terminal charge and its voltage derivatives, absent for unported storage.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct TerminalStorage<S = f64> {
    pub charge: [S; 4],
    pub capacitance: [[S; 4]; 4],
}

fn branch<S: Scalar>(
    rows: &mut [S; 4],
    matrix: &mut [[S; 4]; 4],
    a: usize,
    b: usize,
    value: S,
    gradient: [S; 4],
) {
    rows[a] = rows[a] + value;
    rows[b] = rows[b] - value;
    for (column, derivative) in gradient.into_iter().enumerate() {
        matrix[a][column] = matrix[a][column] + derivative;
        matrix[b][column] = matrix[b][column] - derivative;
    }
}

fn oriented_gradient<S: Scalar>([high, low]: [usize; 2], drain: S, gate: S, bulk: S) -> [S; 4] {
    let mut result = [S::constant(0.); 4];
    result[high] = drain;
    result[1] = gate;
    result[3] = bulk;
    result[low] = -(drain + gate + bulk);
    result
}

fn terminal_bias<S: Scalar>([drain, gate, source, bulk]: [S; 4], sign: f64) -> Bias<S> {
    Bias {
        vds: (drain - source).scale(sign),
        vgs: (gate - source).scale(sign),
        vbs: (bulk - source).scale(sign),
    }
}

/// Redistribute channel, substrate and junction currents conservatively in
/// physical terminal order. Both scalar and Taylor evaluation use this map.
fn assemble_current<S: Scalar>(d: &DcEvaluation<S>, sign: f64, m: f64) -> TerminalPoint<S> {
    let [high, low] = if d.mode >= 0 { [0, 2] } else { [2, 0] };
    let mut result = TerminalPoint {
        current: [S::constant(0.); 4],
        conductance: [[S::constant(0.); 4]; 4],
        storage: None,
    };
    for (end, current, derivative) in [
        (low, d.ids, [d.gds, d.gm, d.gmbs]),
        (3, d.isub, [d.gbds, d.gbgs, d.gbbs]),
    ] {
        branch(
            &mut result.current,
            &mut result.conductance,
            high,
            end,
            current.scale(sign * m),
            oriented_gradient([high, low], derivative[0], derivative[1], derivative[2])
                .map(|v| v.scale(m)),
        );
    }
    for (terminal, current, conductance) in [(0, d.cbd, d.gbd), (2, d.cbs, d.gbs)] {
        let mut gradient = [S::constant(0.); 4];
        gradient[3] = conductance.scale(m);
        gradient[terminal] = -gradient[3];
        branch(
            &mut result.current,
            &mut result.conductance,
            3,
            terminal,
            current.scale(sign * m),
            gradient,
        );
    }
    result
}

impl PreparedInstance {
    /// Assemble the complete intrinsic terminal residual and charge.
    ///
    /// Coordinates are physical volts, not polarity-normalized. Series
    /// resistance branches are external to these four intrinsic terminals.
    ///
    /// # Errors
    /// Nonphysical inputs, unsupported constitutive mode or nonfinite result.
    pub fn terminal_point(&self, voltage: [f64; 4], gmin: f64) -> Result<TerminalPoint> {
        self.terminal_point_observed(voltage, gmin)
            .map(|(terminal, _)| terminal)
    }

    /// Assemble the terminal residual and return the very same native DC and
    /// charge sample (before multiplicity and terminal redistribution).
    ///
    /// # Errors
    /// Nonphysical inputs, unsupported constitutive mode or nonfinite result.
    pub fn terminal_point_observed(
        &self,
        voltage: [f64; 4],
        gmin: f64,
    ) -> Result<(TerminalPoint, Point)> {
        let sign = f64::from(self.setup().polarity);
        let m = self.setup().multiplier;
        let bias = terminal_bias(voltage, sign);
        let point = self.evaluate(bias, gmin)?;
        let d = &point.dc;
        let [high, low] = if d.mode >= 0 { [0, 2] } else { [2, 0] };
        let mut result = assemble_current(d, sign, m);
        result.storage = point.charge.as_ref().map(|charge| {
            terminal_storage(charge, d.mode, bias.vgs - bias.vbs, sign, m, [high, low])
        });
        if result
            .current
            .iter()
            .chain(result.conductance.iter().flatten())
            .any(|x| !x.is_finite())
            || result.storage.as_ref().is_some_and(|storage| {
                storage
                    .charge
                    .iter()
                    .chain(storage.capacitance.iter().flatten())
                    .any(|x| !x.is_finite())
            })
        {
            return Err(super::Error::Domain(
                "nonfinite physical terminal residual or Jacobian".into(),
            ));
        }
        Ok((result, point))
    }
}

fn terminal_storage(
    c: &ChargeEvaluation,
    mode: i8,
    vgb: f64,
    sign: f64,
    m: f64,
    [high, low]: [usize; 2],
) -> TerminalStorage {
    let overlap = c.with_overlap(mode, vgb);
    let mut result = TerminalStorage {
        charge: [
            overlap.qd,
            overlap.qg,
            -(overlap.qd + overlap.qg + overlap.qb),
            overlap.qb,
        ]
        .map(|q| sign * m * q),
        capacitance: [[0.; 4]; 4],
    };
    // Native channel derivatives are oriented to the conducting drain;
    // derive the fourth column and fourth row from conservation, then
    // permute the two channel terminals together for reverse mode.
    for (row, gate, drain, source) in [
        (1, c.cggb, c.cgdb, c.cgsb),
        (high, c.cdgb, c.cddb, c.cdsb),
        (3, c.cbgb, c.cbdb, c.cbsb),
    ] {
        let mut gradient = [0.; 4];
        gradient[1] = m * gate;
        gradient[high] = m * drain;
        gradient[low] = m * source;
        gradient[3] = -(gradient[1] + gradient[high] + gradient[low]);
        result.capacitance[row] = gradient;
    }
    for column in 0..4 {
        result.capacitance[low][column] = -(result.capacitance[high][column]
            + result.capacitance[1][column]
            + result.capacitance[3][column]);
    }
    for (a, b, capacitance) in [
        (1, 0, c.cgdo),
        (1, 2, c.cgso),
        (1, 3, c.cgbo),
        (3, 0, c.capbd),
        (3, 2, c.capbs),
    ] {
        let derivative = m * capacitance;
        result.capacitance[a][a] += derivative;
        result.capacitance[b][b] += derivative;
        result.capacitance[a][b] -= derivative;
        result.capacitance[b][a] -= derivative;
    }
    result
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        BoundParameters, ModelVariant, MosPolarity, ParameterScope,
        ParameterValue::{Integer, Real},
        bsim3v33::{ModelDefaults, ModelSetup, SelectedVersion, bind_instance},
    };
    use model_kernel_api::taylor::{GuardRecorder, GuardTrace, arithmetic::Series};

    const ORDER: usize = 12;
    const GMIN: f64 = 1e-12;
    type TestResult = std::result::Result<(), Box<dyn std::error::Error>>;

    fn sample(germ: Series, time: f64) -> f64 {
        (0..=germ.order())
            .rev()
            .fold(0., |sum: f64, n| sum.mul_add(time, germ.coefficient(n)))
    }

    fn germ(base: f64, rate: f64) -> model_kernel_api::Result<Series> {
        let mut coefficients = [0.; ORDER + 1];
        coefficients[..3].copy_from_slice(&[base, rate, -0.05 * rate]);
        Series::from_coefficients(coefficients)
    }

    #[track_caller]
    fn close(actual: f64, expected: f64, scale: f64, relative: f64, context: &str) {
        let tolerance =
            relative * actual.abs().max(expected.abs()) + 128. * f64::EPSILON * scale + 1e-21;
        assert!(
            actual.is_finite() && expected.is_finite() && (actual - expected).abs() <= tolerance,
            "{context}: {actual:.17e} != {expected:.17e}; tolerance {tolerance:.3e}"
        );
    }

    fn scalar_current(instance: &PreparedInstance, voltage: [f64; 4]) -> Result<TerminalPoint> {
        let sign = f64::from(instance.setup().polarity);
        let (dc, _) = instance.evaluate_dc::<f64, false>(
            terminal_bias(voltage, sign),
            GMIN,
            &mut GuardRecorder::disabled(),
        )?;
        Ok(assemble_current(&dc, sign, instance.setup().multiplier))
    }

    #[test]
    fn physical_dc_terminal_series_follow_native_current_and_independent_local_derivatives()
    -> TestResult {
        let parameters: &[&[(&str, f64)]] = &[
            &[],
            &[
                ("rdsw", 200.),
                ("prwg", 0.8),
                ("prwb", 0.3),
                ("dwg", 1e-8),
                ("dwb", 2e-8),
                ("a1", 0.1),
                ("a2", 0.8),
                ("alpha0", 1e-8),
                ("alpha1", 0.01),
                ("beta0", 0.1),
                ("pdiblcb", 0.8),
                ("pvag", -4.),
                ("pscbe1", 1e6),
                ("pscbe2", 1e-4),
                ("eta0", 0.1),
                ("etab", 0.01),
                ("cdscd", 0.001),
                ("ngate", 1e20),
            ],
            &[
                ("rdsw", 150.),
                ("prwg", -1.),
                ("a1", -0.1),
                ("a2", 0.8),
                ("alpha0", 2e-8),
                ("beta0", 0.05),
                ("pdiblcb", -0.2),
                ("pvag", 0.3),
                ("pscbe1", 1e7),
                ("pscbe2", 1e-4),
                ("eta0", 0.02),
                ("etab", 0.01),
                ("cdscd", 0.001),
            ],
            &[
                ("delta", 0.),
                ("rdsw", 0.),
                ("a1", 0.),
                ("a2", 1.),
                ("alpha0", 1e-8),
                ("beta0", 0.1),
            ],
            &[
                ("delta", 0.),
                ("rdsw", 150.),
                ("a1", 0.05),
                ("a2", 0.9),
                ("alpha0", 1e-8),
                ("beta0", 0.1),
                ("eta0", 0.03),
                ("cdscd", 0.001),
            ],
        ];
        let mut coverage = [[false; 2]; 7];
        let mut checked_partials = 0;
        for (case, params) in parameters.iter().enumerate() {
            for polarity in [MosPolarity::Nmos, MosPolarity::Pmos] {
                let sign = if polarity == MosPolarity::Nmos {
                    1.
                } else {
                    -1.
                };
                for mobmod in 1..=3 {
                    let source = BoundParameters::bind(
                        ModelVariant::Bsim3V33,
                        ParameterScope::Model,
                        params
                            .iter()
                            .map(|&(n, v)| (n, Real(v)))
                            .chain([("mobmod", Integer(mobmod))]),
                    )?;
                    let mut setup = ModelSetup::new(
                        ModelDefaults::prepare(
                            &source,
                            polarity,
                            300.15,
                            SelectedVersion::select(None)?,
                        )?,
                        350.,
                    )?;
                    let instance = setup.prepare_instance(&bind_instance([
                        ("l", Real(0.7e-6)),
                        ("w", Real(3e-6)),
                        ("m", Real(3.)),
                        ("ad", Real(1e-12)),
                        ("as", Real(2e-12)),
                        ("pd", Real(3e-6)),
                        ("ps", Real(4e-6)),
                    ])?)?;
                    for (drain, gate, body) in [
                        (-1.6, 1.7, -1.8),
                        (-0.02, 0.3, -0.2),
                        (0., 0.9, -0.2),
                        (0.02, 0.2, -0.1),
                        (0.05, 1.8, 0.1),
                        (0.6, 0.8, -0.5),
                        (1.6, 1.8, -1.8),
                        (3., 3., -0.2),
                        (0.001, 5., -0.2),
                    ] {
                        let voltage = [drain, gate, 0., f64::min(drain, 0.) + body]
                            .map(|v| sign.mul_add(v, 0.2));
                        for rates in [
                            [0.04, 0., 0., 0.],
                            [0., 0.04, 0., 0.],
                            [0., 0., 0.04, 0.],
                            [0., 0., 0., 0.04],
                            [0.03, -0.04, 0.01, 0.02],
                        ] {
                            let v = [
                                germ(voltage[0], rates[0])?,
                                germ(voltage[1], rates[1])?,
                                germ(voltage[2], rates[2])?,
                                germ(voltage[3], rates[3])?,
                            ];
                            let mut trace = GuardTrace::default();
                            let (dc, _) = instance.evaluate_dc::<Series, true>(
                                terminal_bias(v, sign),
                                GMIN,
                                &mut GuardRecorder::new(&mut trace),
                            )?;
                            let p = assemble_current(&dc, sign, instance.setup().multiplier);
                            let context = format!(
                                "case={case} {polarity:?} MOBMOD={mobmod} v={voltage:?} rates={rates:?}"
                            );
                            for guard in trace.records() {
                                if (18..=24).contains(&guard.site) {
                                    coverage[usize::from(guard.site - 18)]
                                        [usize::from(guard.selected)] = true;
                                }
                            }
                            for (n, degree) in (1_u32..).take(ORDER).enumerate() {
                                for row in 0..4 {
                                    let mut expected = 0.;
                                    let mut scale = 0.;
                                    for (derivative, input) in p.conductance[row].iter().zip(v) {
                                        for (k, factor) in (1_u32..=degree).rev().enumerate() {
                                            let term = derivative.coefficient(k)
                                                * f64::from(factor)
                                                * input.coefficient(n - k + 1);
                                            expected += term;
                                            scale += term.abs();
                                        }
                                    }
                                    close(
                                        f64::from(degree) * p.current[row].coefficient(n + 1),
                                        expected,
                                        scale,
                                        2e-9,
                                        &format!("chain {context} row={row} order={degree}"),
                                    );
                                }
                            }
                            for n in 0..=ORDER {
                                let rows = p.current.map(|i| i.coefficient(n));
                                close(
                                    rows.iter().sum(),
                                    0.,
                                    rows.iter().map(|x| x.abs()).sum(),
                                    0.,
                                    &format!("KCL {context} order={n}"),
                                );
                                for i in 0..4 {
                                    let row = p.conductance[i].map(|x| x.coefficient(n));
                                    let column =
                                        p.conductance.each_ref().map(|r| r[i].coefficient(n));
                                    for values in [row, column] {
                                        close(
                                            values.iter().sum(),
                                            0.,
                                            values.iter().map(|x| x.abs()).sum(),
                                            0.,
                                            &format!("Jacobian conservation {context} order={n}"),
                                        );
                                    }
                                }
                            }
                            let time = 0.001;
                            let volt = v.map(|x| sample(x, time));
                            let scalar = scalar_current(&instance, volt)?;
                            for row in 0..4 {
                                close(
                                    sample(p.current[row], time),
                                    scalar.current[row],
                                    scalar.current[row].abs(),
                                    2e-10,
                                    &format!("current sample {context} row={row}"),
                                );
                            }
                            // Away from branch boundaries, finite differences of
                            // independently evaluated scalar residuals verify
                            // each local physical partial (not the C stamp).
                            for column in 0..4 {
                                let mut plus = volt;
                                let mut minus = volt;
                                let h = 1e-6;
                                plus[column] += h;
                                minus[column] -= h;
                                let mut plus_trace = GuardTrace::default();
                                let mut minus_trace = GuardTrace::default();
                                instance.evaluate_dc::<f64, true>(
                                    terminal_bias(plus, sign),
                                    GMIN,
                                    &mut GuardRecorder::new(&mut plus_trace),
                                )?;
                                instance.evaluate_dc::<f64, true>(
                                    terminal_bias(minus, sign),
                                    GMIN,
                                    &mut GuardRecorder::new(&mut minus_trace),
                                )?;
                                let signature = |trace: &GuardTrace| {
                                    trace
                                        .records()
                                        .iter()
                                        .map(|guard| (guard.site, guard.selected))
                                        .collect::<Vec<_>>()
                                };
                                if signature(&plus_trace) != signature(&trace)
                                    || signature(&minus_trace) != signature(&trace)
                                {
                                    continue;
                                }
                                let plus = scalar_current(&instance, plus)?;
                                let minus = scalar_current(&instance, minus)?;
                                for row in 0..4 {
                                    let expected =
                                        (plus.current[row] - minus.current[row]) / (2. * h);
                                    let scale = (plus.current[row].abs()
                                        + minus.current[row].abs())
                                        / (2. * h);
                                    close(
                                        sample(p.conductance[row][column], time),
                                        expected,
                                        scale,
                                        3e-5,
                                        &format!("independent G {context} [{row},{column}]"),
                                    );
                                    checked_partials += 1;
                                }
                            }
                        }
                    }
                }
            }
        }
        eprintln!("checked {checked_partials} independent partials");
        assert!(
            checked_partials > 15_000,
            "only {checked_partials} independent partials checked"
        );
        for (i, covered) in coverage.iter().enumerate() {
            assert_eq!(
                *covered,
                [true, true],
                "DC guard site {} missing a branch",
                i + 18
            );
        }
        Ok(())
    }
}
