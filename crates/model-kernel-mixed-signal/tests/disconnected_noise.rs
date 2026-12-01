//! Independent explicit resistor-network solution of coherent terminal noise.
use model_kernel_mixed_signal::ladder::{R2rLadder, TerminalNoise};

#[derive(Clone, Copy)]
struct Resistor {
    p: usize,
    n: usize,
    conductance: f64,
    thermal: bool,
}

fn solve(mut matrix: Vec<Vec<f64>>, mut rhs: Vec<f64>) -> Vec<f64> {
    let count = rhs.len();
    // Positive-definite grounded resistor networks need no pivot exchange.
    for row in 0..count {
        let pivot = matrix[row][row];
        assert!(pivot > 0.);
        for next in row + 1..count {
            let factor = matrix[next][row] / pivot;
            for col in row + 1..count {
                matrix[next][col] -= factor * matrix[row][col];
            }
            rhs[next] -= factor * rhs[row];
        }
    }
    for row in (0..count).rev() {
        for col in row + 1..count {
            rhs[row] -= matrix[row][col] * rhs[col];
        }
        rhs[row] /= matrix[row][row];
    }
    rhs
}

fn explicit_noise(
    width: usize,
    high: bool,
    unit: f64,
    shunt: f64,
    isolation: f64,
) -> TerminalNoise {
    let reference = width;
    let ret = width + 1;
    let output = width + 2;
    let mut resistors = vec![Resistor {
        p: 0,
        n: if high { reference } else { ret },
        conductance: unit,
        thermal: true,
    }];
    for node in 1..width {
        resistors.extend([
            Resistor {
                p: node,
                n: node - 1,
                conductance: unit,
                thermal: true,
            },
            Resistor {
                p: node,
                n: ret,
                conductance: shunt,
                thermal: false,
            },
        ]);
    }
    resistors.extend([
        Resistor {
            p: width - 1,
            n: output,
            conductance: isolation,
            thermal: true,
        },
        Resistor {
            p: output,
            n: ret,
            conductance: shunt,
            thermal: false,
        },
    ]);
    let mut matrix = vec![vec![0.; width]; width];
    for r in &resistors {
        for (row, col) in [(r.p, r.n), (r.n, r.p)] {
            if row < width {
                matrix[row][row] += r.conductance;
                if col < width {
                    matrix[row][col] -= r.conductance;
                }
            }
        }
    }
    let mut result = TerminalNoise {
        reference: 0.,
        output: 0.,
        cross: 0.,
    };
    for r in resistors.iter().filter(|r| r.thermal && r.conductance > 0.) {
        let mut source = vec![0.; width + 3];
        source[r.p] = 1.;
        source[r.n] = -1.;
        let voltage = solve(matrix.clone(), source[..width].iter().map(|v| -v).collect());
        for branch in &resistors {
            for (row, col) in [(branch.p, branch.n), (branch.n, branch.p)] {
                if row >= width && col < width {
                    source[row] -= branch.conductance * voltage[col];
                }
            }
        }
        let a = source[reference] * r.conductance.sqrt();
        let b = source[output] * r.conductance.sqrt();
        result.reference += a * a;
        result.output += b * b;
        result.cross += a * b;
    }
    result
}

#[test]
fn disconnected_covariance_matches_independent_full_network() {
    for width in [1, 2, 7, 12] {
        for high in [false, true] {
            for (resistance, shunt, isolation) in [
                (1000., 0., 0.),
                (1000., 1e-12, 1e-13),
                (137., 1e-5, 7e-6),
                (1000., 1e-3, 3e-4),
                (0.5, 0.2, 0.07),
            ] {
                let (_, actual) = R2rLadder::disconnected_with_thermal_noise(
                    width, high, resistance, shunt, isolation,
                )
                .unwrap();
                let expected = explicit_noise(
                    usize::try_from(width).unwrap(),
                    high,
                    resistance.recip(),
                    shunt,
                    isolation,
                );
                for (value, reference) in [
                    (actual.reference, expected.reference),
                    (actual.output, expected.output),
                    (actual.cross, expected.cross),
                ] {
                    // Dense independent voltage solution subtracts large
                    // currents at the reference. Tiny residuals below the
                    // rounding scale of the original conductance are not
                    // a meaningful relative-error denominator.
                    let tolerance =
                        128. * f64::EPSILON * resistance.recip() + 2e-12 * reference.abs();
                    assert!(
                        (value - reference).abs() <= tolerance,
                        "{width}, {high}, {resistance}, {shunt}: {value:.17e} != {reference:.17e}"
                    );
                }
            }
        }
    }
}
