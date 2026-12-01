//! Independent explicit resistor-network solution of coherent terminal noise.
use model_kernel_mixed_signal::ladder::{R2rLadder, TerminalNoise};

type TestResult = Result<(), Box<dyn std::error::Error>>;

#[derive(Clone, Copy)]
struct Resistor {
    p: usize,
    n: usize,
    conductance: f64,
    thermal: bool,
}

fn solve(mut matrix: Vec<Vec<f64>>, mut rhs: Vec<f64>) -> Vec<f64> {
    let count = rhs.len();
    // Row pivoting independently handles indefinite signed networks.
    for row in 0..count {
        let best = (row + 1..count).fold(row, |best, next| {
            if matrix[next][row].abs() > matrix[best][row].abs() {
                next
            } else {
                best
            }
        });
        matrix.swap(row, best);
        rhs.swap(row, best);
        let pivot = matrix[row][row];
        assert!(pivot != 0.);
        for next in row + 1..count {
            let factor = matrix[next][row] / pivot;
            for col in row + 1..count {
                matrix[next][col] = factor.mul_add(-matrix[row][col], matrix[next][col]);
            }
            rhs[next] = factor.mul_add(-rhs[row], rhs[next]);
        }
    }
    for row in (0..count).rev() {
        for col in row + 1..count {
            rhs[row] = matrix[row][col].mul_add(-rhs[col], rhs[row]);
        }
        rhs[row] /= matrix[row][row];
    }
    rhs
}

fn grounded_matrix(resistors: &[Resistor], internal: usize) -> Vec<Vec<f64>> {
    let mut matrix = vec![vec![0.; internal]; internal];
    for r in resistors {
        for (row, col) in [(r.p, r.n), (r.n, r.p)] {
            if row < internal {
                matrix[row][row] += r.conductance;
                if col < internal {
                    matrix[row][col] -= r.conductance;
                }
            }
        }
    }
    matrix
}

fn driven_network(width: usize, word: u64, high: bool, unit: f64) -> Vec<Resistor> {
    // The output is the final rung. A 2R branch runs from each rung to
    // its selected rail; the left termination is another unit R.
    let reference = width;
    let ret = width + 1;
    let mut resistors = vec![Resistor {
        p: 0,
        n: if high { reference } else { ret },
        conductance: unit,
        thermal: true,
    }];
    for bit in 0..width {
        let node = if bit + 1 == width { width + 2 } else { bit + 1 };
        resistors.extend([
            Resistor {
                p: node,
                n: bit,
                conductance: unit,
                thermal: true,
            },
            Resistor {
                p: node,
                n: if word & (1_u64 << bit) != 0 {
                    reference
                } else {
                    ret
                },
                conductance: 0.5 * unit,
                thermal: true,
            },
        ]);
    }
    resistors
}

fn terminal_solution(
    resistors: &[Resistor],
    internal: usize,
    terminals: [f64; 3],
) -> ([f64; 3], f64) {
    let mut rhs = vec![0.; internal];
    for r in resistors {
        for (row, col) in [(r.p, r.n), (r.n, r.p)] {
            if row < internal && col >= internal {
                rhs[row] = r.conductance.mul_add(terminals[col - internal], rhs[row]);
            }
        }
    }
    let mut voltages = solve(grounded_matrix(resistors, internal), rhs);
    voltages.extend(terminals);
    let mut currents = [0.; 3];
    let mut power = 0.;
    for r in resistors {
        let drop = voltages[r.p] - voltages[r.n];
        let current = r.conductance * drop;
        power = current.mul_add(drop, power);
        if r.p >= internal {
            currents[r.p - internal] += current;
        }
        if r.n >= internal {
            currents[r.n - internal] -= current;
        }
    }
    (currents, power)
}

fn disconnected_network(
    width: usize,
    high: bool,
    unit: f64,
    shunt: f64,
    isolation: f64,
) -> Vec<Resistor> {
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
    resistors
}

fn explicit_noise(
    width: usize,
    high: bool,
    unit: f64,
    shunt: f64,
    isolation: f64,
) -> TerminalNoise {
    let reference = width;
    let output = width + 2;
    let resistors = disconnected_network(width, high, unit, shunt, isolation);
    let matrix = grounded_matrix(&resistors, width);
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
                    source[row] = branch.conductance.mul_add(-voltage[col], source[row]);
                }
            }
        }
        let a = source[reference] * r.conductance.sqrt();
        let b = source[output] * r.conductance.sqrt();
        result.reference = a.mul_add(a, result.reference);
        result.output = b.mul_add(b, result.output);
        result.cross = a.mul_add(b, result.cross);
    }
    result
}

#[test]
fn disconnected_covariance_matches_independent_full_network() -> TestResult {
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
                )?;
                let expected = explicit_noise(
                    usize::try_from(width)?,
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
                    let tolerance = 2e-12_f64
                        .mul_add(reference.abs(), 128. * f64::EPSILON * resistance.recip());
                    assert!(
                        (value - reference).abs() <= tolerance,
                        "{width}, {high}, {resistance}, {shunt}: {value:.17e} != {reference:.17e}"
                    );
                }
            }
        }
    }
    Ok(())
}

/// For a width-one ladder with no off shunts the physical network is two
/// resistors in series. The thermal coefficient must be precisely the
/// equivalent conductance, even when one intermediate voltage ratio would
/// underflow or the conductance sum would overflow.
#[test]
fn series_noise_retains_extreme_conductance_ratios() -> TestResult {
    for (resistance, isolation, expected) in [
        (1e-300, 1e-300, 1e-300),
        (1e300, 1e300, 1e-300),
        (1e-308, 1e308, 5e307),
    ] {
        let (network, noise) =
            R2rLadder::disconnected_with_thermal_noise(1, true, resistance, 0., isolation)?;
        for coefficient in [
            network.reference_output,
            noise.reference,
            noise.output,
            -noise.cross,
        ] {
            assert!(
                (coefficient / expected - 1.).abs() <= 8. * f64::EPSILON,
                "{resistance:e}, {isolation:e}: {coefficient:e} != {expected:e}"
            );
        }
        assert_eq!(network.reference_return, 0.);
        assert_eq!(network.return_output, 0.);
    }
    Ok(())
}

/// A near-singular signed network has a finite residual that would be lost
/// if the star were normalized before cancellation or if x*y/sum had to
/// form an overflowing quotient first.
#[test]
fn signed_star_preserves_representable_cancellation_residual() -> TestResult {
    let resistance = -5e9_f64;
    let isolation = -0.5 * resistance.recip();
    let shunt = 1e-320;
    let network = R2rLadder::disconnected(2, true, resistance, shunt, isolation)?;
    let expected = -(isolation * isolation) / shunt;
    assert!((network.reference_output / expected - 1.).abs() <= 4. * f64::EPSILON);
    assert!((network.reference_return / -isolation - 1.).abs() <= 4. * f64::EPSILON);
    assert!((network.return_output / isolation - 1.).abs() <= 4. * f64::EPSILON);
    assert!(R2rLadder::disconnected(2, true, resistance, 0., isolation).is_err());
    assert!(
        R2rLadder::disconnected_with_thermal_noise(2, true, resistance, shunt, isolation).is_err()
    );
    Ok(())
}

#[test]
fn arbitrary_width_reduction_preserves_terminal_currents_and_power() -> TestResult {
    for width in [1_u32, 2, 5, 12, 31, 64] {
        let mask = u64::MAX >> (64 - width);
        for word in [0, 1, mask >> 1, mask, 0xdead_beef_cafe_babe & mask] {
            for high in [false, true] {
                for resistance in [-173_f64, 0.3, 1e9] {
                    let unit = resistance.recip();
                    let network = R2rLadder::reduce(word, width, high, resistance)?;
                    let width = usize::try_from(width)?;
                    let resistors = driven_network(width, word, high, unit);
                    for terminals in [[1.1, -0.5, 0.3], [-1., 2., 3.], [0.2, 0.2, 0.2]] {
                        let [reference, ret, output] = terminals;
                        let (currents, power) = terminal_solution(&resistors, width, terminals);
                        let ro = network.reference_output * (reference - output);
                        let so = network.return_output * (ret - output);
                        let rs = network.reference_return * (reference - ret);
                        let reduced = [ro + rs, so - rs, -ro - so];
                        let scale = unit.abs() * 64.;
                        for (actual, expected) in reduced.into_iter().zip(currents) {
                            assert!(
                                (actual - expected).abs() <= 32. * f64::EPSILON * scale,
                                "{width}, {word}, {high}, {resistance}: {actual:e} != {expected:e}"
                            );
                        }
                        let reduced_power = rs.mul_add(
                            reference - ret,
                            so.mul_add(ret - output, ro * (reference - output)),
                        );
                        assert!((reduced_power - power).abs() <= 128. * f64::EPSILON * scale);
                        assert!(
                            reduced.into_iter().sum::<f64>().abs() <= 32. * f64::EPSILON * scale
                        );
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn signed_finite_switches_are_deterministic_not_thermal() -> TestResult {
    // One internal node, terminated to reference with g=1. The active
    // isolation conductance is -0.25 and the output shunt is -0.125.
    let reduced = R2rLadder::disconnected(1, true, 1., -0.125, -0.25)?;
    assert!((reduced.reference_output - (-1. / 3.)).abs() <= f64::EPSILON);
    assert_eq!(reduced.reference_return, 0.);
    assert_eq!(reduced.return_output, -0.125);
    assert!(R2rLadder::disconnected_with_thermal_noise(1, true, 1., -0.125, -0.25).is_err());
    Ok(())
}

#[test]
fn signed_chain_eliminates_zero_scalar_pivots() -> TestResult {
    for width in [3_u32, 4, 5, 6, 8, 12] {
        for high in [false, true] {
            let ladder = R2rLadder::disconnected(width, high, -1., 1.5, 0.25)?;
            let width = usize::try_from(width)?;
            let resistors = disconnected_network(width, high, -1., 1.5, 0.25);
            for terminals in [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.], [1., -2., 4.]] {
                let [r, s, o] = terminals;
                let (currents, power) = terminal_solution(&resistors, width, terminals);
                let ro = ladder.reference_output * (r - o);
                let so = ladder.return_output * (s - o);
                let rs = ladder.reference_return * (r - s);
                for (actual, expected) in [ro + rs, so - rs, -ro - so].into_iter().zip(currents) {
                    assert!(
                        (actual - expected).abs() <= 1e-12,
                        "{width}, {high}: {actual} != {expected}"
                    );
                }
                assert!(
                    (rs.mul_add(r - s, so.mul_add(s - o, ro * (r - o))) - power).abs() <= 1e-11
                );
            }
        }
    }
    Ok(())
}
