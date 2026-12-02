//! Independent full-network output noise, including the coherent source.

use std::fmt::Write as _;

use super::{
    Artifact, Bsim4Kernel, Bsim4Revision, Case, Noise, REVISIONS, TestResult, close, complex_point,
    native_deck, native_sample, native_trace,
};

const SOURCE_NAMES: [&str; 14] = [
    "rd", "rs", "rg", "rbps", "rbpd", "rbpb", "rbsb", "rbdb", "id", "1overf", "igs", "igd", "igb",
    "corl",
];

fn solve(mut matrix: Vec<Vec<f64>>, mut rhs: Vec<f64>) -> TestResult<Vec<f64>> {
    let n = rhs.len();
    for column in 0..n {
        let pivot = (column..n)
            .max_by(|&a, &b| matrix[a][column].abs().total_cmp(&matrix[b][column].abs()))
            .ok_or("missing pivot")?;
        matrix.swap(column, pivot);
        rhs.swap(column, pivot);
        let diagonal = matrix[column][column];
        assert!(diagonal != 0. && diagonal.is_finite());
        for row in column + 1..n {
            let factor = matrix[row][column] / diagonal;
            for k in column + 1..n {
                matrix[row][k] = (-factor).mul_add(matrix[column][k], matrix[row][k]);
            }
            rhs[row] = (-factor).mul_add(rhs[column], rhs[row]);
        }
    }
    for row in (0..n).rev() {
        for column in row + 1..n {
            rhs[row] = (-matrix[row][column]).mul_add(rhs[column], rhs[row]);
        }
        rhs[row] /= matrix[row][row];
    }
    Ok(rhs)
}

// Output is the current through an ideal voltage source clamping an external
// terminal. Solve the transposed real-block admittance of the free nodes once
// for each output quadrature. This includes all body/gate/series interactions.
fn transfers(admittance: &[Vec<f64>; 2], width: usize, output: usize) -> TestResult<[Vec<f64>; 2]> {
    let hidden = width - 4;
    let matrix = (0..2 * hidden)
        .map(|column| {
            (0..2 * hidden)
                .map(|row| {
                    let entry = (4 + row % hidden) * width + 4 + column % hidden;
                    match (row >= hidden, column >= hidden) {
                        (false, true) => -admittance[1][entry],
                        (true, false) => admittance[1][entry],
                        _ => admittance[0][entry],
                    }
                })
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let mut result = [vec![0.; 2 * width], vec![0.; 2 * width]];
    for (quadrature, values) in result.iter_mut().enumerate() {
        values[quadrature * width + output] = 1.;
        let rhs = (0..2 * hidden)
            .map(|column| {
                let index = output * width + 4 + column % hidden;
                match (quadrature, column >= hidden) {
                    (0, false) | (1, true) => -admittance[0][index],
                    (0, true) => admittance[1][index],
                    _ => -admittance[1][index],
                }
            })
            .collect();
        let solution = solve(matrix.clone(), rhs)?;
        for (index, value) in solution.into_iter().enumerate() {
            values[index / hidden * width + 4 + index % hidden] = value;
        }
    }
    Ok(result)
}

fn project(noise: &Noise, transfer: &[Vec<f64>; 2], width: usize, name: &str) -> f64 {
    noise
        .sources
        .iter()
        .filter(|source| source.0 == name)
        .map(|(_, density, injections)| {
            let [re, im] = transfer.each_ref().map(|quadrature| {
                injections
                    .iter()
                    .map(|injection| {
                        quadrature[injection.row].mul_add(
                            injection.re,
                            quadrature[width + injection.row] * injection.im,
                        )
                    })
                    .sum::<f64>()
            });
            density * re.mul_add(re, im * im)
        })
        .sum()
}

fn deck(
    case: Case,
    artifact: &Artifact<Bsim4Kernel>,
    output: usize,
    names: &[&str],
) -> TestResult<String> {
    let original = native_deck(case, artifact, 0, 1e9)?;
    let (header, _) = original
        .split_once(".control\n")
        .ok_or("missing native control")?;
    let mut deck = header.to_owned();
    writeln!(deck, "hout out 0 v{} 1", ["d", "g", "s", "b"][output])?;
    deck.push_str(".control\nset num_threads=1\nset numdgt=17\nset sqrnoise\nset wr_singlescale\nnoise v(out) vd dec 1 1e7 1e10 1\nsetplot noise1\nwrdata trace.tsv onoise.m1");
    for name in names {
        write!(deck, " onoise.m1.{name}")?;
    }
    deck.push_str("\nquit\n.endc\n.end\n");
    Ok(deck)
}

fn check(case: Case, output: usize) -> TestResult<usize> {
    let (artifact, prepared) = case.compile()?;
    let observed = native_sample(case, &artifact, 0, 1e9)?;
    let width = observed.x.len();
    let names = &SOURCE_NAMES[..if case.revision == Bsim4Revision::V470 {
        14
    } else {
        13
    }];
    let trace = native_trace(&deck(case, &artifact, output, names)?, names.len() + 2, 4)?;
    let mut count = 0;
    for row in trace {
        let frequency = row[0];
        let admittance = complex_point(
            &artifact,
            &prepared,
            &observed.x,
            std::f64::consts::TAU * frequency,
        )?;
        let transfer = transfers(&admittance, width, output)?;
        let mut noise = Noise::default();
        artifact.evaluate_noise(&prepared, &observed.x, frequency, &mut noise)?;
        let mut total = 0.;
        for (name, &expected) in names.iter().zip(&row[2..]) {
            let actual = project(&noise, &transfer, width, name);
            close(
                &format!("{case:?} output={output} f={frequency:e} {name}"),
                actual,
                expected,
                2e-6,
                1e-40,
            );
            total += actual;
            count += 1;
        }
        close("total noise", total, row[1], 2e-6, 1e-40);
        count += 1;
    }
    Ok(count)
}

#[test]
#[ignore = "requires independent ngspice 47 on PATH"]
fn native_full_topology_noise_projection() -> TestResult {
    let mut count = 0;
    for revision in REVISIONS {
        for sign in [1., -1.] {
            for reverse in [false, true] {
                // V450's known nonphysical stored AC derivatives are not
                // a physical admittance oracle. Its clamped TNOIMOD=0
                // noise still has an independent projection witness.
                let modes = if revision == Bsim4Revision::V450 {
                    &[(0, 0, 0, 0)][..]
                } else if revision == Bsim4Revision::V464 {
                    &[(0, 0, 0, 0), (1, 1, 1, 1), (3, 2, 1, 0)][..]
                } else {
                    &[(0, 0, 0, 0), (1, 1, 1, 1), (3, 2, 1, 2)][..]
                };
                for &(gate, body, series, thermal) in modes {
                    let case = Case {
                        revision,
                        sign,
                        gate,
                        body,
                        series,
                        nqs: false,
                        ac_nqs: false,
                        thermal,
                        reverse,
                    };
                    for output in [0, 1] {
                        count += check(case, output)?;
                    }
                }
            }
        }
    }
    assert!(count > 3000);
    eprintln!("validated {count} native full-network noise components");
    Ok(())
}
