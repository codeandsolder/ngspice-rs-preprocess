use model_compact_intrinsic::{
    Bsim4Bias, Bsim4InstanceDefaults, Bsim4ModelDefaults, Bsim4Revision, ParameterValue,
    PreparedBsim4NativeOccurrence,
};
use model_kernel_api::taylor::arithmetic::Series;

type TestResult<T = ()> = Result<T, Box<dyn std::error::Error>>;

const REVISIONS: [Bsim4Revision; 3] = [
    Bsim4Revision::V450,
    Bsim4Revision::V464,
    Bsim4Revision::V470,
];

fn close(label: &str, actual: f64, expected: f64, relative: f64, absolute: f64) {
    assert!(
        actual.is_finite()
            && expected.is_finite()
            && (actual - expected).abs()
                <= relative.mul_add(actual.abs().max(expected.abs()), absolute),
        "{label}: {actual:.17e} != {expected:.17e}",
    );
}

#[derive(Clone, Copy)]
struct Case {
    revision: Bsim4Revision,
    sign: f64,
    temperature: f64,
    squares: [f64; 2],
}

impl Case {
    fn prepare(self, rds: i32) -> TestResult<PreparedBsim4NativeOccurrence> {
        use ParameterValue::{Flag, Integer, Real};
        let model = Bsim4ModelDefaults::prepare(
            self.revision,
            [
                (if self.sign > 0. { "nmos" } else { "pmos" }, Flag(true)),
                ("rdsmod", Integer(rds)),
                ("rsh", Real(25.)),
                ("rdw", Real(140.)),
                ("rsw", Real(60.)),
                ("rdwmin", Real(20.)),
                ("rswmin", Real(10.)),
                ("prt", Real(12.)),
                ("prwg", Real(0.7)),
                ("prwb", Real(0.4)),
                ("lprwg", Real(0.03)),
                ("ngate", Real(4e19)),
            ],
            300.15,
        )?;
        let instance = Bsim4InstanceDefaults::prepare(
            &model,
            [
                ("l", Real(0.7e-6)),
                ("w", Real(6e-6)),
                ("nf", Real(3.)),
                ("m", Real(2.)),
                ("nrd", Real(self.squares[0])),
                ("nrs", Real(self.squares[1])),
            ],
            1.,
        )?;
        model
            .prepare_native_occurrences(&[instance], self.temperature, false)?
            .pop()
            .ok_or_else(|| "missing prepared occurrence".into())
    }
}

const fn bias(values: [f64; 3]) -> Bsim4Bias<f64> {
    let [gate, drain, bulk] = values;
    Bsim4Bias { gate, drain, bulk }
}

#[test]
fn series_germs_preserve_original_terminal_identity() -> TestResult {
    for revision in REVISIONS {
        let case = Case {
            revision,
            sign: 1.,
            temperature: 330.15,
            squares: [2., 1.],
        };
        let prepared = case.prepare(1)?;
        for center in [[-0.3, 0.7, -0.5], [1.4, 0.8, -0.4], [1.4, -0.7, -0.5]] {
            let slope = [0.2, -0.3, 0.4];
            let drops = [0.08, -0.05];
            let drop_slope = [-0.05, 0.03];
            let germ = |i| Series::from_coefficients([center[i], slope[i], 0.]);
            let points = prepared.series().evaluate(
                Bsim4Bias {
                    gate: germ(0)?,
                    drain: germ(1)?,
                    bulk: germ(2)?,
                },
                [
                    Series::from_coefficients([drops[0], drop_slope[0], 0.])?,
                    Series::from_coefficients([drops[1], drop_slope[1], 0.])?,
                ],
            )?;
            let at = |t: f64| {
                prepared.series().evaluate(
                    bias(std::array::from_fn(|i| slope[i].mul_add(t, center[i]))),
                    std::array::from_fn(|i| drop_slope[i].mul_add(t, drops[i])),
                )
            };
            let step = 1e-3;
            let samples = [
                at(-2. * step)?,
                at(-step)?,
                at(0.)?,
                at(step)?,
                at(2. * step)?,
            ];
            for (index, point) in points.into_iter().enumerate() {
                let p = point.ok_or("missing series branch")?;
                let [minus2, minus1, zero, plus1, plus2] =
                    samples.map(|row| row[index].map_or(f64::NAN, |v| v.current_a));
                close("center", p.current_a.coefficient(0), zero, 2e-13, 1e-16);
                let first = 8.0f64.mul_add(plus1 - minus1, minus2 - plus2) / (12. * step);
                let second = 16.0f64.mul_add(
                    (minus1 - zero) + (plus1 - zero),
                    -((minus2 - zero) + (plus2 - zero)),
                ) / (24. * step * step);
                close("first germ", p.current_a.coefficient(1), first, 2e-8, 1e-12);
                close(
                    "second germ",
                    p.current_a.coefficient(2),
                    second,
                    2e-6,
                    1e-10,
                );
            }
        }
        let fixed = case.prepare(0)?;
        let points = fixed.series().evaluate(bias([1., -0.4, 0.]), [0.1, -0.2])?;
        close(
            "fixed drain",
            points[0].ok_or("drain")?.current_a,
            0.1 / 50.,
            1e-14,
            0.,
        );
        close(
            "fixed source",
            points[1].ok_or("source")?.current_a,
            -0.2 / 25.,
            1e-14,
            0.,
        );
        let alias = Case {
            squares: [0., 1.],
            ..case
        }
        .prepare(0)?;
        assert!(alias.series().evaluate(bias([1., 0.4, 0.]), [0., 0.])?[0].is_none());
    }
    Ok(())
}

#[derive(Clone, Copy)]
struct Sample {
    bias: [f64; 3],
    drops: [f64; 2],
    currents: [f64; 2],
}

fn observe(case: Case, external: [f64; 3]) -> TestResult<Sample> {
    let [gate, drain, bulk] = external.map(|v| case.sign * v);
    let [nrd, nrs] = case.squares;
    let polarity = if case.sign > 0. { "nmos" } else { "pmos" };
    let version = case.revision.version();
    let temp = case.temperature - 273.15;
    let deck = format!(
        "BSIM4 bias-dependent series witness\nvg g 0 {gate:.17e}\nvd d 0 {drain:.17e}\nvs s 0 0\nvb b 0 {bulk:.17e}\nm1 d g s b n l=0.7u w=6u nf=3 m=2 nrd={nrd} nrs={nrs}\n.model n {polarity} level=54 version={version} rdsmod=1 rsh=25 rdw=140 rsw=60 rdwmin=20 rswmin=10 prt=12 prwg=0.7 prwb=0.4 lprwg=0.03 ngate=4e19\n.options temp={temp} tnom=27 gmin=1e-18 reltol=1e-10 abstol=1e-22 vntol=1e-14 bypass=0\n.control\nset num_threads=1\nset numdgt=17\nop\nprint @m1[vgs] @m1[vds] @m1[vbs] vd#branch vs#branch\nquit\n.endc\n.end\n"
    );
    let dir = tempfile::tempdir()?;
    std::fs::write(dir.path().join("series.cir"), &deck)?;
    let result = std::process::Command::new("ngspice")
        .current_dir(dir.path())
        .args(["-b", "-n", "series.cir"])
        .output()?;
    let out = String::from_utf8_lossy(&result.stdout);
    let err = String::from_utf8_lossy(&result.stderr);
    assert!(
        result.status.success()
            && !out.contains("aborted")
            && !err.contains("unrecognized parameter"),
        "{deck}\n{out}\n{err}"
    );
    let values = ["@m1[vgs]", "@m1[vds]", "@m1[vbs]", "vd#branch", "vs#branch"].map(|key| {
        out.lines()
            .find_map(|line| {
                let (name, value) = line.split_once(" = ")?;
                (name == key).then(|| value.parse::<f64>().ok()).flatten()
            })
            .ok_or_else(|| format!("missing {key}: {out}"))
    });
    let [vg, vd, vb, id, is] = values;
    let [vg, vd, vb] = [vg?, vd?, vb?];
    let source_prime = external[2] - vb;
    let drain_prime = source_prime + vd;
    close(
        "intrinsic gate",
        vg,
        external[0] - source_prime,
        1e-12,
        1e-13,
    );
    Ok(Sample {
        bias: [vg, vd, vb],
        drops: [external[1] - drain_prime, -source_prime],
        currents: [-case.sign * id? / 2., -case.sign * is? / 2.],
    })
}

fn derivative(samples: &[Sample; 5], field: impl Fn(&Sample) -> f64, step: f64) -> f64 {
    let [minus2, minus1, _, plus1, plus2] = samples.each_ref().map(field);
    8.0f64.mul_add(plus1 - minus1, minus2 - plus2) / (12. * step)
}

#[test]
#[ignore = "requires independent ngspice 47 binary on PATH"]
fn native_series_current_and_physical_derivatives() -> TestResult {
    let mut compared = 0;
    for revision in REVISIONS {
        for sign in [1., -1.] {
            for temperature in [273.15, 358.15] {
                for squares in [[2., 1.], [0., 0.]] {
                    let case = Case {
                        revision,
                        sign,
                        temperature,
                        squares,
                    };
                    let prepared = case.prepare(1)?;
                    for center in [[1.1, 0.5, -0.2], [1.4, -0.5, -0.8], [0.65, 0.2, -0.1]] {
                        let direction: [f64; 3] = [0.3, -0.2, 0.1];
                        let h = 1e-3;
                        let at = |t| {
                            observe(
                                case,
                                std::array::from_fn(|i| direction[i].mul_add(t, center[i])),
                            )
                        };
                        let samples = [at(-2. * h)?, at(-h)?, at(0.)?, at(h)?, at(2. * h)?];
                        let point = samples[2];
                        let series = |value, field| Series::from_coefficients([value, field]);
                        let voltage =
                            |i| series(point.bias[i], derivative(&samples, |s| s.bias[i], h));
                        let drop =
                            |i| series(point.drops[i], derivative(&samples, |s| s.drops[i], h));
                        let predicted = prepared.series().evaluate(
                            Bsim4Bias {
                                gate: voltage(0)?,
                                drain: voltage(1)?,
                                bulk: voltage(2)?,
                            },
                            [drop(0)?, drop(1)?],
                        )?;
                        for (i, p) in predicted.into_iter().enumerate() {
                            let p = p.ok_or("missing forced series branch")?;
                            let label = format!(
                                "{revision:?} sign={sign} temp={temperature} squares={squares:?} bias={center:?} terminal={i}"
                            );
                            close(
                                &label,
                                p.current_a.coefficient(0),
                                point.currents[i],
                                2e-8,
                                1e-11,
                            );
                            close(
                                &label,
                                p.current_a.coefficient(1),
                                derivative(&samples, |s| s.currents[i], h),
                                2e-6,
                                1e-10,
                            );
                            compared += 2;
                        }
                    }
                }
            }
        }
    }
    assert_eq!(compared, 288);
    Ok(())
}
