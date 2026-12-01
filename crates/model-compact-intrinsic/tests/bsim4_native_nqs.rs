use model_compact_intrinsic::{
    Bsim4Bias, Bsim4InstanceDefaults, Bsim4IntrinsicPoint, Bsim4ModelDefaults,
    Bsim4NativeGateVoltages, Bsim4NativeNqsPoint, Bsim4Revision, ParameterValue,
    PreparedBsim4NativeNqs, PreparedBsim4NativeOccurrence,
};
use model_kernel_api::taylor::{
    GuardRecorder,
    arithmetic::{Scalar, Series},
};

type TestResult<T = ()> = Result<T, Box<dyn std::error::Error>>;

const REVISIONS: [Bsim4Revision; 3] = [
    Bsim4Revision::V450,
    Bsim4Revision::V464,
    Bsim4Revision::V470,
];
const SCALE: f64 = PreparedBsim4NativeNqs::STATE_SCALE;
const COMMON: &str = "rdsmod=0 rsh=0 igcmod=0 igbmod=0 agidl=0 alpha0=0 cgdo=0 cgso=0 cgbo=0 cf=0 cgdl=0 cgsl=0 jss=0 jsd=0 jsws=0 jswd=0 jswgs=0 jswgd=0 cjs=0 cjd=0 cjsws=0 cjswd=0 cjswgs=0 cjswgd=0";
const OMEGA: f64 = 2. * std::f64::consts::PI * 1e10;

fn close(label: &str, actual: f64, expected: f64, relative: f64, absolute: f64) {
    assert!(
        actual.is_finite()
            && expected.is_finite()
            && (actual - expected).abs()
                <= relative.mul_add(actual.abs().max(expected.abs()), absolute),
        "{label}: {actual:.17e} != {expected:.17e}",
    );
}

#[derive(Clone, Copy, Debug)]
struct Case {
    revision: Bsim4Revision,
    sign: f64,
    temperature: f64,
    reverse: bool,
    capmod: i32,
    xpart: f64,
}

impl Case {
    fn fields(self, transient: bool, ac: bool) -> String {
        format!(
            "{COMMON} trnqsmod={} acnqsmod={} capmod={} xpart={}",
            i32::from(transient),
            i32::from(ac),
            self.capmod,
            self.xpart
        )
    }

    fn prepare(self, transient: bool, ac: bool) -> TestResult<PreparedBsim4NativeOccurrence> {
        use model_compact_intrinsic::ParameterType;
        let fields = self.fields(transient, ac);
        let mut inputs = vec![(
            if self.sign > 0. { "nmos" } else { "pmos" },
            ParameterValue::Flag(true),
        )];
        for word in fields.split_whitespace() {
            let (name, value) = word.split_once('=').ok_or("missing parameter assignment")?;
            let kind = self
                .revision
                .model_parameter_type(name)
                .ok_or("unknown parameter")?;
            inputs.push((
                name,
                match kind {
                    ParameterType::Real => ParameterValue::Real(value.parse()?),
                    ParameterType::Integer => ParameterValue::Integer(value.parse()?),
                    _ => return Err(format!("unsupported reference parameter {name}").into()),
                },
            ));
        }
        let model = Bsim4ModelDefaults::prepare(self.revision, inputs, 300.15)?;
        let instance = Bsim4InstanceDefaults::prepare(
            &model,
            [
                ("l", ParameterValue::Real(0.7e-6)),
                ("w", ParameterValue::Real(6e-6)),
                ("nf", ParameterValue::Real(3.)),
                ("m", ParameterValue::Real(2.)),
            ],
            1.,
        )?;
        model
            .prepare_native_occurrences(&[instance], self.temperature, false)?
            .pop()
            .ok_or_else(|| "missing prepared occurrence".into())
    }

    const fn bias(self, gate: f64) -> Bsim4Bias<f64> {
        if self.reverse {
            Bsim4Bias {
                gate: gate - 0.6,
                drain: -0.6,
                bulk: -0.8,
            }
        } else {
            Bsim4Bias {
                gate,
                drain: 0.6,
                bulk: -0.2,
            }
        }
    }

    fn gate_at(time: f64) -> f64 {
        0.25f64.mul_add((OMEGA * time).sin(), 0.9)
    }

    fn deck(self, transient: bool, ac: bool, sources: &str, control: &str) -> String {
        let polarity = if self.sign > 0. { "nmos" } else { "pmos" };
        let fields = self.fields(transient, ac);
        format!(
            "Native BSIM4 NQS witness\n{sources}\nm1 d g s b n l=0.7u w=6u nf=3 m=2\n.model n {polarity} level=54 version={} {fields}\n.options temp={} tnom=27 gmin=1e-18 reltol=1e-8 abstol=1e-18 vntol=1e-11 method=trap bypass=0\n.control\nset num_threads=1\nset numdgt=17\nset wr_singlescale\n{control}\nquit\n.endc\n.end\n",
            self.revision.version(),
            self.temperature - 273.15,
        )
    }
}

fn evaluate<S: Scalar>(
    prepared: &PreparedBsim4NativeOccurrence,
    bias: Bsim4Bias<S>,
    guards: &mut GuardRecorder<'_>,
) -> TestResult<(Bsim4IntrinsicPoint<S>, Bsim4NativeNqsPoint<S>)> {
    let intrinsic = prepared.intrinsic().evaluate(bias, guards)?;
    let gate = prepared.gate().evaluate(
        Bsim4NativeGateVoltages {
            external: bias.gate,
            midgate: bias.gate,
            intrinsic: bias.gate,
        },
        &intrinsic.channel,
    )?;
    let nqs = prepared
        .nqs()
        .ok_or("missing NQS")?
        .evaluate(&intrinsic, &gate, guards)?;
    Ok((intrinsic, nqs))
}

#[test]
fn nqs_state_and_ac_decomposition_are_conservative_germs() -> TestResult {
    for revision in REVISIONS {
        for reverse in [false, true] {
            for xpart in [0., 0.5, 1.] {
                let case = Case {
                    revision,
                    sign: 1.,
                    temperature: 300.15,
                    reverse,
                    capmod: 2,
                    xpart,
                };
                let prepared = case.prepare(true, true)?;
                let law = prepared.nqs().ok_or("missing NQS")?;
                for gate in [-0.5, 0.2, 0.9, 1.3] {
                    let center = case.bias(gate);
                    let germ = Bsim4Bias {
                        gate: Series::from_coefficients([center.gate, 0.3, -0.1])?,
                        drain: Series::from_coefficients([center.drain, 0.2, 0.05])?,
                        bulk: Series::from_coefficients([center.bulk, -0.1, 0.02])?,
                    };
                    let (intrinsic, nqs) =
                        evaluate(&prepared, germ, &mut GuardRecorder::disabled())?;
                    let deficit = Series::from_coefficients([1e-6, -3e-7, 1e-7])?;
                    let transient = law.transient(&nqs, deficit)?;
                    let ac = law.ac(&nqs, &intrinsic)?;
                    for order in 0..=2 {
                        let c = |s: Series| s.coefficient(order);
                        let currents = transient.relaxation_currents;
                        close(
                            "terminal relaxation KCL",
                            c(currents.gate + currents.drain + currents.source + currents.bulk),
                            0.,
                            0.,
                            1e-15,
                        );
                        close(
                            "deficit F",
                            c(transient.state_current),
                            c(nqs.relaxation_rate_per_s * deficit.scale(SCALE)),
                            1e-14,
                            0.,
                        );
                        close(
                            "deficit Q",
                            c(transient.state_charge),
                            c(deficit.scale(SCALE) - nqs.equilibrium_charge_c),
                            1e-14,
                            0.,
                        );
                        let imm = ac.instantaneous_charges;
                        let delayed = ac.delayed_charges;
                        let q = intrinsic.charges;
                        for (a, b, expected) in [
                            (imm.gate, delayed.gate, q.gate),
                            (imm.drain, delayed.drain, q.drain),
                            (imm.source, delayed.source, q.source),
                            (imm.bulk, delayed.bulk, q.bulk),
                        ] {
                            close(
                                "AC charge decomposition",
                                c(a + b),
                                c(expected),
                                1e-13,
                                1e-28,
                            );
                        }
                        close(
                            "instantaneous charge KCL",
                            c(imm.gate + imm.drain + imm.source + imm.bulk),
                            0.,
                            0.,
                            1e-28,
                        );
                        close(
                            "delayed charge KCL",
                            c(delayed.gate + delayed.drain + delayed.source + delayed.bulk),
                            0.,
                            0.,
                            1e-28,
                        );
                    }
                }
            }
        }
    }
    Ok(())
}

fn capture(deck: &str, file: &str) -> TestResult<Vec<Vec<f64>>> {
    let dir = tempfile::tempdir()?;
    std::fs::write(dir.path().join("nqs.cir"), deck)?;
    let result = std::process::Command::new("timeout")
        .current_dir(dir.path())
        .args(["20s", "ngspice", "-b", "-n", "nqs.cir"])
        .output()?;
    let out = String::from_utf8_lossy(&result.stdout);
    let err = String::from_utf8_lossy(&result.stderr);
    assert!(
        result.status.success()
            && !out.contains("aborted")
            && !err.contains("unrecognized parameter"),
        "{deck}\n{out}\n{err}"
    );
    std::fs::read_to_string(dir.path().join(file))?
        .lines()
        .filter(|line| !line.trim().is_empty())
        .map(|line| {
            line.split_whitespace()
                .map(|value| Ok(value.parse::<f64>()?))
                .collect()
        })
        .collect()
}

fn transient_reference(case: Case) -> TestResult<Vec<Vec<f64>>> {
    let bias = case.bias(0.9);
    let sign = case.sign;
    let sources = format!(
        "vg g 0 sin({} {} 1e10)\nvd d 0 {}\nvs s 0 0\nvb b 0 {}",
        sign * bias.gate,
        sign * 0.25,
        sign * bias.drain,
        sign * bias.bulk,
    );
    let control = "save all @m1[qdef] @m1[gcrg] @m1[gtau] v(m1#charge)\ntran 0.025p 50p 0 0.025p\nwrdata trace.tsv v(g) @m1[qdef] @m1[gcrg] @m1[gtau] v(m1#charge) i(vg) i(vd) i(vs) i(vb)";
    capture(&case.deck(true, false, &sources, control), "trace.tsv")
}

// Independently integrate physical mobile charge, rather than the native
// scaled deficit coordinate or the native trapezoidal history update.
fn advance_mobile(
    case: Case,
    prepared: &PreparedBsim4NativeOccurrence,
    mut time: f64,
    end: f64,
    mut mobile: f64,
) -> TestResult<f64> {
    let slope = |time: f64, charge: f64| -> TestResult<f64> {
        let (_, point) = evaluate(
            prepared,
            case.bias(Case::gate_at(time)),
            &mut GuardRecorder::disabled(),
        )?;
        Ok(point.relaxation_rate_per_s * (point.equilibrium_charge_c - charge))
    };
    if time >= end {
        return Ok(mobile);
    }
    // A fixed subdivision of each independently observed sample interval
    // avoids a floating-point iteration count or accumulated endpoint drift.
    let start = time;
    let interval = end - start;
    for subdivision in 1..=64 {
        let next = if subdivision == 64 {
            end
        } else {
            interval.mul_add(f64::from(subdivision) / 64., start)
        };
        let step = next - time;
        let middle = f64::midpoint(time, next);
        let first = slope(time, mobile)?;
        let second = slope(middle, (step * 0.5).mul_add(first, mobile))?;
        let third = slope(middle, (step * 0.5).mul_add(second, mobile))?;
        let fourth = slope(next, step.mul_add(third, mobile))?;
        mobile = (step / 6.).mul_add(2.0f64.mul_add(second + third, first + fourth), mobile);
        time = next;
    }
    Ok(mobile)
}

fn check_transient(case: Case) -> TestResult<usize> {
    let prepared = case.prepare(true, false)?;
    let law = prepared.nqs().ok_or("missing NQS")?;
    let trace = transient_reference(case)?;
    assert!(trace.len() > 1000);
    let (_, initial) = evaluate(&prepared, case.bias(0.9), &mut GuardRecorder::disabled())?;
    let mut time = 0.;
    let mut mobile = initial.equilibrium_charge_c;
    let mut count = 0;
    for (index, row) in trace.iter().enumerate() {
        let &[t, gate, deficit, gcrg, gtau, qnode, ig, id, is, ib] = row.as_slice() else {
            return Err("invalid NQS trace width".into());
        };
        if index % 20 != 0 && index + 1 != trace.len() {
            continue;
        }
        mobile = advance_mobile(case, &prepared, time, t, mobile)?;
        time = t;
        let mut bias = case.bias(0.9);
        bias.gate = case.sign * gate;
        let (intrinsic, point) = evaluate(&prepared, bias, &mut GuardRecorder::disabled())?;
        let value = law.transient(&point, deficit)?;
        let label = format!("{case:?} t={t:e}");
        close(&label, deficit, case.sign * qnode, 1e-12, 1e-14);
        // V464's GTAU ask alone omits M; V450 and V470 include it.
        // The physical stamp includes multiplicity in all three releases.
        let ask_multiplier = if case.revision == Bsim4Revision::V464 {
            1.
        } else {
            2.
        };
        close(
            &label,
            ask_multiplier * point.relaxation_rate_per_s * SCALE,
            gtau,
            1e-7,
            1e-9,
        );
        assert!(gcrg > 0.);
        close(
            &label,
            (point.equilibrium_charge_c - mobile) / SCALE,
            deficit,
            2e-4,
            2e-10,
        );
        let currents = value.relaxation_currents;
        let stat = intrinsic.currents;
        for (physical, observed) in [
            (stat.gate + currents.gate, ig),
            (stat.drain + currents.drain, id),
            (stat.source + currents.source, is),
            (stat.bulk + currents.bulk, ib),
        ] {
            close(&label, 2. * case.sign * physical, -observed, 2e-7, 1e-10);
        }
        count += 7;
    }
    Ok(count)
}

#[test]
#[ignore = "requires independent ngspice 47 binary on PATH"]
fn native_transient_charge_deficit_and_terminal_currents() -> TestResult {
    let mut count = 0;
    for revision in REVISIONS {
        for sign in [1., -1.] {
            for reverse in [false, true] {
                for (capmod, xpart) in [(0, 0.), (1, 0.5), (2, 1.)] {
                    let case = Case {
                        revision,
                        sign,
                        temperature: if reverse { 358.15 } else { 300.15 },
                        reverse,
                        capmod,
                        xpart,
                    };
                    count += check_transient(case)?;
                }
            }
        }
    }
    assert!(count > 20_000);
    eprintln!("validated {count} independent transient values");
    Ok(())
}

fn ac_reference(case: Case, axis: usize, ac: bool) -> TestResult<Vec<Vec<f64>>> {
    use std::fmt::Write as _;
    let bias = case.bias(0.9);
    let mut sources = String::new();
    for (index, (terminal, voltage)) in [
        ("g", bias.gate),
        ("d", bias.drain),
        ("s", 0.),
        ("b", bias.bulk),
    ]
    .into_iter()
    .enumerate()
    {
        writeln!(
            sources,
            "v{terminal} {terminal} 0 {} ac {}",
            case.sign * voltage,
            usize::from(index == axis)
        )?;
    }
    let control = "ac dec 1 1e8 1e12\nwrdata ac.tsv i(vg) i(vd) i(vs) i(vb)";
    capture(&case.deck(false, ac, &sources, control), "ac.tsv")
}

fn response(omega: f64, rate: f64, immediate: [f64; 2], delayed: [f64; 2]) -> [f64; 2] {
    let x = omega / rate;
    let real = x.mul_add(x, 1.).recip();
    let imag = -x * real;
    let [gi, ci] = immediate;
    let [gd, cd] = delayed;
    [
        real.mul_add(gd, (-imag * omega).mul_add(cd, gi)),
        imag.mul_add(gd, omega * real.mul_add(cd, ci)),
    ]
}

fn check_ac(case: Case) -> TestResult<usize> {
    let prepared = case.prepare(false, true)?;
    let bias = case.bias(0.9);
    let mut count = 0;
    for axis in [0, 1, 3] {
        let germ = |value, index| {
            Series::from_coefficients([value, if axis == index { case.sign } else { 0. }])
        };
        let (intrinsic, point) = evaluate(
            &prepared,
            Bsim4Bias {
                gate: germ(bias.gate, 0)?,
                drain: germ(bias.drain, 1)?,
                bulk: germ(bias.bulk, 3)?,
            },
            &mut GuardRecorder::disabled(),
        )?;
        let ac = prepared
            .nqs()
            .ok_or("missing AC NQS")?
            .ac(&point, &intrinsic)?;
        let rate = point.relaxation_rate_per_s.coefficient(0);
        let immediate = ac.instantaneous_currents;
        let delayed = ac.delayed_currents;
        let qi = ac.instantaneous_charges;
        let qd = ac.delayed_charges;
        let coefficient = |value: &Series| 2. * case.sign * value.coefficient(1);
        let immediate_g = [
            &immediate.gate,
            &immediate.drain,
            &immediate.source,
            &immediate.bulk,
        ]
        .map(coefficient);
        let delayed_g = [
            &delayed.gate,
            &delayed.drain,
            &delayed.source,
            &delayed.bulk,
        ]
        .map(coefficient);
        let immediate_c = [&qi.gate, &qi.drain, &qi.source, &qi.bulk].map(coefficient);
        let delayed_c = [&qd.gate, &qd.drain, &qd.source, &qd.bulk].map(coefficient);
        let reference = ac_reference(case, axis, true)?;
        // 4.5.0 has a separately documented historical AC stamping
        // discrepancy. Isolate its pole law using its own QS stamp, not
        // that discrepancy as an oracle for physical derivatives.
        let legacy = if case.revision == Bsim4Revision::V450 {
            Some(ac_reference(case, axis, false)?)
        } else {
            None
        };
        for (index, row) in reference.iter().enumerate() {
            let &[freq, gr, gi, dr, di, sr, si, br, bi] = row.as_slice() else {
                return Err("invalid AC reference row".into());
            };
            let omega = std::f64::consts::TAU * freq;
            let (g0, c0, g1, c1) = if let Some(qs) = &legacy {
                let &[_, g, _cg, d, cd, s, cs, b, cb] = qs[index].as_slice() else {
                    return Err("invalid QS reference row".into());
                };
                (
                    [-g, 0., 0., -b],
                    [cb / omega, 0., 0., -cb / omega],
                    [0., -d, -s, 0.],
                    [(cd + cs) / omega, -cd / omega, -cs / omega, 0.],
                )
            } else {
                (immediate_g, immediate_c, delayed_g, delayed_c)
            };
            let measured = [[gr, gi], [dr, di], [sr, si], [br, bi]];
            for terminal in 0..4 {
                let expected = response(
                    omega,
                    rate,
                    [g0[terminal], c0[terminal]],
                    [g1[terminal], c1[terminal]],
                );
                for (component, value) in expected.into_iter().enumerate() {
                    close(
                        &format!(
                            "{case:?} f={freq:e} axis={axis} terminal={terminal} component={component}"
                        ),
                        value,
                        -measured[terminal][component],
                        2e-7,
                        1e-10,
                    );
                    count += 1;
                }
            }
        }
    }
    Ok(count)
}

#[test]
#[ignore = "requires independent ngspice 47 binary on PATH"]
fn native_ac_nqs_pole_and_terminal_admittance() -> TestResult {
    let mut count = 0;
    for revision in REVISIONS {
        for sign in [1., -1.] {
            for reverse in [false, true] {
                for (capmod, xpart) in [(0, 0.), (1, 0.5), (2, 1.)] {
                    count += check_ac(Case {
                        revision,
                        sign,
                        reverse,
                        temperature: if reverse { 358.15 } else { 300.15 },
                        capmod,
                        xpart,
                    })?;
                }
            }
        }
    }
    assert_eq!(count, 36 * 3 * 5 * 8);
    Ok(())
}

use model_compact_intrinsic::Jet;
use model_kernel_api::taylor::arithmetic::BoundedSeries;
type LocalSeries = BoundedSeries<3>;

const fn observations<S: Scalar>(
    physical: &Bsim4IntrinsicPoint<S>,
    nqs: &Bsim4NativeNqsPoint<S>,
) -> [S; 11] {
    let i = physical.currents;
    let q = physical.charges;
    [
        i.gate,
        i.drain,
        i.source,
        i.bulk,
        q.gate,
        q.drain,
        q.source,
        q.bulk,
        nqs.equilibrium_charge_c,
        nqs.drain_fraction,
        nqs.relaxation_rate_per_s,
    ]
}

fn check_coordinate_directions(
    case: Case,
    gate: f64,
    prepared: &PreparedBsim4NativeOccurrence,
    center: Bsim4Bias<f64>,
    differentiated: &[Jet<LocalSeries, 3>; 11],
) -> TestResult {
    for axis in 0..3 {
        let seed = |value, coordinate| {
            LocalSeries::from_coefficients([value, if coordinate == axis { 1. } else { 0. }])
        };
        let (physical, nqs) = evaluate(
            prepared,
            Bsim4Bias {
                gate: seed(center.gate, 0)?,
                drain: seed(center.drain, 1)?,
                bulk: seed(center.bulk, 2)?,
            },
            &mut GuardRecorder::disabled(),
        )?;
        for (index, (result, expected)) in differentiated
            .iter()
            .zip(observations(&physical, &nqs))
            .enumerate()
        {
            close(
                &format!("{case:?} gate={gate} axis={axis} observation={index}"),
                result.gradient[axis].coefficient(0),
                expected.coefficient(1),
                2e-9,
                if index == 9 {
                    64. * f64::EPSILON
                } else {
                    1e-25
                },
            );
        }
    }
    Ok(())
}

fn check_intrinsic_jacobian(
    case: Case,
    gate: f64,
    prepared: &PreparedBsim4NativeOccurrence,
) -> TestResult {
    let direction = [0.21, -0.13, 0.07];
    let curvature = [-0.06, 0.03, -0.02];
    let center = case.bias(gate);
    let germ = |value, axis: usize| {
        LocalSeries::from_coefficients([value, direction[axis], curvature[axis]])
    };
    let bias = Bsim4Bias {
        gate: germ(center.gate, 0)?,
        drain: germ(center.drain, 1)?,
        bulk: germ(center.bulk, 2)?,
    };
    let differentiated = Bsim4Bias {
        gate: Jet::<LocalSeries, 3>::coordinate(bias.gate, 0),
        drain: Jet::coordinate(bias.drain, 1),
        bulk: Jet::coordinate(bias.bulk, 2),
    };
    let (physical, nqs) = evaluate(prepared, differentiated, &mut GuardRecorder::disabled())?;
    let differentiated = observations(&physical, &nqs);
    let (physical, nqs) = evaluate(prepared, bias, &mut GuardRecorder::disabled())?;
    let baseline = observations(&physical, &nqs);
    for (index, (result, expected)) in differentiated.iter().zip(&baseline).enumerate() {
        let label = format!("{case:?}, gate={gate}, observation={index}");
        // The partition is a dimensionless ratio of conserved
        // charges. In its constant-partition region the true
        // derivative vanishes; allow binary64 quotient
        // cancellation at the unit scale, not a relative
        // tolerance on floating-point roundoff.
        let absolute = if index == 9 {
            64. * f64::EPSILON
        } else {
            1e-25
        };
        for degree in 0..=2 {
            close(
                "identical primal germ",
                result.value.coefficient(degree),
                expected.coefficient(degree),
                2e-13,
                1e-27,
            );
        }
        let first = result
            .gradient
            .iter()
            .zip(direction)
            .fold(0., |sum, (j, d)| j.coefficient(0).mul_add(d, sum));
        let second =
            result
                .gradient
                .iter()
                .zip(direction)
                .zip(curvature)
                .fold(0., |sum, ((j, d), c)| {
                    j.coefficient(1)
                        .mul_add(d, (2. * c).mul_add(j.coefficient(0), sum))
                });
        close(&label, first, expected.coefficient(1), 2e-9, absolute);
        close(
            &label,
            second,
            2. * expected.coefficient(2),
            2e-8,
            10. * absolute,
        );
    }
    check_coordinate_directions(case, gate, prepared, center, &differentiated)
}

#[test]
fn intrinsic_coordinate_jacobians_follow_the_same_time_germ() -> TestResult {
    for revision in REVISIONS {
        for reverse in [false, true] {
            for (capmod, xpart) in [(0, 0.), (1, 0.5), (2, 1.)] {
                let case = Case {
                    revision,
                    sign: 1.,
                    temperature: 300.15,
                    reverse,
                    capmod,
                    xpart,
                };
                let prepared = case.prepare(true, true)?;
                for gate in [0.35, 0.85, 1.25] {
                    check_intrinsic_jacobian(case, gate, &prepared)?;
                }
            }
        }
    }
    Ok(())
}
