use std::collections::BTreeMap;

use model_compact_intrinsic::{
    Bsim4Bias, Bsim4InstanceDefaults, Bsim4ModelDefaults, Bsim4NativeGateVoltages, Bsim4Revision,
    ParameterValue, PreparedBsim4NativeOccurrence,
};
use model_kernel_api::taylor::GuardRecorder;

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

#[derive(Clone, Copy, Debug)]
struct Case {
    revision: Bsim4Revision,
    sign: f64,
    temperature: f64,
    bias: [f64; 3],
}

fn typed_card(revision: Bsim4Revision, fields: &str) -> TestResult<Vec<(&str, ParameterValue)>> {
    use model_compact_intrinsic::ParameterType;
    fields
        .split_whitespace()
        .map(|word| {
            let (key, value) = word.split_once('=').ok_or("missing model assignment")?;
            let kind = revision
                .model_parameter_type(key)
                .ok_or("unknown witness field")?;
            let value = match kind {
                ParameterType::Real => ParameterValue::Real(value.parse()?),
                ParameterType::Integer => ParameterValue::Integer(value.parse()?),
                _ => return Err(format!("unsupported witness field {key}").into()),
            };
            Ok((key, value))
        })
        .collect()
}

impl Case {
    fn prepare(self, fields: &str, contacts: f64) -> TestResult<PreparedBsim4NativeOccurrence> {
        use ParameterValue::{Flag, Real};
        let model = Bsim4ModelDefaults::prepare(
            self.revision,
            std::iter::once((if self.sign > 0. { "nmos" } else { "pmos" }, Flag(true)))
                .chain(typed_card(self.revision, fields)?),
            300.15,
        )?;
        let instance = Bsim4InstanceDefaults::prepare(
            &model,
            [
                ("l", Real(0.7e-6)),
                ("w", Real(6e-6)),
                ("nf", Real(3.)),
                ("m", Real(2.)),
                ("ad", Real(1e-12)),
                ("as", Real(1.2e-12)),
                ("pd", Real(8e-6)),
                ("ps", Real(9e-6)),
                ("xgw", Real(0.12e-6)),
                ("ngcon", Real(contacts)),
            ],
            1.,
        )?;
        model
            .prepare_native_occurrences(&[instance], self.temperature, false)?
            .pop()
            .ok_or_else(|| "missing occurrence".into())
    }

    fn deck(self, fields: &str, contacts: f64, control: &str) -> String {
        let [gate, drain, bulk] = self.bias.map(|v| v * self.sign);
        let polarity = if self.sign > 0. { "nmos" } else { "pmos" };
        let version = self.revision.version();
        let temp = self.temperature - 273.15;
        format!(
            "Native BSIM4 resistance network witness\nvg g 0 {gate:.17e} ac 1\nvd d 0 {drain:.17e}\nvs s 0 0\nvb b 0 {bulk:.17e}\nm1 d g s b n l=0.7u w=6u nf=3 m=2 ad=1e-12 as=1.2e-12 pd=8u ps=9u xgw=0.12u ngcon={contacts}\n.model n {polarity} level=54 version={version} {fields}\n.options temp={temp} tnom=27 gmin=1e-14 reltol=1e-10 abstol=1e-20 vntol=1e-13 bypass=0\n.control\nset num_threads=1\nset numdgt=17\n{control}\nquit\n.endc\n.end\n"
        )
    }
}

fn observe(deck: &str) -> TestResult<BTreeMap<String, f64>> {
    let dir = tempfile::tempdir()?;
    std::fs::write(dir.path().join("network.cir"), deck)?;
    let result = std::process::Command::new("timeout")
        .current_dir(dir.path())
        .args(["10s", "ngspice", "-b", "-n", "network.cir"])
        .output()?;
    let out = String::from_utf8_lossy(&result.stdout);
    let err = String::from_utf8_lossy(&result.stderr);
    assert!(
        result.status.success()
            && !out.contains("aborted")
            && !err.contains("unrecognized parameter"),
        "{deck}\n{out}\n{err}"
    );
    Ok(out
        .lines()
        .filter_map(|line| {
            let (key, value) = line.split_once(" = ")?;
            Some((key.trim().to_owned(), value.trim().parse::<f64>().ok()?))
        })
        .collect())
}

const BODY_COMMON: &str = "gbmin=1e-8 jss=1e5 jsd=1e5 lint=1e-8 wint=2e-8";
const BODY_GEOMETRY: &str =
    "rbpbx0=350 rbpby0=600 rbpbxl=0.3 rbpbxw=-0.2 rbpbxnf=0.1 rbpbyl=-0.1 rbpbyw=0.4 rbpbynf=-0.3";
const BODY_CONTACTS: &str =
    "rbps0=90 rbpd0=160 rbpsl=0.3 rbpsw=-0.25 rbpsnf=0.15 rbpdl=-0.1 rbpdw=0.3 rbpdnf=-0.2";
const BODY_EDGES: &str = "rbsbx0=170 rbsby0=310 rbdbx0=240 rbdby0=390 rbsdbxl=-0.2 rbsdbxw=0.4 rbsdbxnf=0.1 rbsdbyl=0.3 rbsdbyw=-0.1 rbsdbynf=-0.4";

fn body_fields(profile: usize) -> String {
    match profile {
        0 => "rbodymod=0".to_owned(),
        1 => format!("rbodymod=1 {BODY_COMMON} rbpb=300 rbdb=150 rbsb=250 rbpd=100 rbps=80"),
        2 => format!("rbodymod=2 {BODY_COMMON} {BODY_GEOMETRY}"),
        3 => format!("rbodymod=2 {BODY_COMMON} {BODY_GEOMETRY} {BODY_CONTACTS}"),
        _ => format!("rbodymod=2 {BODY_COMMON} {BODY_GEOMETRY} {BODY_CONTACTS} {BODY_EDGES}"),
    }
}

#[test]
fn body_reductions_preserve_artificial_branches_without_noise() -> TestResult {
    for revision in REVISIONS {
        let case = Case {
            revision,
            sign: 1.,
            temperature: 300.15,
            bias: [1.1, 0.8, 0.3],
        };
        assert!(case.prepare(&body_fields(0), 1.)?.body().is_none());
        for profile in 1..=4 {
            let prepared = case.prepare(&body_fields(profile), 1.)?;
            let body = prepared.body().ok_or("body network absent")?;
            for branch in [
                body.external_to_prime,
                body.external_to_drain,
                body.external_to_source,
                body.prime_to_drain,
                body.prime_to_source,
            ] {
                assert!(branch.conductance_s > 0.);
                assert!(branch.noise_conductance_s >= 0.);
                close(
                    "branch current",
                    branch.current(0.12)?,
                    0.12 * branch.conductance_s,
                    1e-14,
                    0.,
                );
            }
            if profile == 2 || profile == 3 {
                close(
                    "artificial drain edge",
                    body.external_to_drain.conductance_s,
                    1e-8,
                    0.,
                    0.,
                );
                close(
                    "no drain-edge noise",
                    body.external_to_drain.noise_conductance_s,
                    0.,
                    0.,
                    0.,
                );
            }
            if profile == 2 {
                close(
                    "artificial source contact",
                    body.prime_to_source.conductance_s,
                    1e3,
                    0.,
                    0.,
                );
                close(
                    "no source-contact noise",
                    body.prime_to_source.noise_conductance_s,
                    0.,
                    0.,
                    0.,
                );
            }
        }
    }
    Ok(())
}

#[test]
#[ignore = "requires independent ngspice 47 binary on PATH"]
fn native_body_network_current_conservation() -> TestResult {
    let mut compared = 0;
    for revision in REVISIONS {
        for sign in [1., -1.] {
            for temperature in [273.15, 358.15] {
                for bias in [[1.1, 0.8, 0.3], [1.1, -0.4, -0.1]] {
                    let case = Case {
                        revision,
                        sign,
                        temperature,
                        bias,
                    };
                    for profile in 1..=4 {
                        let fields = body_fields(profile);
                        let prepared = case.prepare(&fields, 1.)?;
                        let body = prepared.body().ok_or("missing network")?;
                        let asks = observe(&case.deck(&fields,1.,
                            "save all v(m1#dbody) v(m1#sbody) v(m1#body)\nop\nprint v(m1#dbody) v(m1#sbody) v(m1#body) @m1[ibd] @m1[ibs] vb#branch"
                        ))?;
                        let [db, sb, bp] =
                            ["v(m1#dbody)", "v(m1#sbody)", "v(m1#body)"].map(|k| sign * asks[k]);
                        let ext = bias[2];
                        let ed = body.external_to_drain.current(ext - db)?;
                        let es = body.external_to_source.current(ext - sb)?;
                        let ep = body.external_to_prime.current(ext - bp)?;
                        let pd = body.prime_to_drain.current(bp - db)?;
                        let ps = body.prime_to_source.current(bp - sb)?;
                        let label = format!("{case:?} body profile={profile}");
                        close(&label, 2. * (ed + pd), asks["@m1[ibd]"], 2e-7, 1e-10);
                        close(&label, 2. * (es + ps), asks["@m1[ibs]"], 2e-7, 1e-10);
                        close(
                            &label,
                            2. * (ed + es + ep),
                            -sign * asks["vb#branch"],
                            2e-7,
                            1e-10,
                        );
                        compared += 3;
                    }
                }
            }
        }
    }
    assert_eq!(compared, 288);
    Ok(())
}

const GATE_COMMON: &str = "rshg=100 xgl=3e-8 xrcrg1=7 xrcrg2=1.5 lxrcrg1=0.03 ngate=4e19 lint=1e-8 wint=2e-8 igcmod=0 igbmod=0";

fn check_gate(case: Case, mode: usize, contacts: f64) -> TestResult<usize> {
    let nqs = usize::from(mode == 0);
    let fields = format!("rgatemod={mode} acnqsmod={nqs} {GATE_COMMON}");
    let prepared = case.prepare(&fields, contacts)?;
    let control = match mode {
        0 => "op\nprint @m1[vgs] @m1[vds] @m1[vbs] @m1[gcrg]",
        3 => {
            "save all v(m1#gate) v(m1#midgate)\nop\nprint @m1[vgs] @m1[vds] @m1[vbs] @m1[gcrg]\nac lin 1 1e10 1e10\nprint real(v(m1#midgate)) imag(v(m1#midgate)) real(i(vg)) imag(i(vg))"
        }
        _ => {
            "save all v(m1#gate)\nop\nprint @m1[vgs] @m1[vds] @m1[vbs] @m1[gcrg]\nac lin 1 1e10 1e10\nprint real(v(m1#gate)) imag(v(m1#gate)) real(i(vg)) imag(i(vg))"
        }
    };
    // The legacy midgate DC solver stalls at unnecessarily tight voltage
    // tolerance despite zero DC gate current. The moderate solver settings
    // below converge to the same OP; comparison tolerances remain unchanged.
    let deck = case.deck(&fields, contacts, control).replace(
        "reltol=1e-10 abstol=1e-20 vntol=1e-13",
        "reltol=1e-8 abstol=1e-17 vntol=1e-11",
    );
    let asks = observe(&deck)?;
    let bias = Bsim4Bias {
        gate: asks["@m1[vgs]"],
        drain: asks["@m1[vds]"],
        bulk: asks["@m1[vbs]"],
    };
    let intrinsic = prepared
        .intrinsic()
        .evaluate(bias, &mut GuardRecorder::disabled())?;
    let result = prepared.gate().evaluate(
        Bsim4NativeGateVoltages {
            external: bias.gate,
            midgate: bias.gate,
            intrinsic: bias.gate,
        },
        &intrinsic.channel,
    )?;
    let label = format!("{case:?} gate={mode} contacts={contacts}");
    let mut compared = 0;
    if let Some(gcrg) = result.relaxation_conductance_s {
        close(&label, 2. * gcrg, asks["@m1[gcrg]"], 1e-7, 1e-14);
        compared += 1;
    } else {
        assert_eq!(mode, 1);
    }
    if let Some(branch) = result.external_branch {
        let node = if mode == 3 { "midgate" } else { "gate" };
        let real = asks[&format!("real(v(m1#{node}))")];
        let imag = asks[&format!("imag(v(m1#{node}))")];
        close(
            &label,
            2. * branch.conductance_s * (1. - real),
            -asks["real(i(vg))"],
            1e-7,
            1e-12,
        );
        close(
            &label,
            -2. * branch.conductance_s * imag,
            -asks["imag(i(vg))"],
            1e-7,
            1e-12,
        );
        compared += 2;
    }
    Ok(compared)
}

#[test]
#[ignore = "requires independent ngspice 47 binary on PATH"]
fn native_gate_electrode_and_distributed_relaxation() -> TestResult {
    let mut compared = 0;
    for revision in REVISIONS {
        for sign in [1., -1.] {
            for temperature in [273.15, 358.15] {
                for bias in [[1.1, 0.8, -0.2], [1.1, -0.4, -0.7]] {
                    let case = Case {
                        revision,
                        sign,
                        temperature,
                        bias,
                    };
                    for mode in 0..=3 {
                        for contacts in [1., 2.] {
                            compared += check_gate(case, mode, contacts)?;
                        }
                    }
                }
            }
        }
    }
    assert_eq!(compared, 432);
    Ok(())
}
