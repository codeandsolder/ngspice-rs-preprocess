use std::sync::Arc;

use model_compact_intrinsic::{
    Bsim4ModelDefaults, Bsim4Revision, ParameterValue,
    ParameterValue::{Flag, Integer, Real},
};
use model_kernel_api::{
    Artifact, PointBuffer, Prepared, TemperatureContext,
    derivative::Pattern,
    taylor::{TaylorBuffer, TaylorInput},
};
use model_kernel_bsim::bsim4::{Bsim4Group, Bsim4Kernel, Compiled};

type TestResult<T = ()> = Result<T, Box<dyn std::error::Error>>;
const REVISIONS: [Bsim4Revision; 3] = [
    Bsim4Revision::V450,
    Bsim4Revision::V464,
    Bsim4Revision::V470,
];

fn close(label: &str, actual: f64, expected: f64, rel: f64, abs: f64) {
    assert!(
        actual.is_finite()
            && expected.is_finite()
            && (actual - expected).abs() <= rel.mul_add(actual.abs().max(expected.abs()), abs),
        "{label}: {actual:.17e} != {expected:.17e}"
    );
}

#[derive(Clone, Copy, Debug)]
struct Case {
    revision: Bsim4Revision,
    sign: f64,
    gate: i32,
    body: i32,
    series: i32,
    nqs: bool,
    ac_nqs: bool,
    thermal: i32,
    reverse: bool,
}
impl Case {
    fn model_fields(self) -> Vec<(&'static str, ParameterValue)> {
        [
            (if self.sign > 0. { "nmos" } else { "pmos" }, Flag(true)),
            ("rdsmod", Integer(self.series)),
            ("rsh", Real(if self.series > 0 { 25. } else { 0. })),
            ("rdw", Real(140.)),
            ("rsw", Real(60.)),
            ("prwg", Real(0.7)),
            ("prwb", Real(0.4)),
            ("rshg", Real(100.)),
            ("rgatemod", Integer(self.gate)),
            ("rbodymod", Integer(self.body)),
            ("trnqsmod", Integer(i32::from(self.nqs))),
            ("acnqsmod", Integer(i32::from(self.ac_nqs))),
            ("tnoimod", Integer(self.thermal)),
            ("rbps0", Real(80.)),
            ("rbpd0", Real(100.)),
            ("rbsbx0", Real(150.)),
            ("rbdbx0", Real(200.)),
            ("igcmod", Integer(1)),
            ("igbmod", Integer(1)),
            ("agidl", Real(1e-8)),
            ("alpha0", Real(0.01)),
        ]
        .to_vec()
    }

    fn instance_fields() -> Vec<(&'static str, ParameterValue)> {
        [
            ("l", Real(0.7e-6)),
            ("w", Real(6e-6)),
            ("nf", Real(3.)),
            ("m", Real(2.)),
            ("nrd", Real(2.)),
            ("nrs", Real(1.)),
            ("ad", Real(1e-12)),
            ("as", Real(1.2e-12)),
            ("pd", Real(8e-6)),
            ("ps", Real(9e-6)),
        ]
        .to_vec()
    }

    fn compile(self) -> TestResult<Compiled> {
        let model = Bsim4ModelDefaults::prepare(self.revision, self.model_fields(), 300.15)?;
        let occurrence = Self::instance_fields()
            .into_iter()
            .map(|(k, v)| (k.to_owned(), v))
            .collect();
        Arc::new(Bsim4Group::new(model, vec![occurrence], false)?)
            .compile(330.15, 1e-12, &[[1; 16]])?
            .pop()
            .ok_or_else(|| "missing compiled occurrence".into())
    }

    fn coordinates(self, artifact: &Artifact<Bsim4Kernel>) -> Vec<f64> {
        artifact
            .descriptor()
            .equations
            .iter()
            .map(|row| {
                let value = match row.name.as_str() {
                    "drain" => {
                        if self.reverse {
                            -0.62
                        } else {
                            0.82
                        }
                    }
                    "drain_prime" => {
                        if self.reverse {
                            -0.6
                        } else {
                            0.8
                        }
                    }
                    "source" => 0.,
                    "source_prime" => 0.01,
                    "gate" => 1.13,
                    "gate_prime" => 1.1,
                    "midgate" => 1.12,
                    "bulk" => -0.21,
                    "bulk_prime" => -0.2,
                    "drain_bulk" => -0.18,
                    "source_bulk" => -0.19,
                    "charge_deficit" => 1e-6,
                    _ => f64::NAN,
                };
                self.sign * value
            })
            .collect()
    }
}

// Dense expansion is test-only: compare every physical coordinate, including
// the declared structural zeros, with independently differentiated values.
fn dense(pattern: &Pattern, packed: &[f64]) -> Vec<f64> {
    assert_eq!(packed.len(), pattern.slots());
    let width = pattern.width();
    let mut result = vec![0.; width * width];
    for ((row, column), &value) in pattern.coordinates().zip(packed) {
        result[row * width + column] = value;
    }
    result
}

struct Sample {
    f: Vec<f64>,
    q: Vec<f64>,
    g: Vec<f64>,
    c: Vec<f64>,
}
fn sample(
    artifact: &Artifact<Bsim4Kernel>,
    prepared: &Prepared<Bsim4Kernel>,
    coordinates: &[f64],
) -> TestResult<Sample> {
    let mut buffer = PointBuffer::new(artifact.descriptor())?;
    let out = &mut buffer.point();
    artifact.evaluate(prepared, coordinates, out)?;
    let residual = &artifact.descriptor().residual;
    Ok(Sample {
        f: out.current.to_vec(),
        q: out.charge.to_vec(),
        g: dense(residual.conductance(), out.conductance),
        c: dense(residual.capacitance(), out.capacitance),
    })
}

fn check(case: Case) -> TestResult {
    let (artifact, prepared) = case.compile()?;
    let x = case.coordinates(&artifact);
    let point = sample(&artifact, &prepared, &x).map_err(|e| format!("{case:?}: {e}"))?;
    let n = x.len();
    let mut direction = vec![0.; n];
    for (index, v) in direction.iter_mut().enumerate() {
        *v = f64::from(u32::try_from(index + 1)?) * 0.0001;
    }
    let h = 1e-4;
    for column in 0..n {
        let mut shifted = x.clone();
        let delta = if artifact.descriptor().equations[column].name == "charge_deficit" {
            1e-9
        } else {
            h
        };
        shifted[column] += delta;
        let plus = sample(&artifact, &prepared, &shifted)?;
        shifted[column] = 2.0_f64.mul_add(-delta, shifted[column]);
        let minus = sample(&artifact, &prepared, &shifted)?;
        for row in 0..n {
            let index = row * n + column;
            close(
                &format!("{case:?} G[{row},{column}]"),
                point.g[index],
                (plus.f[row] - minus.f[row]) / (2. * delta),
                2e-4,
                2e-9,
            );
            close(
                &format!("{case:?} C[{row},{column}]"),
                point.c[index],
                (plus.q[row] - minus.q[row]) / (2. * delta),
                2e-4,
                1e-20,
            );
        }
    }
    let mut coefficients = x.clone();
    coefficients.extend(&direction);
    coefficients.resize(3 * n, 0.);
    let mut buffer = TaylorBuffer::new(artifact.descriptor(), 2)?;
    let out = &mut buffer.point();
    artifact
        .evaluate_taylor(
            &prepared,
            TaylorInput {
                order: 2,
                coefficients: &coefficients,
            },
            out,
        )
        .map_err(|e| format!("{case:?} Taylor: {e}"))?;
    for row in 0..n {
        close("primal F", out.current[row], point.f[row], 1e-12, 1e-23);
        close("primal Q", out.charge[row], point.q[row], 1e-12, 1e-28);
        let df = point.g[row * n..(row + 1) * n]
            .iter()
            .zip(&direction)
            .map(|(g, d)| g * d)
            .sum();
        let dq = point.c[row * n..(row + 1) * n]
            .iter()
            .zip(&direction)
            .map(|(g, d)| g * d)
            .sum();
        close("F chain", out.current[n + row], df, 1e-9, 1e-20);
        close("Q chain", out.charge[n + row], dq, 1e-9, 1e-25);
    }
    let residual = &artifact.descriptor().residual;
    let g = residual.conductance();
    let c = residual.capacitance();
    for (a, b) in dense(g, &out.conductance[..g.slots()]).iter().zip(&point.g) {
        close("G0", *a, *b, 1e-10, 1e-18);
    }
    for (a, b) in dense(c, &out.capacitance[..c.slots()]).iter().zip(&point.c) {
        close("C0", *a, *b, 1e-10, 1e-28);
    }
    let values = artifact
        .descriptor()
        .parameters
        .iter()
        .map(|p| p.default)
        .collect::<Vec<_>>();
    let rebound = artifact.prepare(&values, TemperatureContext::uniform(330.15))?;
    let duplicate = sample(&artifact, &rebound, &x)?;
    assert_eq!(point.f, duplicate.f);
    assert_eq!(point.q, duplicate.q);
    Ok(())
}

#[test]
fn physical_assembly_derivatives_and_candidate_identity() -> TestResult {
    for revision in REVISIONS {
        for sign in [1., -1.] {
            for (gate, body, series, nqs) in [
                (0, 0, 0, false),
                (1, 1, 1, false),
                (2, 2, 1, true),
                (3, 2, 1, true),
            ] {
                for reverse in [false, true] {
                    check(Case {
                        revision,
                        sign,
                        gate,
                        body,
                        series,
                        nqs,
                        ac_nqs: nqs,
                        thermal: 0,
                        reverse,
                    })?;
                }
            }
        }
    }
    Ok(())
}

fn complex_point(
    artifact: &Artifact<Bsim4Kernel>,
    prepared: &Prepared<Bsim4Kernel>,
    x: &[f64],
    omega: f64,
) -> TestResult<[Vec<f64>; 2]> {
    let pattern = artifact
        .descriptor()
        .residual
        .admittance()
        .ok_or("AC pattern")?;
    let mut real = vec![0.; pattern.slots()];
    let mut imaginary = vec![0.; pattern.slots()];
    artifact.evaluate_ac(
        prepared,
        x,
        omega,
        &mut model_kernel_api::ac::AcPoint {
            real: &mut real,
            imaginary: &mut imaginary,
        },
    )?;
    Ok([dense(pattern, &real), dense(pattern, &imaginary)])
}

#[test]
fn ac_transient_state_is_isolated_and_qs_admittance_is_exact() -> TestResult {
    for revision in REVISIONS {
        for ac_nqs in [false, true] {
            for nqs in [false, true] {
                let case = Case {
                    revision,
                    sign: -1.,
                    gate: 3,
                    body: 2,
                    series: 1,
                    nqs,
                    ac_nqs,
                    thermal: 0,
                    reverse: true,
                };
                let (artifact, prepared) = case.compile()?;
                let mut x = case.coordinates(&artifact);
                let layout = artifact.metadata(&prepared)?.layout;
                if let Some(row) = layout.deficit {
                    x[row] = 0.;
                }
                let reference = sample(&artifact, &prepared, &x)?;
                let [real, imag] = complex_point(&artifact, &prepared, &x, 0.)?;
                let width = x.len();
                for row in 0..width {
                    for col in 0..width {
                        let index = row * width + col;
                        let expected = if layout.deficit == Some(row) || layout.deficit == Some(col)
                        {
                            if row == col { 2. } else { 0. }
                        } else {
                            reference.g[index]
                        };
                        close("zero-frequency G", real[index], expected, 1e-12, 1e-20);
                        assert_eq!(imag[index].to_bits() & !(1 << 63), 0);
                    }
                }
                let omega = 1e11;
                let [real, imag] = complex_point(&artifact, &prepared, &x, omega)?;
                if let Some(row) = layout.deficit {
                    for col in 0..width {
                        close(
                            "isolated deficit row",
                            real[row * width + col],
                            if row == col { 2. } else { 0. },
                            0.,
                            0.,
                        );
                        close(
                            "isolated deficit column",
                            real[col * width + row],
                            if row == col { 2. } else { 0. },
                            0.,
                            0.,
                        );
                        close("isolated deficit imag", imag[row * width + col], 0., 0., 0.);
                        close("isolated deficit imag", imag[col * width + row], 0., 0., 0.);
                    }
                }
                if !nqs && !ac_nqs {
                    for index in 0..width * width {
                        close("QS G", real[index], reference.g[index], 1e-12, 1e-20);
                        close(
                            "QS jC",
                            imag[index],
                            omega * reference.c[index],
                            1e-12,
                            1e-20,
                        );
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn derivative_support_follows_physical_topology_and_analysis() -> TestResult {
    for gate in 0..=3 {
        for body in 0..=2 {
            for nqs in [false, true] {
                for series in 0..=1 {
                    let case = Case {
                        revision: Bsim4Revision::V470,
                        sign: 1.,
                        gate,
                        body,
                        series,
                        nqs,
                        ac_nqs: nqs,
                        thermal: 0,
                        reverse: false,
                    };
                    let (artifact, prepared) = case.compile()?;
                    let layout = artifact.metadata(&prepared)?.layout;
                    let residual = &artifact.descriptor().residual;
                    let g = residual.conductance();
                    let c = residual.capacitance();
                    let y = residual.admittance().ok_or("AC pattern")?;
                    let width = layout.width;
                    for pattern in [g, c, y] {
                        assert_eq!(pattern.width(), width);
                    }
                    if series == 1 {
                        // The external resistor nodes carry no storage.
                        assert!(
                            c.coordinates()
                                .all(|(r, z)| ![0, 2].contains(&r) && ![0, 2].contains(&z))
                        );
                    }
                    if body != 0 {
                        // The external bulk has only local body resistor
                        // branches, never gate or intrinsic storage controls.
                        assert!(g.slot(3, layout.intrinsic[1]).is_none());
                        assert!(c.coordinates().all(|(r, z)| r != 3 && z != 3));
                    }
                    if let Some(row) = layout.deficit {
                        assert!(g.slot(row, row).is_some());
                        assert!(c.slot(row, row).is_some());
                        assert!(y.slot(row, row).is_some());
                        assert!(
                            y.coordinates()
                                .all(|(r, z)| (r != row && z != row) || (r == row && z == row))
                        );
                    }
                    if width > 4 {
                        assert!(g.slots() + c.slots() < 2 * width * width);
                    }
                    let x = case.coordinates(&artifact);
                    sample(&artifact, &prepared, &x)?;
                    complex_point(&artifact, &prepared, &x, 1e9)?;
                }
            }
        }
    }
    Ok(())
}

#[derive(Default)]
struct Noise {
    sources: Vec<(String, f64, Vec<model_kernel_api::noise::Injection>)>,
}
impl model_kernel_api::noise::Sink for Noise {
    fn push(
        &mut self,
        source: model_kernel_api::noise::Source<'_>,
    ) -> model_kernel_api::Result<()> {
        self.sources.push((
            source.name.to_owned(),
            source.density,
            source.injections.to_vec(),
        ));
        Ok(())
    }
}

#[test]
fn native_noise_incidences_and_correlated_pair() -> TestResult {
    for revision in REVISIONS {
        for reverse in [false, true] {
            for thermal in 0..=if revision == Bsim4Revision::V470 {
                2
            } else {
                1
            } {
                let case = Case {
                    revision,
                    sign: 1.,
                    gate: 3,
                    body: 2,
                    series: 1,
                    nqs: false,
                    ac_nqs: false,
                    thermal,
                    reverse,
                };
                let (artifact, prepared) = case.compile()?;
                let x = case.coordinates(&artifact);
                let metadata = artifact.metadata(&prepared)?;
                let [d, g, s, _] = metadata.layout.intrinsic;
                let observations = artifact.noise_observations(&prepared, &x)?;
                let frequency = 1e9;
                let intrinsic = observations.intrinsic.spectrum(frequency)?;
                let mut sink = Noise::default();
                artifact.evaluate_noise(&prepared, &x, frequency, &mut sink)?;
                let get = |name: &str| {
                    sink.sources
                        .iter()
                        .find(|source| source.0 == name)
                        .ok_or_else(|| format!("missing source {name}"))
                };
                let rd = get("rd")?;
                close(
                    "rd PSD",
                    rd.1,
                    4. * 1.380_648_52e-23 * 330.15 * 2. * observations.series_conductances_s[0],
                    1e-14,
                    0.,
                );
                assert_eq!(rd.2[0].row, 0);
                assert_eq!(rd.2[1].row, d);
                let rg = get("rg")?;
                assert_eq!(rg.2[0].row, 1);
                assert_eq!(rg.2[1].row, metadata.layout.overlap_gate);
                let correlated = sink
                    .sources
                    .iter()
                    .filter(|source| source.0 == "corl")
                    .collect::<Vec<_>>();
                assert_eq!(correlated.len(), usize::from(thermal == 2));
                if let Some((_, density, injections)) = correlated.first() {
                    let [drain, source] = if reverse { [s, d] } else { [d, s] };
                    assert_eq!(
                        injections.iter().map(|i| i.row).collect::<Vec<_>>(),
                        [drain, g, source]
                    );
                    close(
                        "correlated drain PSD",
                        density * injections[0].re.powi(2),
                        2. * intrinsic.correlated_drain,
                        1e-14,
                        0.,
                    );
                    close(
                        "correlated gate PSD",
                        density * injections[1].im.powi(2),
                        2. * intrinsic.correlated_gate,
                        1e-14,
                        0.,
                    );
                    assert!(injections[0].re >= 0. && injections[1].im >= 0.);
                }
            }
        }
    }
    Ok(())
}

fn source_fields(fields: Vec<(&str, ParameterValue)>) -> String {
    fields
        .into_iter()
        .filter_map(|(name, value)| match value {
            Real(value) => Some(format!("{name}={value:.17e}")),
            Integer(value) => Some(format!("{name}={value}")),
            _ => None,
        })
        .collect::<Vec<_>>()
        .join(" ")
}

fn node_name(name: &str) -> TestResult<&str> {
    Ok(match name {
        "drain" => "d",
        "gate" => "g",
        "source" => "s",
        "bulk" => "b",
        "drain_prime" => "m1#drain",
        "source_prime" => "m1#source",
        "gate_prime" => "m1#gate",
        "midgate" => "m1#midgate",
        "bulk_prime" => "m1#body",
        "drain_bulk" => "m1#dbody",
        "source_bulk" => "m1#sbody",
        "charge_deficit" => "m1#charge",
        _ => return Err(format!("unknown coordinate {name}").into()),
    })
}

struct NativeSample {
    x: Vec<f64>,
    dc: [f64; 4],
    ac_voltage: [Vec<f64>; 2],
    ac_current: [[f64; 4]; 2],
}

fn native_deck(
    case: Case,
    artifact: &Artifact<Bsim4Kernel>,
    axis: usize,
    frequency: f64,
) -> TestResult<String> {
    use std::fmt::Write as _;
    let polarity = if case.sign > 0. { "nmos" } else { "pmos" };
    let version = case.revision.version();
    let model = source_fields(case.model_fields());
    let instance = source_fields(Case::instance_fields());
    let mut deck = String::from("Native BSIM4 full topology witness\n");
    let values = case.coordinates(artifact);
    for (row, node) in ["d", "g", "s", "b"].into_iter().enumerate() {
        writeln!(
            deck,
            "v{node} {node} 0 {} ac {}",
            values[row],
            usize::from(row == axis)
        )?;
    }
    writeln!(
        deck,
        "m1 d g s b n {instance}\n.model n {polarity} level=54 version={version} {model}\n.options temp=57 tnom=27 gmin=1e-12 reltol=1e-8 abstol=1e-17 vntol=1e-11 bypass=0\n.control\nset num_threads=1\nset numdgt=17"
    )?;
    let nodes = artifact
        .descriptor()
        .equations
        .iter()
        .map(|row| node_name(&row.name))
        .collect::<TestResult<Vec<_>>>()?;
    let save = nodes
        .iter()
        .map(|node| format!("v({node})"))
        .collect::<Vec<_>>()
        .join(" ");
    writeln!(deck, "save {save} i(vd) i(vg) i(vs) i(vb)\nop")?;
    for (row, node) in nodes.iter().enumerate() {
        writeln!(deck, "let dcx{row}=v({node})\nprint dcx{row}")?;
    }
    for (row, node) in ["d", "g", "s", "b"].into_iter().enumerate() {
        writeln!(deck, "let dci{row}=i(v{node})\nprint dci{row}")?;
    }
    writeln!(deck, "ac lin 1 {frequency} {frequency}")?;
    for (row, node) in nodes.iter().enumerate() {
        writeln!(
            deck,
            "let xr{row}=real(v({node}))\nlet xi{row}=imag(v({node}))\nprint xr{row} xi{row}"
        )?;
    }
    for (row, node) in ["d", "g", "s", "b"].into_iter().enumerate() {
        writeln!(
            deck,
            "let ir{row}=real(i(v{node}))\nlet ii{row}=imag(i(v{node}))\nprint ir{row} ii{row}"
        )?;
    }
    deck.push_str("quit\n.endc\n.end\n");
    Ok(deck)
}

fn native_sample(
    case: Case,
    artifact: &Artifact<Bsim4Kernel>,
    axis: usize,
    frequency: f64,
) -> TestResult<NativeSample> {
    use std::{
        collections::BTreeMap,
        io::Write as _,
        process::{Command, Stdio},
    };
    let deck = native_deck(case, artifact, axis, frequency)?;
    let width = artifact.descriptor().equations.len();
    let directory = tempfile::tempdir()?;
    let mut child = Command::new("timeout")
        .current_dir(directory.path())
        .args(["15s", "ngspice", "-b", "-n"])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()?;
    child
        .stdin
        .take()
        .ok_or("missing native stdin")?
        .write_all(deck.as_bytes())?;
    let output = child.wait_with_output()?;
    let stdout = String::from_utf8_lossy(&output.stdout);
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        output.status.success()
            && !stdout.contains("aborted")
            && !stderr.contains("unrecognized parameter"),
        "{deck}\n{stdout}\n{stderr}"
    );
    let observed = stdout
        .lines()
        .filter_map(|line| {
            let (key, value) = line.split_once(" = ")?;
            Some((key.trim(), value.trim().parse::<f64>().ok()?))
        })
        .collect::<BTreeMap<_, _>>();
    let get = |prefix: &str, row| {
        observed
            .get(format!("{prefix}{row}").as_str())
            .copied()
            .ok_or_else(|| format!("missing {prefix}{row}: {stdout}\n{stderr}"))
    };
    let collect = |prefix: &str| {
        (0..width)
            .map(|row| Ok(get(prefix, row)?))
            .collect::<TestResult<Vec<_>>>()
    };
    let currents = |prefix: &str| -> TestResult<[f64; 4]> {
        Ok([
            get(prefix, 0)?,
            get(prefix, 1)?,
            get(prefix, 2)?,
            get(prefix, 3)?,
        ])
    };
    Ok(NativeSample {
        x: collect("dcx")?,
        dc: currents("dci")?,
        ac_voltage: [collect("xr")?, collect("xi")?],
        ac_current: [currents("ir")?, currents("ii")?],
    })
}

fn check_native(case: Case, axis: usize, frequency: f64) -> TestResult<usize> {
    let (artifact, prepared) = case.compile()?;
    let observed = native_sample(case, &artifact, axis, frequency)?;
    let sample = sample(&artifact, &prepared, &observed.x)?;
    let width = observed.x.len();
    let mut count = 0;
    for (row, &current) in sample.f.iter().enumerate() {
        let expected = observed.dc.get(row).map_or(0., |i| -i);
        close(
            &format!("{case:?} native DC row={row}"),
            current,
            expected,
            2e-6,
            1e-10,
        );
        count += 1;
    }
    // V450 has a historical nonphysical native AC derivative. Its DC and
    // isolated pole have separate qualification; don't use the erroneous
    // Newton partial as the independent oracle of the physical Jacobian.
    if case.revision != Bsim4Revision::V450 {
        let [real, imag] = complex_point(
            &artifact,
            &prepared,
            &observed.x,
            std::f64::consts::TAU * frequency,
        )?;
        for row in 0..width {
            let mut actual = [0.; 2];
            for column in 0..width {
                let index = row * width + column;
                let [xr, xi] = [
                    observed.ac_voltage[0][column],
                    observed.ac_voltage[1][column],
                ];
                actual[0] = real[index].mul_add(xr, (-imag[index]).mul_add(xi, actual[0]));
                actual[1] = real[index].mul_add(xi, imag[index].mul_add(xr, actual[1]));
            }
            for (component, value) in actual.into_iter().enumerate() {
                let expected = observed.ac_current[component].get(row).map_or(0., |i| -i);
                close(
                    &format!(
                        "{case:?} native AC row={row} axis={axis} f={frequency:e} component={component}"
                    ),
                    value,
                    expected,
                    2e-6,
                    2e-9,
                );
                count += 1;
            }
        }
    }
    Ok(count)
}

#[test]
#[ignore = "requires independent ngspice 47 on PATH"]
fn native_full_topology_operating_point_and_ac_kcl() -> TestResult {
    let mut count = 0;
    for revision in REVISIONS {
        for sign in [1., -1.] {
            for reverse in [false, true] {
                for (gate, body, series, nqs, ac_nqs) in [
                    (0, 0, 0, false, false),
                    (1, 1, 1, true, false),
                    (2, 2, 1, false, true),
                    (3, 2, 1, true, true),
                ] {
                    let case = Case {
                        revision,
                        sign,
                        gate,
                        body,
                        series,
                        nqs,
                        ac_nqs,
                        thermal: 0,
                        reverse,
                    };
                    for axis in [0, 1, 3] {
                        count += check_native(case, axis, 1e9)?;
                    }
                }
            }
        }
    }
    assert!(count > 2000);
    eprintln!("validated {count} native DC/AC residual components");
    Ok(())
}

#[test]
fn full_order_taylor_local_coordinate_tiles() -> TestResult {
    for revision in REVISIONS {
        let case = Case {
            revision,
            sign: 1.,
            gate: 3,
            body: 2,
            series: 1,
            nqs: true,
            ac_nqs: true,
            thermal: 0,
            reverse: false,
        };
        let (artifact, prepared) = case.compile()?;
        let x = case.coordinates(&artifact);
        let width = x.len();
        let base = sample(&artifact, &prepared, &x)?;
        let direction = (1..=width)
            .map(|row| Ok(f64::from(u32::try_from(row)?) * 1e-5))
            .collect::<TestResult<Vec<_>>>()?;
        let mut previous: Option<[Vec<f64>; 4]> = None;
        for order in [2, 8, 16, 32, 64] {
            let mut coefficients = x.clone();
            coefficients.extend(&direction);
            coefficients.resize(width * (order + 1), 0.);
            let mut buffer = TaylorBuffer::new(artifact.descriptor(), order)?;
            let out = &mut buffer.point();
            artifact
                .evaluate_taylor(
                    &prepared,
                    TaylorInput {
                        order,
                        coefficients: &coefficients,
                    },
                    out,
                )
                .map_err(|error| format!("{revision:?} order={order}: {error}"))?;
            for row in 0..width {
                close("F0", out.current[row], base.f[row], 1e-12, 1e-23);
                close("Q0", out.charge[row], base.q[row], 1e-12, 1e-28);
            }
            if let Some(previous) = &previous {
                for (earlier, later) in previous.iter().zip([
                    &*out.current,
                    &*out.charge,
                    &*out.conductance,
                    &*out.capacitance,
                ]) {
                    for (&a, &b) in earlier.iter().zip(later) {
                        close("capacity/tile invariant", a, b, 2e-10, 1e-28);
                    }
                }
            }
            previous = Some([
                out.current.to_vec(),
                out.charge.to_vec(),
                out.conductance.to_vec(),
                out.capacitance.to_vec(),
            ]);
            assert!(!out.guards.records().is_empty());
        }
    }
    Ok(())
}

#[test]
fn exact_source_revision_binding() -> TestResult {
    use model_kernel_bsim::bsim4::source_model;
    for revision in REVISIONS {
        for level in [14, 54] {
            let model = source_model(
                level,
                300.15,
                &[("VERSION", ParameterValue::Text(revision.version().into()))],
            )?;
            assert_eq!(model.revision(), revision);
        }
    }
    for version in ["4.6", "4.5.1", "4.7.9", "default", "4.8.2"] {
        assert!(
            source_model(
                54,
                300.15,
                &[("version", ParameterValue::Text(version.into()))]
            )
            .is_err()
        );
    }
    assert!(source_model(54, 300.15, &[]).is_err());
    assert!(source_model(54, 300.15, &[("version", Real(4.7))]).is_err());
    assert!(
        source_model(
            8,
            300.15,
            &[("version", ParameterValue::Text("4.7.0".into()))]
        )
        .is_err()
    );
    assert!(
        source_model(
            54,
            300.15,
            &[
                ("version", ParameterValue::Text("4.5.0".into())),
                ("version", ParameterValue::Text("4.7.0".into()))
            ]
        )
        .is_err()
    );
    Ok(())
}

#[test]
fn shared_oxide_edits_are_group_coherent() -> TestResult {
    for revision in [Bsim4Revision::V464, Bsim4Revision::V470] {
        let model = Bsim4ModelDefaults::prepare(
            revision,
            [("mtrlmod", Integer(1)), ("eot", Real(1.5e-9))],
            300.15,
        )?;
        let instances = |last| {
            vec![
                vec![("delvto".to_owned(), Real(0.05))],
                vec![("delvto".to_owned(), Real(last))],
            ]
        };
        let group = Arc::new(Bsim4Group::new(model.clone(), instances(0.2), false)?);
        let artifacts = group.compile(300.15, 1e-12, &[[1; 16], [2; 16]])?;
        let temperature = TemperatureContext::uniform(300.15);
        let (first, _) = &artifacts[0];
        let (last, _) = &artifacts[1];
        // Editing an earlier occurrence cannot change the final extraction.
        first.prepare(&[0.1, 1e-12], temperature)?;
        last.prepare(&[0.2, 1e-12], temperature)?;
        assert!(matches!(
            last.prepare(&[0.1, 1e-12], temperature),
            Err(model_kernel_api::Error::Unsupported(_))
        ));
        // Recompile the model group coherently for an oxide-changing edit.
        let edited = Arc::new(Bsim4Group::new(model, instances(0.1), false)?).compile(
            300.15,
            1e-12,
            &[[3; 16], [4; 16]],
        )?;
        edited[1].0.prepare(&[0.1, 1e-12], temperature)?;
    }
    Ok(())
}

#[test]
fn native_trial_coordinates_preserve_topology_and_exact_loads() -> TestResult {
    use model_kernel_api::trial::{TrialInput, TrialOutcome, TrialPhase};
    for revision in REVISIONS {
        for sign in [1., -1.] {
            for reverse in [false, true] {
                for (gate, body, series, nqs) in [(0, 0, 0, false), (3, 2, 1, true)] {
                    let case = Case {
                        revision,
                        sign,
                        gate,
                        body,
                        series,
                        nqs,
                        ac_nqs: nqs,
                        thermal: 0,
                        reverse,
                    };
                    let (artifact, prepared) = case.compile()?;
                    let metadata = artifact.metadata(&prepared)?;
                    let layout = metadata.layout;
                    let [drain, gate, source, bulk] = layout.intrinsic;
                    let old = case.coordinates(&artifact);
                    let mut output = old.clone();
                    assert_eq!(
                        artifact.linearize_trial(
                            &prepared,
                            TrialInput {
                                proposed: &old,
                                phase: TrialPhase::ColdStart,
                            },
                            &mut output
                        )?,
                        TrialOutcome::Initialized
                    );
                    close(
                        "seed VDS",
                        sign * (output[drain] - output[source]),
                        0.1,
                        0.,
                        1e-14,
                    );
                    close(
                        "seed VGS",
                        sign * (output[gate] - output[source]),
                        sign.mul_add(metadata.physical.threshold_v, 0.1),
                        0.,
                        1e-14,
                    );
                    close("seed VBS", output[bulk], output[source], 0., 1e-14);
                    if let Some(deficit) = layout.deficit {
                        assert_eq!(output[deficit].to_bits(), 0_f64.to_bits());
                    }

                    assert_eq!(
                        artifact.linearize_trial(
                            &prepared,
                            TrialInput {
                                proposed: &old,
                                phase: TrialPhase::Newton { previous: &old },
                            },
                            &mut output
                        )?,
                        TrialOutcome::Exact
                    );
                    assert_eq!(
                        old.iter().map(|x| x.to_bits()).collect::<Vec<_>>(),
                        output.iter().map(|x| x.to_bits()).collect::<Vec<_>>()
                    );

                    let mut raw = old.clone();
                    raw[gate] += sign * 30.;
                    raw[drain] += sign * if reverse { -20. } else { 20. };
                    raw[bulk] += sign * 10.;
                    assert_eq!(
                        artifact.linearize_trial(
                            &prepared,
                            TrialInput {
                                proposed: &raw,
                                phase: TrialPhase::Newton { previous: &old },
                            },
                            &mut output
                        )?,
                        TrialOutcome::Limited
                    );
                    assert!(output.iter().all(|v| v.is_finite()));
                    assert!(output[gate].abs() < raw[gate].abs());
                    assert!(output[drain].abs() < raw[drain].abs());
                    assert_eq!(
                        artifact.linearize_trial(
                            &prepared,
                            TrialInput {
                                proposed: &raw,
                                phase: TrialPhase::Exact,
                            },
                            &mut output
                        )?,
                        TrialOutcome::Exact
                    );
                    assert_eq!(
                        raw.iter().map(|x| x.to_bits()).collect::<Vec<_>>(),
                        output.iter().map(|x| x.to_bits()).collect::<Vec<_>>()
                    );
                }
            }
        }
    }
    Ok(())
}
