use ParameterValue::{Flag, Integer, Real};
use model_compact_intrinsic::{
    BoundParameters, ModelVariant, ParameterScope, ParameterValue, PreparedBsimSoiModel,
    prepare_bsim_soi_model,
};
use model_kernel_api::{
    Artifact, EquationKind, PointBuffer, Prepared, TemperatureContext,
    noise::{Sink, Source},
};
use model_kernel_bsim::soi::{BsimSoiGroup, BsimSoiKernel, Instance};
use std::sync::Arc;

type TestResult<T = ()> = Result<T, Box<dyn std::error::Error>>;
type NativeCase = (bool, i32, i32, i32, bool, usize, usize);

fn model(
    pmos: bool,
    soi: i32,
    cap: i32,
    heat: bool,
    rg: i32,
    rb: i32,
    rd: i32,
) -> TestResult<Arc<PreparedBsimSoiModel>> {
    let s = if pmos { -1. } else { 1. };
    Ok(Arc::new(prepare_bsim_soi_model(
        &BoundParameters::bind(
            ModelVariant::BsimSoi,
            ParameterScope::Model,
            [
                ("pmos", Flag(pmos)),
                ("soimod", Integer(soi)),
                ("fdmod", Integer(1)),
                ("capmod", Integer(cap)),
                ("shmod", Integer(i32::from(heat))),
                ("rgatemod", Integer(rg)),
                ("rbodymod", Integer(rb)),
                ("rdsmod", Integer(rd)),
                ("tsi", Real(3e-8)),
                ("tbox", Real(1e-7)),
                ("nch", Real(1.7e17)),
                ("nsub", Real(6e16)),
                ("ngate", Real(1e20)),
                ("tox", Real(3e-9)),
                ("k1", Real(0.53)),
                ("k2", Real(-0.02)),
                ("vfb", Real(-0.8)),
                ("vth0", Real(s * 0.55)),
                ("rth0", Real(0.005)),
                ("cth0", Real(1e-6)),
                ("rsh", Real(32.)),
                ("rshg", Real(100.)),
                ("xgw", Real(1e-7)),
                ("xgl", Real(2e-8)),
                ("ngcon", Real(1.)),
                ("xrcrg1", Real(8.)),
                ("xrcrg2", Real(1.2)),
                ("rbody", Real(1e-5)),
                ("rhalo", Real(1000.)),
                ("rbsh", Real(120.)),
                ("rbdb", Real(300.)),
                ("rbsb", Real(500.)),
                ("igcmod", Integer(1)),
                ("igbmod", Integer(1)),
                ("aigc", Real(0.012)),
                ("bigc", Real(0.002)),
                ("cigc", Real(0.12)),
                ("aigsd", Real(0.013)),
                ("bigsd", Real(0.003)),
                ("cigsd", Real(0.14)),
                ("isdif", Real(10.)),
                ("iddif", Real(20.)),
                ("kf", Real(1e-27)),
                ("fnoimod", Integer(0)),
                ("tnoimod", Integer(0)),
            ],
        )?,
        300.15,
    )?))
}

fn instance(count: u8, thermal: bool, length: f64) -> TestResult<Instance> {
    let mut parameters = BoundParameters::bind(
        ModelVariant::BsimSoi,
        ParameterScope::Instance,
        [
            ("l", Real(length)),
            ("w", Real(4e-6)),
            ("nf", Real(2.)),
            ("nseg", Real(2.)),
            ("m", Real(2.3)),
            ("pd", Real(4e-6)),
            ("ps", Real(4e-6)),
            ("nrd", Real(1.2)),
            ("nrs", Real(0.8)),
            ("nrb", Real(1.2)),
        ],
    )?;
    if thermal {
        parameters.assign("tnodeout", Flag(true))?;
    }
    Ok(Instance {
        parameters,
        terminal_count: count,
        geometry_scale: 1.,
    })
}

struct Sample {
    f: Vec<f64>,
    q: Vec<f64>,
    g: Vec<f64>,
    c: Vec<f64>,
    contributions: Vec<f64>,
    tolerances: Vec<model_kernel_api::residual::AbsoluteTolerance>,
}
fn sample(
    a: &Artifact<BsimSoiKernel>,
    p: &Prepared<BsimSoiKernel>,
    x: &[f64],
) -> TestResult<Sample> {
    let mut buf = PointBuffer::new(a.descriptor())?;
    let mut point = buf.point();
    a.evaluate(p, x, &mut point)?;
    Ok(Sample {
        f: point.current.to_vec(),
        q: point.charge.to_vec(),
        g: point.conductance.to_vec(),
        c: point.capacitance.to_vec(),
        contributions: point.residual.values.to_vec(),
        tolerances: point.residual.tolerances.to_vec(),
    })
}
fn close(a: f64, b: f64, rel: f64, abs: f64, context: impl std::fmt::Debug) {
    assert!(
        (a - b).abs() <= rel.mul_add(a.abs().max(b.abs()), abs),
        "{context:?}: {a:e} vs {b:e}"
    );
}
fn coordinates(a: &Artifact<BsimSoiKernel>, pmos: bool, reverse: bool) -> Vec<f64> {
    let s = if pmos { -1. } else { 1. };
    a.descriptor()
        .equations
        .iter()
        .map(|row| {
            let d = if reverse { -0.45 } else { 0.65 };
            let v = match row.name.as_str() {
                "drain" => d + 0.01,
                "drain_prime" => d,
                "source" => -0.005,
                "gate" => 1.25,
                "gate_prime" => 1.2,
                "gate_mid" => 1.23,
                "backgate" => 0.12,
                "contact" => -0.65,
                "body" | "body_internal" => -0.67,
                "drain_body" => -0.66,
                "source_body" => -0.68,
                _ => 0.,
            };
            if row.kind == EquationKind::Thermal {
                25.
            } else {
                s * v
            }
        })
        .collect()
}

#[derive(Default)]
struct Sources(Vec<(String, f64)>);
impl Sink for Sources {
    fn push(&mut self, source: Source<'_>) -> model_kernel_api::Result<()> {
        assert_eq!(source.injections.len(), 2);
        assert_ne!(source.injections[0].row, source.injections[1].row);
        self.0.push((source.name.into(), source.density));
        Ok(())
    }
}

#[test]
fn assembled_jacobians_conserve_across_topologies() -> TestResult {
    for pmos in [false, true] {
        for soi in 0..=2 {
            for cap in 2..=3 {
                for (count, flag) in [
                    (4, false),
                    (5, false),
                    (5, true),
                    (6, false),
                    (6, true),
                    (7, true),
                ] {
                    for (heat, rg, rb, rd) in [
                        (false, 0, 0, 0),
                        (true, 1, 1, 0),
                        (true, 2, 0, 1),
                        (true, 3, 1, 1),
                    ] {
                        let context = (pmos, soi, cap, count, flag, heat, rg, rb, rd);
                        let group = BsimSoiGroup::new(
                            model(pmos, soi, cap, heat, rg, rb, rd)?,
                            vec![instance(count, flag, 5e-7)?],
                        )?;
                        let a = group.artifact(0, 1e-12, [1; 16])?;
                        let p =
                            a.prepare(&group.defaults(1e-12), TemperatureContext::uniform(300.15))?;
                        for reverse in [false, true] {
                            let x = coordinates(&a, pmos, reverse);
                            let base = sample(&a, &p, &x)
                                .map_err(|e| format!("{context:?} {reverse}: {e}"))?;
                            let n = x.len();
                            let mut shift = x.clone();
                            for (v, row) in shift.iter_mut().zip(&a.descriptor().equations) {
                                if row.kind == EquationKind::Electrical {
                                    *v += 0.75;
                                }
                            }
                            let moved = sample(&a, &p, &shift)?;
                            for i in 0..n {
                                close(
                                    base.f[i],
                                    moved.f[i],
                                    1e-10,
                                    1e-14,
                                    (context, reverse, i, "gauge F"),
                                );
                                close(
                                    base.q[i],
                                    moved.q[i],
                                    1e-10,
                                    1e-24,
                                    (context, reverse, i, "gauge Q"),
                                );
                            }
                            for col in 0..n {
                                let step = if a.descriptor().equations[col].kind
                                    == EquationKind::Thermal
                                {
                                    1e-3
                                } else {
                                    1e-6
                                };
                                let mut plus = x.clone();
                                plus[col] += step;
                                let mut minus = x.clone();
                                minus[col] -= step;
                                let hi = sample(&a, &p, &plus)?;
                                let lo = sample(&a, &p, &minus)?;
                                for row in 0..n {
                                    close(
                                        base.g[row * n + col],
                                        (hi.f[row] - lo.f[row]) / (2. * step),
                                        3e-4,
                                        2e-10,
                                        (context, reverse, row, col, "G"),
                                    );
                                    close(
                                        base.c[row * n + col],
                                        (hi.q[row] - lo.q[row]) / (2. * step),
                                        3e-4,
                                        2e-20,
                                        (context, reverse, row, col, "C"),
                                    );
                                }
                            }
                            let mut sources = Sources::default();
                            a.evaluate_noise(&p, &x, 1e3, &mut sources)?;
                            assert!(
                                sources
                                    .0
                                    .iter()
                                    .any(|(name, density)| name == "id" && *density > 0.)
                            );
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn group_candidate_replays_and_does_not_mutate_reference() -> TestResult {
    let model = model(false, 0, 3, true, 3, 1, 1)?;
    let group = BsimSoiGroup::new(
        Arc::clone(&model),
        vec![instance(7, true, 5e-7)?, instance(7, true, 8e-7)?],
    )?;
    let a = group.artifact(0, 1e-12, [2; 16])?;
    let defaults = group.defaults(1e-12);
    let original = a.prepare(&defaults, TemperatureContext::uniform(300.15))?;
    let x = coordinates(&a, false, false);
    let before = sample(&a, &original, &x)?;
    let mut edit = defaults.clone();
    let second_l = a
        .descriptor()
        .parameters
        .iter()
        .position(|s| s.name == "i1_l")
        .ok_or("length")?;
    edit[second_l] = 1.2e-6;
    let candidate = a.prepare(&edit, TemperatureContext::uniform(300.15))?;
    let updated = sample(&a, &candidate, &x)?;
    let independent = BsimSoiGroup::new(
        model,
        vec![instance(7, true, 5e-7)?, instance(7, true, 1.2e-6)?],
    )?;
    let b = independent.artifact(0, 1e-12, [3; 16])?;
    let rebuilt = b.prepare(
        &independent.defaults(1e-12),
        TemperatureContext::uniform(300.15),
    )?;
    let expected = sample(&b, &rebuilt, &x)?;
    assert_eq!(updated.f, expected.f);
    assert_eq!(updated.q, expected.q);
    assert_eq!(updated.g, expected.g);
    assert_eq!(updated.c, expected.c);
    assert_eq!(before.f, sample(&a, &original, &x)?.f);
    assert_eq!(before.q, sample(&a, &original, &x)?.q);
    let mut structural = defaults;
    let rg = a
        .descriptor()
        .parameters
        .iter()
        .position(|s| s.name == "i0_rgatemod")
        .ok_or("rgatemod")?;
    structural[rg] = 0.;
    assert!(
        a.prepare(&structural, TemperatureContext::uniform(300.15))
            .is_err()
    );
    Ok(())
}

fn native_card(fixture: &str) -> TestResult<Vec<(&str, ParameterValue)>> {
    let card = fixture
        .lines()
        .find_map(|line| line.strip_prefix("# model-card "))
        .ok_or("native model card")?;
    card.split_whitespace()
        .map(|assignment| -> TestResult<(&str, ParameterValue)> {
            let (name, value) = assignment.split_once('=').ok_or("model assignment")?;
            let spec = ModelVariant::BsimSoi
                .parameter(ParameterScope::Model, name)
                .ok_or("model slot")?;
            let value = if matches!(spec.kind, model_compact_intrinsic::ParameterType::Integer) {
                Integer(value.parse()?)
            } else {
                Real(value.parse()?)
            };
            Ok((name, value))
        })
        .collect::<TestResult<Vec<_>>>()
}

type NativePoint = (bool, i32, i32, i32, bool, usize);
type NativeGradients = std::collections::BTreeMap<NativePoint, [f64; 5]>;

fn native_charge_gradients() -> TestResult<NativeGradients> {
    let mut gradients = NativeGradients::new();
    let fixture = include_str!("fixtures/bsimsoi-intrinsic-charge-gradients-ngspice47.txt");
    for line in fixture.lines().filter(|line| !line.starts_with('#')) {
        let fields = line.split_whitespace().collect::<Vec<_>>();
        assert_eq!(fields.len(), 11);
        let key = (
            fields[0] == "1",
            fields[1].parse()?,
            fields[2].parse()?,
            fields[3].parse()?,
            fields[4] == "1",
            fields[5].parse()?,
        );
        let values = fields[6..]
            .iter()
            .map(|value| value.parse::<f64>())
            .collect::<Result<Vec<_>, _>>()?;
        let values: [f64; 5] = values.try_into().map_err(|_| "intrinsic gradient width")?;
        assert!(gradients.insert(key, values).is_none());
    }
    assert_eq!(gradients.len(), 120);
    Ok(gradients)
}

/// The clamped native circuit is a valid oracle except for two documented
/// defects in its analytical capacitance stamp. Correct the reference using
/// independent finite differences of *native* charge values, never Rust values.
fn physical_native_capacitance(
    native: f64,
    case: NativeCase,
    gradients: &NativeGradients,
) -> TestResult<f64> {
    let (pmos, soi, cap, heat, reverse, axis, row) = case;
    if soi != 0 && (axis == 3 || (axis == 5 && soi != 2)) {
        // B4SOIacLoad hard-codes xcgeb=-GEoverlapCap and calculates
        // the normalized source/backgate column by conservation with that
        // intrinsic contribution omitted. It also puts the missing gate/E
        // derivative in the gate/body column (when the body exists).
        let intrinsic_gate_e = gradients
            .get(&(pmos, soi, cap, heat, reverse, 3))
            .ok_or("native backgate gradient")?[1];
        let correction = if axis == 3 {
            intrinsic_gate_e
        } else {
            -intrinsic_gate_e
        };
        let normalized_source = if reverse { 0 } else { 2 };
        return Ok(if row == 1 {
            native + correction
        } else if row == normalized_source {
            native - correction
        } else {
            native
        });
    }
    if cap == 2 && heat != 0 && soi != 2 && axis == 6 {
        // B4SOIload computes dqbulk/dT with dAbulk/dT instead of
        // dAbulkCV/dT. This fixture has zero sidewall temperature
        // coefficients; reverse-junction diffusion storage contributes below
        // the original absolute capacitance tolerance. Direct native charge
        // differences supply the body and normalized drain derivatives.
        let gradient = gradients
            .get(&(pmos, soi, cap, heat, reverse, 6))
            .ok_or("native thermal gradient")?;
        let normalized_drain = if reverse { 2 } else { 0 };
        if row == normalized_drain {
            return Ok(gradient[row]);
        }
        if row == 5 {
            return Ok(gradient[4]);
        }
    }
    Ok(native)
}

fn native_artifact(
    raw_card: &[(&str, ParameterValue)],
    pmos: bool,
    soi: i32,
    cap: i32,
    heat: i32,
) -> TestResult<(Arc<Artifact<BsimSoiKernel>>, Prepared<BsimSoiKernel>)> {
    let model = Arc::new(prepare_bsim_soi_model(
        &BoundParameters::bind(
            ModelVariant::BsimSoi,
            ParameterScope::Model,
            raw_card.iter().cloned().chain([
                ("pmos", Flag(pmos)),
                ("soimod", Integer(soi)),
                ("fdmod", Integer(1)),
                ("capmod", Integer(cap)),
                ("shmod", Integer(heat)),
                ("vth0", Real(if pmos { -0.55 } else { 0.55 })),
            ]),
        )?,
        300.15,
    )?);
    let mut raw = instance(7, true, 5e-7)?;
    raw.parameters.assign("nrd", Real(0.))?;
    raw.parameters.assign("nrs", Real(0.))?;
    let model_group = BsimSoiGroup::new(model, vec![raw])?;
    let artifact = model_group.artifact(0, 1e-18, [4; 16])?;
    let prepared = artifact.prepare(
        &model_group.defaults(1e-18),
        TemperatureContext::uniform(300.15),
    )?;
    Ok((artifact, prepared))
}

#[test]
fn native_clamped_terminal_residual_and_admittance() -> TestResult {
    let fixture = include_str!("fixtures/bsimsoi-clamped-ngspice47.txt");
    let raw_card = native_card(fixture)?;
    let gradients = native_charge_gradients()?;
    let mut count = 0;
    let mut mismatches = Vec::new();
    let mut compare =
        |actual: f64, expected: f64, relative: f64, absolute: f64, context: (NativeCase, &str)| {
            if !actual.is_finite()
                || !expected.is_finite()
                || (actual - expected).abs()
                    > relative.mul_add(actual.abs().max(expected.abs()), absolute)
            {
                mismatches.push(format!("{context:?}: {actual:e} vs {expected:e}"));
            }
        };
    let mut group = None;
    for line in fixture.lines().filter(|line| !line.starts_with('#')) {
        let values = line.split_whitespace().collect::<Vec<_>>();
        assert_eq!(values.len(), 34);
        let pmos = values[0] == "1";
        let soi = values[1].parse::<i32>()?;
        let cap = values[2].parse::<i32>()?;
        let heat = values[3].parse::<i32>()?;
        let reverse = values[4] == "1";
        let excite = values[5].parse::<usize>()?;
        if excite == 0 {
            let (artifact, prepared) = native_artifact(&raw_card, pmos, soi, cap, heat)?;
            group = Some((artifact, prepared));
        }
        let (a, p) = group.as_ref().ok_or("native fixture group")?;
        let data = values[6..]
            .iter()
            .map(|value| value.parse::<f64>())
            .collect::<Result<Vec<_>, _>>()?;
        let x = data[..7].to_vec();
        let point = sample(a, p, &x)?;
        assert_eq!(point.f.len(), 7);
        for row in 0..7 {
            let context = (pmos, soi, cap, heat, reverse, excite, row);
            compare(point.f[row], -data[7 + row], 3e-5, 2e-13, (context, "DC"));
            // Native current-source signs are opposite to residual signs.
            compare(
                point.g[row * 7 + excite],
                -data[14 + 2 * row],
                3e-4,
                2e-10,
                (context, "AC real"),
            );
            compare(
                point.c[row * 7 + excite],
                physical_native_capacitance(
                    -data[15 + 2 * row] / (2. * std::f64::consts::PI * 1e6),
                    context,
                    &gradients,
                )?,
                3e-4,
                2e-20,
                (context, "AC imaginary"),
            );
        }
        count += 1;
    }
    assert_eq!(count, 336);
    assert!(
        mismatches.is_empty(),
        "{} native mismatches:\n{}",
        mismatches.len(),
        mismatches.join("\n")
    );
    Ok(())
}

#[test]
fn homogeneous_batch_replacements_are_transactional() -> TestResult {
    use model_kernel_api::batch::{BatchOutput, LaneUpdate, PreparedTile};
    let group = BsimSoiGroup::new(
        model(false, 0, 3, true, 3, 1, 1)?,
        vec![instance(7, true, 5e-7)?, instance(7, true, 8e-7)?],
    )?;
    let artifact = group.artifact(0, 1e-12, [5; 16])?;
    let defaults = group.defaults(1e-12);
    let mut changed = defaults.clone();
    let slot = |name| {
        artifact
            .descriptor()
            .parameters
            .iter()
            .position(|p| p.name == name)
            .ok_or("missing group parameter")
    };
    changed[slot("i0_w")?] *= 1.5;
    changed[slot("i1_l")?] *= 1.5;
    let mut invalid = changed.clone();
    invalid[slot("i1_l")?] = -1.;
    let mut tile = PreparedTile::new(
        &artifact,
        &[
            (&defaults, TemperatureContext::uniform(300.15)),
            (&defaults, TemperatureContext::uniform(300.15)),
        ],
    )?;
    let x = coordinates(&artifact, false, false);
    let n = x.len();
    let xy = [x.as_slice(), x.as_slice()].concat();
    let mut out = BatchOutput::new(artifact.descriptor(), 2)?;
    tile.evaluate(&xy, &mut out)?;
    let snapshot = |out: &BatchOutput| {
        [
            &out.current,
            &out.charge,
            &out.conductance,
            &out.capacitance,
            &out.residual,
        ]
        .map(|v| v.iter().map(|v| v.to_bits()).collect::<Vec<_>>())
    };
    let before = snapshot(&out);
    let tolerances = out.tolerances.clone();
    let updates = [
        LaneUpdate {
            lane: 0,
            values: &changed,
            temperature: TemperatureContext {
                reference_kelvin: 300.15,
                ambient_rise: 10.,
            },
        },
        LaneUpdate {
            lane: 1,
            values: &invalid,
            temperature: TemperatureContext::uniform(300.15),
        },
    ];
    assert!(tile.stage_replacements(&artifact, &updates).is_err());
    tile.evaluate(&xy, &mut out)?;
    assert_eq!(snapshot(&out), before);
    assert_eq!(out.tolerances, tolerances);
    drop(tile.stage_replacements(&artifact, &updates[..1])?);
    tile.evaluate(&xy, &mut out)?;
    assert_eq!(snapshot(&out), before);
    assert_eq!(out.tolerances, tolerances);
    tile.stage_replacements(&artifact, &updates[..1])?.commit();
    tile.evaluate(&xy, &mut out)?;
    let expected = sample(
        &artifact,
        &artifact.prepare(
            &changed,
            TemperatureContext {
                reference_kelvin: 300.15,
                ambient_rise: 10.,
            },
        )?,
        &x,
    )?;
    let after = snapshot(&out);
    let sizes = [
        n,
        n,
        n * n,
        n * n,
        artifact.descriptor().residual.terms().len(),
    ];
    for (field, expected) in [
        expected.f,
        expected.q,
        expected.g,
        expected.c,
        expected.contributions,
    ]
    .iter()
    .enumerate()
    {
        let size = sizes[field];
        assert_eq!(
            &after[field][..size],
            expected.iter().map(|v| v.to_bits()).collect::<Vec<_>>()
        );
        assert_eq!(&after[field][size..], &before[field][size..]);
    }
    assert_eq!(&out.tolerances[..n], expected.tolerances);
    assert_eq!(&out.tolerances[n..], &tolerances[n..]);
    assert_ne!(&after[0][..n], &before[0][..n]);
    Ok(())
}

#[test]
fn native_clamped_transient_storage() -> TestResult {
    let fixture = include_str!("fixtures/bsimsoi-transient-ngspice47.txt");
    let card = native_card(fixture)?;
    let mut group = None;
    let mut groups = 0;
    let mut count = 0;
    let mut failures = [0; 3];
    let mut max_error = [0_f64; 3];
    let mut max_ratio = [0_f64; 3];
    let heated_pmos = |line: &str| {
        let mut fields = line.split_whitespace();
        fields.next() == Some("1") && fields.nth(2) == Some("1")
    };
    let corrected = include_str!("fixtures/bsimsoi-transient-corrected-ngspice47.txt");
    for line in fixture
        .lines()
        .filter(|l| !l.starts_with('#') && !heated_pmos(l))
        .chain(corrected.lines().filter(|l| !l.starts_with('#')))
    {
        let fields = line.split_whitespace().collect::<Vec<_>>();
        assert_eq!(fields.len(), 28);
        let key = (
            fields[0] == "1",
            fields[1].parse::<i32>()?,
            fields[2].parse::<i32>()?,
            fields[3].parse::<i32>()?,
            fields[4] == "1",
        );
        if group
            .as_ref()
            .is_none_or(|(previous, _, _)| *previous != key)
        {
            let (a, p) = native_artifact(&card, key.0, key.1, key.2, key.3)?;
            group = Some((key, a, p));
            groups += 1;
        }
        let (_, a, p) = group.as_ref().ok_or("missing native transient group")?;
        let data = fields[5..]
            .iter()
            .map(|value| value.parse::<f64>())
            .collect::<Result<Vec<_>, _>>()?;
        let dt = data[1] - data[0];
        assert!(dt > 0.);
        let previous = &data[2..9];
        let current = &data[9..16];
        let old = sample(a, p, previous)?;
        let new = sample(a, p, current)?;
        let mode = usize::try_from(key.1)?;
        for (i, &expected) in data[16..].iter().enumerate() {
            let storage = (new.q[i] - old.q[i]) / dt;
            let actual = new.f[i] + storage;
            let scale = expected.abs().max(new.f[i].abs()).max(storage.abs());
            let roundoff = 64. * f64::EPSILON * new.q[i].abs().max(old.q[i].abs()) / dt;
            let tolerance = 5e-5f64.mul_add(scale, 1e-11 + roundoff);
            let error = (actual - expected).abs();
            let ratio = error / tolerance;
            if error > tolerance {
                failures[mode] += 1;
                if failures[mode] <= 6 || ratio > max_ratio[mode] {
                    eprintln!(
                        "{key:?} time={:e} dt={dt:e} row={i} F={:e} dQdt={storage:e} actual={actual:e} expected={expected:e} tolerance={tolerance:e}",
                        data[1], new.f[i]
                    );
                }
            }
            max_error[mode] = max_error[mode].max(error);
            max_ratio[mode] = max_ratio[mode].max(ratio);
        }
        count += 1;
    }
    eprintln!(
        "BSIMSOI transient groups {groups} pairs {count} failures {failures:?} max_error {max_error:?} max_ratio {max_ratio:?}"
    );
    assert_eq!(groups, 48);
    assert_eq!(count, 6144);
    assert_eq!(failures, [0; 3]);
    Ok(())
}

#[test]
fn shared_reference_preserves_sub_ulp_heat_and_energy() -> TestResult {
    use model_compact_intrinsic::{BsimSoiInstanceInput, prepare_bsim_soi_setup};
    use model_kernel_api::batch::{BatchOutput, PreparedTile};
    use model_kernel_api::residual::Incidence;
    for pmos in [false, true] {
        let model = model(pmos, 0, 3, true, 0, 0, 0)?;
        let raw = instance(7, true, 5e-7)?;
        let setup = prepare_bsim_soi_setup(
            &model,
            &[BsimSoiInstanceInput {
                parameters: &raw.parameters,
                terminal_count: raw.terminal_count,
                geometry_scale: raw.geometry_scale,
            }],
        )?;
        let group = BsimSoiGroup::new(model, vec![raw])?;
        let artifact = group.artifact(0, 1e-18, [55; 16])?;
        let defaults = group.defaults(1e-18);
        let row = artifact
            .descriptor()
            .equations
            .iter()
            .position(|e| e.kind == EquationKind::Thermal)
            .ok_or("thermal row")?;
        let heat = artifact
            .descriptor()
            .residual
            .terms()
            .iter()
            .position(|term| *term == Incidence::Owned { row })
            .ok_or("conducted heat term")?;
        for reference_kelvin in [233.15, 300.15, 398.15] {
            for (ambient_rise, delta) in [(0., 1e-22), (2_f64.powi(-30), 2_f64.powi(-60))] {
                let temperature = TemperatureContext {
                    reference_kelvin,
                    ambient_rise,
                };
                let prepared = artifact.prepare(&defaults, temperature)?;
                let mut x = coordinates(&artifact, pmos, false);
                x[row] = ambient_rise + delta;
                assert_eq!((x[row] - ambient_rise).to_bits(), delta.to_bits());
                assert_eq!(
                    (reference_kelvin + x[row]).to_bits(),
                    temperature.ambient_kelvin().to_bits()
                );
                let point = sample(&artifact, &prepared, &x)?;
                let network = setup
                    .prepare_temperature(0, temperature.ambient_kelvin())?
                    .network()
                    .ok_or("active thermal network")?;
                let energy = network.heat_capacity * delta;
                assert!(energy > 0.);
                assert_eq!(point.q[row].to_bits(), energy.to_bits());
                let conducted = point.contributions[heat];
                assert!(conducted > 0.);
                assert_eq!(conducted.to_bits(), (network.conductance * delta).to_bits());
                let tile = PreparedTile::new(&artifact, &[(&defaults, temperature)])?;
                let mut batch = BatchOutput::new(artifact.descriptor(), 1)?;
                tile.evaluate(&x, &mut batch)?;
                assert_eq!(batch.charge[row].to_bits(), energy.to_bits());
                assert_eq!(batch.residual[heat].to_bits(), conducted.to_bits());
                x[row] = ambient_rise;
                let zero = sample(&artifact, &prepared, &x)?;
                assert_eq!(zero.q[row].abs().to_bits(), 0);
                assert_eq!(zero.contributions[heat].abs().to_bits(), 0);
            }
        }
    }
    Ok(())
}
