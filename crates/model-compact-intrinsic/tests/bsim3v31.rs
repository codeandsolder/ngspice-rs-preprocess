use ParameterValue::{Integer, Real};
use model_compact_intrinsic::{
    BoundParameters, ModelVariant, MosPolarity, ParameterScope, ParameterType, ParameterValue,
    bsim3v31::ModelDefaults,
};

type TestResult = Result<(), Box<dyn std::error::Error>>;

fn prepare(
    input: &[(&str, ParameterValue)],
    polarity: MosPolarity,
) -> Result<ModelDefaults, model_compact_intrinsic::bsim3v33::Error> {
    let source = BoundParameters::bind(
        ModelVariant::Bsim3V1,
        ParameterScope::Model,
        input.iter().cloned(),
    )?;
    ModelDefaults::prepare(&source, polarity, 300.15, "3.1")
}

fn check_native(model: &ModelDefaults, fixture: &str) -> TestResult {
    let mut differences = Vec::new();
    let mut count = 0;
    for line in fixture.lines() {
        let (name, value) = line.split_once('\t').ok_or("malformed native witness")?;
        let expected = value.parse::<f64>()?;
        let actual = model
            .get(name)
            .ok_or_else(|| format!("unrepresented {name}"))?;
        let tolerance = 2e-14 * actual.abs().max(expected.abs());
        if !actual.is_finite() || (actual - expected).abs() > tolerance {
            differences.push(format!(
                "{name}: actual {actual:.17e}, expected {expected:.17e}"
            ));
        }
        count += 1;
    }
    assert_eq!(count, 364);
    assert!(differences.is_empty(), "{}", differences.join("\n"));
    Ok(())
}

#[test]
fn native_model_default_witnesses() -> TestResult {
    for (polarity, fixture) in [
        (
            MosPolarity::Nmos,
            include_str!("fixtures/bsim3v31/default-n.tsv"),
        ),
        (
            MosPolarity::Pmos,
            include_str!("fixtures/bsim3v31/default-p.tsv"),
        ),
    ] {
        let model = prepare(&[("version", Real(3.1))], polarity)?;
        check_native(&model, fixture)?;
        assert_eq!(model.get("capmod"), Some(2.));
        assert_eq!(model.get("version"), Some(3.1));
        for spec in ModelVariant::Bsim3V1.parameters(ParameterScope::Model) {
            if matches!(spec.kind, ParameterType::Real | ParameterType::Integer) {
                assert!(
                    model.get(spec.name).is_some(),
                    "unrepresented {}",
                    spec.name
                );
                assert_eq!(model.is_given(spec.name), spec.name == "version");
            }
        }
        for unavailable in ["toxm", "acnqsmod", "noff", "alpha1", "llc"] {
            assert_eq!(model.get(unavailable), None);
            assert!(!model.is_given(unavailable));
        }
    }
    Ok(())
}

#[test]
fn native_explicit_model_witnesses() -> TestResult {
    let nmos = prepare(
        &[
            ("version", Real(3.1)),
            ("tox", Real(9e-9)),
            ("mobmod", Integer(3)),
            ("capmod", Integer(1)),
            ("tnom", Real(55.)),
            ("drout", Real(0.8)),
            ("lint", Real(2e-9)),
            ("wint", Real(5e-9)),
            ("dlc", Real(10e-9)),
            ("cgsl", Real(1e-10)),
            ("cjsw", Real(8e-10)),
            ("pbsw", Real(0.9)),
            ("mjsw", Real(0.4)),
            ("nch", Real(2e23)),
            ("ngate", Real(5e25)),
            ("lnch", Real(3e20)),
            ("lngate", Real(4e23)),
            ("vth0", Real(0.6)),
            ("vtho", Real(0.65)),
        ],
        MosPolarity::Nmos,
    )?;
    check_native(&nmos, include_str!("fixtures/bsim3v31/explicit-n.tsv"))?;
    assert!(nmos.is_given("vth0") && nmos.is_given("vtho"));
    assert!(!nmos.is_given("dsub"));
    let pmos = prepare(
        &[
            ("version", Real(3.1)),
            ("tox", Real(12e-9)),
            ("mobmod", Integer(2)),
            ("capmod", Integer(0)),
            ("tnom", Real(10.)),
            ("drout", Real(0.4)),
            ("lint", Real(1e-9)),
            ("wint", Real(3e-9)),
            ("dwc", Real(10e-9)),
            ("cgdo", Real(2e-10)),
            ("cf", Real(7e-11)),
        ],
        MosPolarity::Pmos,
    )?;
    check_native(&pmos, include_str!("fixtures/bsim3v31/explicit-p.tsv"))?;
    Ok(())
}

#[test]
fn source_selection_and_numeric_setters_are_distinct() -> TestResult {
    let source = BoundParameters::bind(
        ModelVariant::Bsim3V1,
        ParameterScope::Model,
        [
            ("version", Real(3.1)),
            ("version", Real(3.3)),
            ("nqsmod", Integer(9)),
            ("hdif", Real(0.)),
        ],
    )?;
    for first in ["3.1", "3.1.0", "3.1.9"] {
        let model = ModelDefaults::prepare(&source, MosPolarity::Nmos, 300.15, first)?;
        assert_eq!(model.get("version"), Some(3.3));
        assert_eq!(model.get("nqsmod"), Some(9.));
        assert!(model.is_given("hdif"));
        assert_eq!(model.get("hdif"), Some(0.));
    }
    assert!(ModelDefaults::prepare(&source, MosPolarity::Nmos, 300.15, "3.3").is_err());
    let other = BoundParameters::bind(ModelVariant::Bsim3V33, ParameterScope::Model, [])?;
    assert!(ModelDefaults::prepare(&other, MosPolarity::Nmos, 300.15, "3.1").is_err());
    assert!(
        model_compact_intrinsic::bsim3v33::ModelDefaults::prepare(
            &source,
            MosPolarity::Nmos,
            300.15,
            model_compact_intrinsic::bsim3v33::SelectedVersion::select(None)?,
        )
        .is_err()
    );
    Ok(())
}

fn typed_value(
    scope: ParameterScope,
    name: &str,
    value: &str,
) -> Result<ParameterValue, Box<dyn std::error::Error>> {
    let spec = ModelVariant::Bsim3V1
        .parameter(scope, name)
        .ok_or("unknown parameter")?;
    Ok(match spec.kind {
        ParameterType::Real => Real(value.parse()?),
        ParameterType::Integer => Integer(value.parse()?),
        ParameterType::Flag => ParameterValue::Flag(value == "1"),
        _ => return Err("unsupported oracle field".into()),
    })
}

fn size_value(
    size: &model_compact_intrinsic::bsim3v31::SizePreparation,
    name: &str,
) -> Option<f64> {
    let instance = size.instance;
    let [leff, weff, leff_cv, weff_cv] = size.effective_dimensions();
    let [abulkcvfactor, u0temp, vsattemp, rds0] = size.thermal_coefficients();
    Some(match name {
        "l" => instance.length,
        "w" => instance.width,
        "m" => instance.multiplier,
        "ad" => instance.areas[0],
        "as" => instance.areas[1],
        "pd" => instance.perimeters[0],
        "ps" => instance.perimeters[1],
        "nrd" => instance.squares[0],
        "nrs" => instance.squares[1],
        "leff" => leff,
        "weff" => weff,
        "leff_cv" => leff_cv,
        "weff_cv" => weff_cv,
        "abulkcvfactor" => abulkcvfactor,
        "u0temp" => u0temp,
        "vsattemp" => vsattemp,
        "rds0" => rds0,
        field => size.coefficient(field)?,
    })
}

struct SizeCase<'a> {
    label: &'a str,
    kelvin: f64,
    model: ModelDefaults,
    source: BoundParameters,
    values: Vec<(&'a str, f64)>,
    warnings: Vec<&'a str>,
}

impl<'a> SizeCase<'a> {
    fn parse(case: &'a str) -> Result<Self, Box<dyn std::error::Error>> {
        let mut model = Vec::new();
        let mut instance = Vec::new();
        let mut values = Vec::new();
        let mut warnings = Vec::new();
        let mut polarity = MosPolarity::Nmos;
        let mut rows = case.lines();
        let (label, kelvin) = rows
            .next()
            .ok_or("missing case")?
            .split_once(' ')
            .ok_or("missing temperature")?;
        for row in rows {
            if let Some(warning) = row.strip_prefix("warning ") {
                warnings.push(warning);
                continue;
            }
            let mut fields = row.split_ascii_whitespace();
            let kind = fields.next().ok_or("missing row kind")?;
            let name = fields.next().ok_or("missing name")?;
            let value = fields.next().ok_or("missing value")?;
            match kind {
                "m" => {
                    if name == "pmos" && value == "1" {
                        polarity = MosPolarity::Pmos;
                    }
                    model.push((name, typed_value(ParameterScope::Model, name, value)?));
                }
                "i" => instance.push((name, typed_value(ParameterScope::Instance, name, value)?)),
                "v" => values.push((name, value.parse::<f64>()?)),
                _ => return Err("malformed size witness".into()),
            }
        }
        let model = prepare(&model, polarity)?;
        let source =
            BoundParameters::bind(ModelVariant::Bsim3V1, ParameterScope::Instance, instance)?;
        Ok(Self {
            label,
            kelvin: kelvin.parse()?,
            model,
            source,
            values,
            warnings,
        })
    }

    fn compare(&self, name: &str, actual: Option<f64>, expected: f64) -> TestResult {
        let actual = actual.ok_or_else(|| format!("{}: unrepresented {name}", self.label))?;
        let tolerance = 3e-14 * actual.abs().max(expected.abs());
        assert!(
            (actual - expected).abs() <= tolerance,
            "{}/{name}: actual {actual:.17e}, expected {expected:.17e}",
            self.label
        );
        Ok(())
    }
}

fn check_size_case(case: &str) -> Result<usize, Box<dyn std::error::Error>> {
    let case = SizeCase::parse(case)?;
    let size = case.model.prepare_size(&case.source, case.kelvin)?;
    let mut count = 0;
    for &(name, expected) in &case.values {
        if !name.starts_with("checked_") {
            case.compare(name, size_value(&size, name), expected)?;
            count += 1;
        }
    }
    assert!(size.coefficient("alpha1").is_none());
    Ok(count)
}

#[test]
fn native_size_and_temperature_witnesses() -> TestResult {
    let fixture = include_str!("fixtures/bsim3v31/sizes.txt");
    let mut count = 0;
    for case in fixture.split("case ").skip(1) {
        count += check_size_case(case.strip_suffix("end\n").ok_or("missing case end")?)?;
    }
    assert_eq!(count, 222);
    Ok(())
}

#[test]
fn invalid_geometry_is_rejected_before_binning() -> TestResult {
    let model = prepare(&[("lint", Real(1e-6))], MosPolarity::Nmos)?;
    let source = BoundParameters::bind(
        ModelVariant::Bsim3V1,
        ParameterScope::Instance,
        [("l", Real(1e-6))],
    )?;
    assert!(model.prepare_size(&source, 300.15).is_err());
    let source = BoundParameters::bind(ModelVariant::Bsim3V1, ParameterScope::Instance, [])?;
    assert!(model.prepare_size(&source, 0.).is_err());
    assert!(model.prepare_size(&source, 300.15).is_ok());
    Ok(())
}

#[test]
fn native_checked_preparation_witnesses() -> TestResult {
    use model_compact_intrinsic::bsim3v31::ModelSetup;
    let mut count = 0;
    let mut cases = 0;
    let mut diagnostics = 0;
    for case in include_str!("fixtures/bsim3v31/checked-sizes.txt")
        .split("case ")
        .skip(1)
    {
        let case = SizeCase::parse(case.strip_suffix("end\n").ok_or("missing case end")?)?;
        let mut setup = ModelSetup::new(case.model.clone(), case.kelvin)?;
        let prepared = setup.prepare_instance(&case.source)?;
        for &(name, expected) in &case.values {
            let actual = match name {
                "checked_pd" => Some(prepared.perimeters[0]),
                "checked_ps" => Some(prepared.perimeters[1]),
                "checked_cgso" => Some(prepared.overlaps[0]),
                "checked_cgdo" => Some(prepared.overlaps[1]),
                "checked_cgbo" => Some(prepared.overlaps[2]),
                "checked_drain_conductance" => Some(prepared.series_conductances()[0]),
                "checked_source_conductance" => Some(prepared.series_conductances()[1]),
                field if field.starts_with("checked_temp_") => {
                    setup.temperature_value(field.trim_start_matches("checked_temp_"))
                }
                field if field.starts_with("checked_") => {
                    prepared.coefficient(field.trim_start_matches("checked_"))
                }
                field => size_value(prepared.size(), field),
            };
            case.compare(name, actual, expected)?;
            count += 1;
        }
        let warnings: Vec<_> = prepared
            .warnings
            .iter()
            .map(|d| d.message.as_str())
            .collect();
        assert_eq!(warnings, case.warnings, "{}", case.label);
        diagnostics += warnings.len();
        cases += 1;
    }
    assert_eq!(cases, 10);
    assert_eq!(count, 770);
    assert_eq!(diagnostics, 27);
    Ok(())
}

#[test]
fn native_fatal_parameter_rejections() -> TestResult {
    use model_compact_intrinsic::bsim3v31::ModelSetup;
    let source = BoundParameters::bind(ModelVariant::Bsim3V1, ParameterScope::Instance, [])?;
    for row in include_str!("fixtures/bsim3v31/fatal-sizes.txt").lines() {
        let mut fields = row.split_ascii_whitespace();
        let label = fields.next().ok_or("missing case label")?;
        let key = fields.next().ok_or("missing parameter")?;
        let value = fields.next().ok_or("missing value")?;
        let model = prepare(
            &[(key, typed_value(ParameterScope::Model, key, value)?)],
            MosPolarity::Nmos,
        )?;
        let result =
            ModelSetup::new(model, 300.15).and_then(|mut setup| setup.prepare_instance(&source));
        assert!(result.is_err(), "{label}");
    }
    Ok(())
}

#[test]
fn checked_state_is_transactional_and_occurrence_local() -> TestResult {
    use model_compact_intrinsic::bsim3v31::ModelSetup;
    let defaults = prepare(
        &[
            ("paramchk", Integer(1)),
            ("cgdo", Real(-1e-10)),
            ("rsh", Real(25.)),
        ],
        MosPolarity::Nmos,
    )?;
    let mut setup = ModelSetup::new(defaults, 300.15)?;
    let original = setup.clone();
    let bad = BoundParameters::bind(
        ModelVariant::Bsim3V1,
        ParameterScope::Instance,
        [("l", Real(0.))],
    )?;
    assert!(setup.prepare_instance(&bad).is_err());
    assert_eq!(setup, original);
    let first = BoundParameters::bind(
        ModelVariant::Bsim3V1,
        ParameterScope::Instance,
        [("nrd", Real(1.)), ("nrs", Real(2.))],
    )?;
    let second = BoundParameters::bind(
        ModelVariant::Bsim3V1,
        ParameterScope::Instance,
        [("nrd", Real(4.)), ("nrs", Real(0.)), ("ps", Real(20e-6))],
    )?;
    let first = setup.prepare_instance(&first)?;
    let second = setup.prepare_instance(&second)?;
    assert!(first.warnings.iter().any(|d| d.message.contains("cgdo")));
    assert!(!second.warnings.iter().any(|d| d.message.contains("cgdo")));
    assert_eq!(first.overlaps, second.overlaps);
    assert_eq!(first.series_conductances(), [0.04, 0.02]);
    assert_eq!(second.series_conductances(), [0.01, 0.]);
    assert_eq!(first.perimeters, [5e-6, 5e-6]);
    assert_eq!(second.perimeters, [5e-6, 20e-6]);
    Ok(())
}

fn check_junction_sample(
    junction: &model_compact_intrinsic::PreparedBsim3Junction,
    voltage: f64,
    expected: [f64; 4],
    label: &str,
) -> TestResult {
    let point = junction.evaluate(voltage)?;
    let actual = [
        point.current_a,
        point.conductance_s,
        point.charge_c,
        point.capacitance_f,
    ];
    // Bound the native C exp/pow cancellation near zero by the actual
    // zero-bias physical scales, not a global absolute tolerance.
    let current_scale = junction.conduction_law().saturation_current_a();
    let charge_scale = junction.evaluate(0.)?.capacitance_f * voltage.abs().max(1.);
    let scales = [current_scale, 0., charge_scale, 0.];
    for (((actual, expected), scale), name) in actual.into_iter().zip(expected).zip(scales).zip([
        "current",
        "conductance",
        "charge",
        "capacitance",
    ]) {
        let tolerance =
            (64. * f64::EPSILON).mul_add(scale, 5e-14 * actual.abs().max(expected.abs()));
        assert!(
            actual.is_finite() && expected.is_finite() && (actual - expected).abs() <= tolerance,
            "{label}/{name} at {voltage:.17e}: actual {actual:.17e}, expected {expected:.17e}, tolerance {tolerance:.3e}"
        );
    }
    Ok(())
}

#[test]
fn native_fixed_voltage_junction_witnesses() -> TestResult {
    use model_compact_intrinsic::bsim3v31::ModelSetup;
    let mut count = 0;
    for case in include_str!("fixtures/bsim3v31/junctions.txt")
        .split("case ")
        .skip(1)
    {
        let (header, samples) = case
            .strip_suffix("end\n")
            .ok_or("missing case end")?
            .split_once("sample ")
            .ok_or("missing junction samples")?;
        let case = SizeCase::parse(header)?;
        let mut setup = ModelSetup::new(case.model, case.kelvin)?;
        let prepared = setup.prepare_instance(&case.source)?;
        for row in samples.lines() {
            let values = row
                .trim_start_matches("sample ")
                .split_ascii_whitespace()
                .map(str::parse::<f64>)
                .collect::<Result<Vec<_>, _>>()?;
            let [drain_bias, source_bias, di, dg, dq, dc, si, sg, sq, sc] =
                <[f64; 10]>::try_from(values).map_err(|_| "invalid sample length")?;
            check_junction_sample(
                &prepared.junctions[0],
                drain_bias,
                [di, dg, dq, dc],
                case.label,
            )?;
            check_junction_sample(
                &prepared.junctions[1],
                source_bias,
                [si, sg, sq, sc],
                case.label,
            )?;
            count += 8;
        }
        for junction in prepared.junctions {
            let law = junction.conduction_law();
            if law.saturation_current_a() > 0. {
                assert_eq!(
                    law.forward_knee().ok_or("missing fixed knee")?.voltage_v,
                    0.5
                );
            } else {
                assert!(law.forward_knee().is_none());
            }
        }
    }
    assert_eq!(count, 768);
    Ok(())
}

#[test]
fn native_channel_current_and_newton_witnesses() -> TestResult {
    use model_compact_intrinsic::bsim3v31::{Bias, ModelSetup};
    let mut failures = Vec::new();
    let mut count = 0;
    for case in include_str!("fixtures/bsim3v31/channel.txt")
        .split("case ")
        .skip(1)
    {
        let (header, samples) = case
            .strip_suffix("end\n")
            .ok_or("missing case end")?
            .split_once("sample ")
            .ok_or("missing channel samples")?;
        let case = SizeCase::parse(header)?;
        let mut setup = ModelSetup::new(case.model, case.kelvin)?;
        let prepared = setup.prepare_instance(&case.source)?;
        for row in samples.lines() {
            let values = row
                .trim_start_matches("sample ")
                .split_ascii_whitespace()
                .map(str::parse::<f64>)
                .collect::<Result<Vec<_>, _>>()?;
            let [vds, vgs, vbs, expected @ ..] =
                <[f64; 15]>::try_from(values).map_err(|_| "invalid sample length")?;
            let dc = prepared.evaluate_dc(Bias { vds, vgs, vbs })?;
            let actual = [
                dc.ids,
                dc.gm,
                dc.gds,
                dc.gmbs,
                dc.isub,
                dc.gbgs,
                dc.gbds,
                dc.gbbs,
                dc.von,
                dc.vdsat,
                dc.ueff,
                dc.dc_inversion_charge,
            ];
            for ((actual, expected), name) in actual.into_iter().zip(expected).zip([
                "ids", "gm", "gds", "gmbs", "isub", "gbgs", "gbds", "gbbs", "von", "vdsat", "ueff",
                "qinv",
            ]) {
                // The reference's non-rationalized saturation root amplifies
                // rounding in the nearly linear regime. The impact-ionization
                // exponential further amplifies errors in that root. The
                // comparison retains a tight relative bound at all scales.
                let roundoff = if vds == 0.
                    && matches!(
                        name,
                        "ids" | "gm" | "gmbs" | "isub" | "gbgs" | "gbds" | "gbbs"
                    ) {
                    8. * f64::EPSILON
                        * dc.gds.abs()
                        * vgs.abs().max(vbs.abs()).max(dc.vdsat.abs()).max(1.)
                } else {
                    0.
                };
                let tolerance = 5e-8_f64.mul_add(actual.abs().max(expected.abs()), roundoff);
                if !actual.is_finite() || (actual - expected).abs() > tolerance {
                    failures.push(format!(
                        "{}/{name} ({vds},{vgs},{vbs}): {actual:.17e} vs {expected:.17e}",
                        case.label
                    ));
                }
                count += 1;
            }
        }
    }
    assert_eq!(count, 5400);
    assert!(
        failures.is_empty(),
        "{} mismatches:\n{}",
        failures.len(),
        failures.join("\n")
    );
    Ok(())
}

#[test]
fn native_charge_storage_and_independent_partials() -> TestResult {
    use model_compact_intrinsic::bsim3v31::{Bias, ModelSetup};
    let mut failures = Vec::new();
    let mut count = 0;
    for case in include_str!("fixtures/bsim3v31/charge.txt")
        .split("case ")
        .skip(1)
    {
        let (header, samples) = case
            .strip_suffix("end\n")
            .ok_or("missing charge case end")?
            .split_once("sample ")
            .ok_or("missing charge samples")?;
        let case = SizeCase::parse(header)?;
        let cox = case.model.oxide_capacitance;
        let sign = if case.model.polarity == MosPolarity::Nmos {
            1.
        } else {
            -1.
        };
        let mut setup = ModelSetup::new(case.model, case.kelvin)?;
        let prepared = setup.prepare_instance(&case.source)?;
        let [_, _, length, width] = prepared.size().effective_dimensions();
        let scale = cox * length * width;
        for row in samples.lines() {
            let values = row
                .trim_start_matches("sample ")
                .split_ascii_whitespace()
                .map(str::parse::<f64>)
                .collect::<Result<Vec<_>, _>>()?;
            let [vds, vgs, vbs, expected @ ..] =
                <[f64; 31]>::try_from(values).map_err(|_| "invalid charge sample length")?;
            let c = prepared.evaluate_charges(Bias { vds, vgs, vbs })?;
            let mode = if vds < 0. { -1 } else { 1 };
            let total = c.with_overlap(mode, vgs - vbs);
            let actual = [
                c.qgate, c.qbulk, c.qdrn, total.qg, total.qd, total.qb, c.cgdo, c.cgso,
            ];
            for ((actual, expected), name) in actual
                .into_iter()
                .zip(expected[..8].iter().copied())
                .zip(["qgate", "qbulk", "qdrn", "qg", "qd", "qb", "cgdo", "cgso"])
            {
                let tolerance = 2e-8_f64.mul_add(
                    actual.abs().max(expected.abs()),
                    128. * f64::EPSILON * scale,
                );
                if !actual.is_finite() || (actual - expected).abs() > tolerance {
                    failures.push(format!(
                        "{}/{name} ({vds},{vgs},{vbs}) {actual:.17e} vs {expected:.17e}",
                        case.label
                    ));
                }
                count += 1;
            }
            let terminal = prepared.terminal_point([sign * vds, sign * vgs, 0., sign * vbs])?;
            let storage = terminal.storage.ok_or("missing physical storage")?;
            for col in 0..3 {
                for (r, name) in ["qg", "qd", "qb"].into_iter().enumerate() {
                    let actual = storage.capacitance[[1, 0, 3][r]][[0, 1, 3][col]];
                    let expected = expected[17 + col * 3 + r];
                    let tolerance =
                        2e-6_f64.mul_add(actual.abs().max(expected.abs()), 2e-7 * scale);
                    if !actual.is_finite() || (actual - expected).abs() > tolerance {
                        failures.push(format!(
                            "{}/d{name}/d{} ({vds},{vgs},{vbs}) {actual:.17e} vs {expected:.17e}",
                            case.label,
                            ["vd", "vg", "vb"][col]
                        ));
                    }
                    count += 1;
                }
            }
        }
    }
    assert_eq!(count, 960 * 17);
    assert!(
        failures.is_empty(),
        "{} mismatches:\n{}",
        failures.len(),
        failures.join("\n")
    );
    Ok(())
}

struct NqsSample {
    voltage: [f64; 3],
    equilibrium: f64,
    rate: f64,
    charge: [f64; 4],
    ac_rate: f64,
    ac_mass: f64,
    partition: [f64; 4],
    equilibrium_gradient: [f64; 4],
    rate_gradient: [f64; 4],
}

impl NqsSample {
    fn parse(values: Vec<f64>) -> Result<Self, Box<dyn std::error::Error>> {
        let [
            vds,
            vgs,
            vbs,
            qeq,
            rate,
            qg,
            qd,
            qb,
            ac_rate,
            ac_mass,
            dp,
            gp,
            sp,
            bp,
            dqd,
            drd,
            dqg,
            drg,
            dqb,
            drb,
        ] = <[f64; 20]>::try_from(values).map_err(|_| "invalid NQS sample length")?;
        Ok(Self {
            voltage: [vds, vgs, vbs],
            equilibrium: qeq,
            rate,
            charge: [qd, qg, -qd - qg - qb, qb],
            ac_rate,
            ac_mass,
            partition: [dp, gp, sp, bp],
            equilibrium_gradient: [dqd, dqg, -dqd - dqg - dqb, dqb],
            rate_gradient: [drd, drg, -drd - drg - drb, drb],
        })
    }

    fn check(
        &self,
        prepared: &model_compact_intrinsic::bsim3v31::PreparedInstance,
        sign: f64,
        scale: f64,
        mut compare: impl FnMut(&str, f64, f64, f64, f64),
    ) -> TestResult {
        use model_compact_intrinsic::bsim3v31::NQS_STATE_SCALE;
        let [vds, vgs, vbs] = self.voltage;
        let voltage = [vds, vgs, 0., vbs].map(|v| sign * v);
        let m = prepared.size().instance.multiplier;
        let charge_roundoff =
            128. * f64::EPSILON * scale * vgs.abs().max(vds.abs()).max(vbs.abs()).max(1.);
        if prepared.nqs_enabled() {
            let point = prepared.nqs_point(voltage, 0.)?;
            compare(
                "rate",
                point.conductance[4][4] / (m * NQS_STATE_SCALE),
                self.rate,
                2e-8,
                0.,
            );
            compare(
                "qeq",
                -point.charge[4] / (m * sign),
                self.equilibrium,
                2e-8,
                charge_roundoff,
            );
            compare(
                "ac_rate",
                point.conductance[4][4] / NQS_STATE_SCALE,
                self.ac_rate,
                2e-8,
                0.,
            );
            compare(
                "ac_mass",
                point.capacitance[4][4] / NQS_STATE_SCALE,
                self.ac_mass,
                2e-14,
                0.,
            );
            for (i, expected) in self.partition.into_iter().enumerate() {
                compare(
                    "ac_partition",
                    point.conductance[i][4] / NQS_STATE_SCALE,
                    expected,
                    2e-8,
                    0.,
                );
            }
            for (i, expected) in self.charge.into_iter().enumerate() {
                compare(
                    "instantaneous Q",
                    point.charge[i] / (m * sign),
                    expected,
                    2e-8,
                    charge_roundoff,
                );
            }
            let deficit = sign * 1e-6;
            let loaded = prepared.nqs_point(voltage, deficit)?;
            for (i, expected) in self.equilibrium_gradient.into_iter().enumerate() {
                compare(
                    "dqeq",
                    -point.capacitance[4][i] / m,
                    expected,
                    3e-5,
                    charge_roundoff / 1e-5,
                );
            }
            for (i, expected) in self.rate_gradient.into_iter().enumerate() {
                compare(
                    "drate",
                    loaded.conductance[4][i] / (m * deficit * NQS_STATE_SCALE),
                    expected * sign,
                    3e-5,
                    128. * f64::EPSILON * self.rate / 1e-5,
                );
            }
        } else {
            self.check_inactive(prepared, voltage, m * sign, charge_roundoff, compare)?;
        }
        Ok(())
    }
    fn check_inactive(
        &self,
        prepared: &model_compact_intrinsic::bsim3v31::PreparedInstance,
        voltage: [f64; 4],
        signed_multiplier: f64,
        charge_roundoff: f64,
        mut compare: impl FnMut(&str, f64, f64, f64, f64),
    ) -> TestResult {
        assert!(prepared.nqs_point(voltage, 0.).is_err());
        // The source reports three independent columns, not the derived source column.
        for v in [self.equilibrium, self.rate, self.ac_rate]
            .into_iter()
            .chain(self.partition)
            .chain(
                [0, 1, 3]
                    .into_iter()
                    .flat_map(|i| [self.equilibrium_gradient[i], self.rate_gradient[i]]),
            )
        {
            compare("native inactive state", v, 0., 0., 0.);
        }
        let storage = prepared
            .terminal_point(voltage)?
            .storage
            .ok_or("missing QS storage")?;
        for (actual, expected) in storage.charge.into_iter().zip(self.charge) {
            compare(
                "retained quasi-static Q",
                actual / signed_multiplier,
                expected,
                2e-8,
                charge_roundoff,
            );
        }
        Ok(())
    }
}

#[test]
fn native_nqs_charge_rate_and_fixed_partition() -> TestResult {
    use model_compact_intrinsic::bsim3v31::ModelSetup;
    let mut failures = Vec::new();
    let mut count = 0;
    for case in include_str!("fixtures/bsim3v31/nqs.txt")
        .split("case ")
        .skip(1)
    {
        let (header, samples) = case
            .strip_suffix("end\n")
            .ok_or("missing NQS case end")?
            .split_once("sample ")
            .ok_or("missing NQS samples")?;
        let case = SizeCase::parse(header)?;
        let cox = case.model.oxide_capacitance;
        let sign = if case.model.polarity == MosPolarity::Nmos {
            1.
        } else {
            -1.
        };
        let active = case.model.get("capmod").is_some_and(|v| v > 0.)
            && case.model.get("xpart").is_some_and(|v| v >= 0.);
        let mut setup = ModelSetup::new(case.model, case.kelvin)?;
        let prepared = setup.prepare_instance(&case.source)?;
        let [_, _, length, width] = prepared.size().effective_dimensions();
        let scale = cox * length * width;
        assert_eq!(prepared.nqs_enabled(), active);
        for row in samples.lines() {
            let values = row
                .trim_start_matches("sample ")
                .split_ascii_whitespace()
                .map(str::parse::<f64>)
                .collect::<Result<Vec<_>, _>>()?;
            let sample = NqsSample::parse(values)?;
            let [vds, vgs, vbs] = sample.voltage;
            sample.check(&prepared, sign, scale, |name, actual, expected, relative, roundoff| {
                let tolerance = relative.mul_add(actual.abs().max(expected.abs()), roundoff);
                if !actual.is_finite() || (actual - expected).abs() > tolerance {
                    failures.push(format!("{}/{name} ({vds},{vgs},{vbs}) {actual:.17e} vs {expected:.17e}; tolerance {tolerance:.3e}",case.label));
                }
                count += 1;
            })?;
        }
    }
    assert_eq!(count, 288 * 20 + 288 * 17);
    assert!(
        failures.is_empty(),
        "{} mismatches:\n{}",
        failures.len(),
        failures.join("\n")
    );
    Ok(())
}

#[test]
fn native_noise_source_laws() -> TestResult {
    use model_compact_intrinsic::bsim3v31::{Bias, ModelSetup};
    let mut failures = Vec::new();
    let mut count = 0;
    for case in include_str!("fixtures/bsim3v31/noise.txt")
        .split("case ")
        .skip(1)
    {
        let (header, samples) = case
            .strip_suffix("end\n")
            .ok_or("missing noise case end")?
            .split_once("sample ")
            .ok_or("missing noise samples")?;
        let case = SizeCase::parse(header)?;
        let mut setup = ModelSetup::new(case.model, case.kelvin)?;
        let prepared = setup.prepare_instance(&case.source)?;
        for row in samples.lines() {
            let values = row
                .trim_start_matches("sample ")
                .split_ascii_whitespace()
                .map(str::parse::<f64>)
                .collect::<Result<Vec<_>, _>>()?;
            let [vds, vgs, vbs, frequency, rd, rs, channel, flicker] =
                <[f64; 8]>::try_from(values).map_err(|_| "invalid noise sample length")?;
            let result = prepared.noise_densities(Bias { vds, vgs, vbs })?;
            let spectrum = result.flicker_numerator
                / frequency.powf(result.flicker_exponent)
                / result.flicker_factors.into_iter().product::<f64>();
            for (name, actual, expected) in [
                ("rd", result.drain_conductance, rd),
                ("rs", result.source_conductance, rs),
                ("channel", result.channel, channel),
                ("flicker", spectrum, flicker),
            ] {
                let tolerance = 8e-8 * actual.abs().max(expected.abs());
                if !actual.is_finite() || (actual - expected).abs() > tolerance {
                    failures.push(format!("{}/{name} ({vds},{vgs},{vbs}) f={frequency} {actual:.17e} vs {expected:.17e}; tolerance {tolerance:.3e}",case.label));
                }
                count += 1;
            }
        }
    }
    assert_eq!(count, 1728 * 4);
    assert!(
        failures.is_empty(),
        "{} mismatches:\n{}",
        failures.len(),
        failures.join("\n")
    );
    Ok(())
}
