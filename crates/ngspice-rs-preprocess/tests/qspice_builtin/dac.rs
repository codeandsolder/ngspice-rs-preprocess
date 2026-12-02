//! Source DAC occurrence binding; numerical reduction belongs to the material kernel.
use super::{linker, near, prepare_library};
use anyhow::{Result, bail};
use model_normalize_ngspice::{
    linked_source::RootKind,
    param_expression::SpiceExpression,
    qspice::builtin_device::{BuiltinPort, DacMaterial, DacParameter, DacWord, builtin_devices},
};
use model_preprocess_command::WorkBudget;
use serde::Deserialize;
use std::{collections::BTreeMap, fmt::Write as _, fs};

#[test]
fn dac_measured_roles_and_lexical_occurrences() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("dac.lib");
    let mut line = String::from(
        "\u{feff}.subckt dac p n out reference r=1k threshold=0 twos=0\n€D p n out reference ¥",
    );
    for bit in 1..12 {
        write!(line, " b{bit}")?;
    }
    for _ in 0..16 {
        line.push_str(" ¥");
    }
    line.push_str(" DAC RDAC=123 RDAC={r} REF={threshold} TWOS={twos} LSB=1 BUFFER=10 CAPVDD=2n CAPVSS=3n M=2 IC=1 TTOL=1n\n.ends dac\n");
    fs::write(&root, line)?;
    let linked = linker().link(&root)?;
    let budget = WorkBudget::default();
    let devices = builtin_devices(&linked, RootKind::Include, &budget)?;
    let [device] = devices.as_slice() else {
        bail!("expected a DAC");
    };
    let recipe = device.dac_recipe(&budget)?;
    let native = recipe.native_parameters(&budget)?;
    assert!(native.contains("rdac={r}"), "{native}");
    assert!(!native.contains("123"), "{native}");
    assert_eq!(recipe.layout().bits[0], BuiltinPort::Unassigned);
    for (r, threshold, twos, expected) in [
        (1000., 0., 0., 1_u16),
        (2000., 2., 0., 0),
        (1000., 0., 1., 2049),
    ] {
        let bound = recipe.resolve(
            &mut |name: &str| match name {
                "r" => Ok(r),
                "threshold" => Ok(threshold),
                "twos" => Ok(twos),
                _ => bail!("unexpected parameter {name}"),
            },
            &budget,
        )?;
        assert_eq!(
            bound.layout.reference,
            &BuiltinPort::Node("reference".into())
        );
        assert_eq!(bound.layout.bits[0], BuiltinPort::Unassigned);
        assert!(
            bound
                .layout
                .reserved
                .iter()
                .all(|port| matches!(port, BuiltinPort::Unassigned))
        );
        assert_eq!(bound.parameters[&DacParameter::Resistance], r);
        assert_eq!(bound.parameters[&DacParameter::Multiplicity], 2.);
        assert_eq!(bound.parameters[&DacParameter::Buffer], 10.);
        let material = DacMaterial::prepare(&bound.parameters)?;
        let mut bits = [Some(-2.); 12];
        bits[0] = None;
        let word = material.word(Some(7.), -2., &bits, false)?;
        assert_eq!(word, DacWord::Driven(expected));
        let ladder = material.ladder(word, 1e-12)?;
        near(
            ladder.reference_output,
            (f64::from(expected) + 1.) / (4096. * r),
        );
        near(ladder.reference_output + ladder.return_output, 1. / r);
    }
    // Metadata alone is not electrical admission.
    assert!(prepare_library(&root).is_err());
    Ok(())
}

fn attributes(text: &str) -> Result<BTreeMap<DacParameter, f64>> {
    let mut result = BTreeMap::new();
    for token in text.split_ascii_whitespace() {
        if let Some((name, value)) = token.split_once('=') {
            let key = DacParameter::from_name(name)?;
            assert_eq!(DacParameter::from_name(key.name())?, key);
            let value = SpiceExpression::parse(value)?
                .evaluate(|name| bail!("unexpected numeric fixture symbol {name}"))?;
            result.insert(key, value);
        } else {
            // The fixture only uses the measured bare RDAC no-op.
            assert_eq!(token, "RDAC");
        }
    }
    Ok(result)
}

fn currents(
    material: &DacMaterial,
    upper: Option<f64>,
    lower: f64,
    bits: &[Option<f64>; 12],
) -> Result<[f64; 3]> {
    let word = material.word(upper, lower, bits, true)?;
    let ladder = material.ladder(word, 1e-5)?;
    let out = 1.;
    let reference = 4.;
    Ok([
        ladder
            .reference_output
            .mul_add(reference - out, ladder.return_output * (lower - out)),
        ladder.reference_output.mul_add(
            out - reference,
            ladder.reference_return * (lower - reference),
        ),
        ladder
            .return_output
            .mul_add(out - lower, ladder.reference_return * (reference - lower)),
    ])
}

fn compare(actual: f64, expected: f64, row: &str) {
    // Voltage source currents have the opposite orientation to device
    // entering currents. The reference reports full binary64 precision.
    assert!(
        (actual - expected).abs() <= 5e-17,
        "{row}: {actual:.17e} != {expected:.17e}"
    );
}

#[test]
fn independent_initial_code_and_uvlo_boundaries() -> Result<()> {
    for row in include_str!("../fixtures/qspice_dac/ic-boundaries.tsv")
        .lines()
        .skip(1)
    {
        let fields: Vec<_> = row.split('\t').collect();
        let [
            id,
            text,
            upper,
            lower,
            twos,
            lsb,
            omit,
            status,
            iout,
            iref,
            iss,
            idd,
            _,
        ] = fields.as_slice()
        else {
            bail!("invalid IC reference row {row}");
        };
        let parameters = attributes(&format!("RDAC=1000 TWOS={twos} LSB={lsb} {text}"))?;
        let material = DacMaterial::prepare(&parameters);
        if *status != "0" {
            assert_eq!(*id, "81");
            assert!(material.is_err());
            continue;
        }
        let material = material?;
        let upper = (*omit == "0").then_some(upper.parse()?);
        let mut bits = [Some(0.); 12];
        bits[11] = Some(5.);
        let actual = currents(&material, upper, lower.parse()?, &bits)?;
        if *id == "77" {
            // An omitted supply plus an unrelated zero-voltage source changes
            // the reference's zero-span decision. The independent clean deck
            // (documented in the fixture README) has the normal half-scale word.
            compare(actual[0], 0.001, row);
            assert!((actual[0] - iout.parse::<f64>()?).abs() > 1e-4);
        } else {
            for (value, expected) in actual.into_iter().zip([iout, iref, iss]) {
                compare(value, expected.parse()?, row);
            }
        }
        assert_eq!(idd.parse::<f64>()?, 0.);
    }
    Ok(())
}

#[derive(Deserialize)]
struct FlagReference {
    case: usize,
    attrs: String,
    dd: f64,
    ss: f64,
    omit: bool,
    msb: f64,
    iout: Option<f64>,
    iref: Option<f64>,
    iss: Option<f64>,
}

#[test]
fn independent_flag_rounding_and_optional_supply_boundaries() -> Result<()> {
    for row in include_str!("../fixtures/qspice_dac/flag-boundaries.jsonl").lines() {
        let reference: FlagReference = serde_json::from_str(row)?;
        let material = DacMaterial::prepare(&attributes(&reference.attrs)?);
        let (Some(iout), Some(iref), Some(iss)) = (reference.iout, reference.iref, reference.iss)
        else {
            assert!(material.is_err(), "{row}");
            continue;
        };
        let material = material?;
        let mut bits = [Some(reference.ss); 12];
        bits[11] = Some(reference.msb);
        let upper = (!reference.omit).then_some(reference.dd);
        let actual = currents(&material, upper, reference.ss, &bits)?;
        if matches!(reference.case, 21 | 22) {
            // Same reference artifact as case 77 in the earlier matrix.
            compare(actual[0], 0.001, row);
            assert!((actual[0] - iout).abs() > 1e-4);
        } else {
            for (value, expected) in actual.into_iter().zip([iout, iref, iss]) {
                compare(value, expected, row);
            }
        }
    }
    Ok(())
}

#[derive(Deserialize)]
struct OmittedSupplyReference {
    attrs: String,
    lo: f64,
    iout: f64,
    iref: f64,
}

#[test]
fn independent_omitted_supply_thresholds_without_unrelated_sources() -> Result<()> {
    for row in include_str!("../fixtures/qspice_dac/omitted-supply.jsonl").lines() {
        let reference: OmittedSupplyReference = serde_json::from_str(row)?;
        let material =
            DacMaterial::prepare(&attributes(&format!("RDAC=1000 {}", reference.attrs))?)?;
        let mut bits = [Some(reference.lo); 12];
        bits[11] = Some(5.);
        let actual = currents(&material, None, 0., &bits)?;
        compare(actual[0], reference.iout, row);
        compare(actual[1], reference.iref, row);
    }
    // Explicitly connected zero and omitted supply have the same physical
    // voltage, and the zero-span UVLO equality admits both.
    let material = DacMaterial::prepare(&attributes("RDAC=1000 UVLO=0")?)?;
    let mut bits = [Some(0.); 12];
    bits[11] = Some(5.);
    for upper in [None, Some(0.)] {
        assert_eq!(
            material.word(upper, 0., &bits, true)?,
            DacWord::Driven(2048)
        );
    }
    Ok(())
}

#[derive(Deserialize)]
struct NoiseReference {
    attr: String,
    row: BTreeMap<String, f64>,
}

#[test]
fn buffer_noise_amplitude_signs_match_independent_spectra() -> Result<()> {
    let mut baseline = None;
    for row in include_str!("../fixtures/qspice_dac/noise-signs.jsonl").lines() {
        let reference: NoiseReference = serde_json::from_str(row)?;
        let material = DacMaterial::prepare(&attributes(&format!(
            "RDAC=1000 BUFFER=10 {}",
            reference.attr
        ))?)?;
        let buffer = material.buffer.unwrap();
        let spectrum = reference.row["v(onoise_spectrum)"];
        let baseline = *baseline.get_or_insert(spectrum);
        if buffer.noise == [0.; 2] {
            assert_eq!(spectrum, baseline);
        } else {
            assert!(spectrum > baseline, "{row}");
        }
        buffer.driver(1e-12)?;
    }
    Ok(())
}
