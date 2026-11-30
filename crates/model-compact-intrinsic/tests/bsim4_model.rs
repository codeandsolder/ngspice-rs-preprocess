use std::collections::{BTreeMap, BTreeSet};

use model_compact_intrinsic::{
    Bsim4ModelDefaults, Bsim4Revision, MosPolarity, ParameterType, ParameterValue,
};

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

fn release(raw: &str) -> Result<Bsim4Revision> {
    match raw {
        "5" => Ok(Bsim4Revision::V450),
        "6" => Ok(Bsim4Revision::V464),
        "7" => Ok(Bsim4Revision::V470),
        _ => Err("invalid release witness".into()),
    }
}

fn input(kind: &str, value: &str) -> Result<ParameterValue> {
    match kind {
        "real" => Ok(ParameterValue::Real(value.parse()?)),
        "integer" => Ok(ParameterValue::Integer(value.parse()?)),
        "flag" => Ok(ParameterValue::Flag(value == "1")),
        _ => Err("invalid witness input type".into()),
    }
}

#[test]
fn all_model_defaults_and_given_bits_match_the_native_setup() -> Result<()> {
    let mut cases = BTreeMap::<(&str, &str), Vec<(&str, ParameterValue)>>::new();
    let mut prepared = BTreeMap::new();
    let mut seen = BTreeMap::<(&str, &str), BTreeSet<&str>>::new();
    let mut count = 0;
    for line in include_str!("fixtures/bsim4/model.tsv").lines() {
        let row: Vec<_> = line.split_whitespace().collect();
        let [kind, rev, case, rest @ ..] = row.as_slice() else {
            return Err("invalid setup witness record".into());
        };
        let key = (*rev, *case);
        match *kind {
            "input" => {
                let [name, kind, value] = rest else {
                    return Err("invalid input record".into());
                };
                assert!(!prepared.contains_key(&key));
                cases
                    .entry(key)
                    .or_default()
                    .push((name, input(kind, value)?));
            }
            "field" | "version" => {
                let model = match prepared.entry(key) {
                    std::collections::btree_map::Entry::Occupied(entry) => entry.into_mut(),
                    std::collections::btree_map::Entry::Vacant(entry) => {
                        entry.insert(Bsim4ModelDefaults::prepare(
                            release(rev)?,
                            cases.remove(&key).unwrap_or_default(),
                            315.15,
                        )?)
                    }
                };
                if *kind == "version" {
                    let [version, given] = rest else {
                        return Err("invalid version record".into());
                    };
                    assert_eq!(model.version(), *version);
                    assert_eq!(model.is_given("version"), Some(*given == "1"));
                    assert!(seen.entry(key).or_default().insert("version"));
                    continue;
                }
                let [field, raw, given] = rest else {
                    return Err("invalid field record".into());
                };
                assert!(seen.entry(key).or_default().insert(field));
                let actual = model.get(field).ok_or("missing canonical model field")?;
                let expected = raw.parse::<f64>()?;
                assert!(
                    (actual - expected).abs() <= 8. * f64::EPSILON * expected.abs().max(1e-300),
                    "{rev}/{case}/{field}: {actual:.17e} != {expected:.17e}"
                );
                assert_eq!(
                    model.is_given(field),
                    Some(*given == "1"),
                    "{rev}/{case}/{field} given"
                );
                count += 1;
            }
            _ => return Err("unknown witness record".into()),
        }
    }
    assert_eq!(prepared.len(), 21);
    assert!(cases.is_empty());
    assert!(count > 16_000);
    for ((rev, case), model) in prepared {
        let revision = release(rev)?;
        let expected = match revision {
            Bsim4Revision::V450 => 758,
            Bsim4Revision::V464 => 836,
            Bsim4Revision::V470 => 892,
        };
        assert_eq!(revision.model_parameters().count(), expected);
        if matches!(case, "default_n" | "default_p") {
            let binned = model.bin(1e-6, 8e-6, 4.)?;
            assert_eq!(
                binned.coefficients().len(),
                revision.binned_coefficients().count()
            );
            assert_eq!(
                model.polarity(),
                if case == "default_n" {
                    MosPolarity::Nmos
                } else {
                    MosPolarity::Pmos
                }
            );
        }
        if case == "invalid_selectors" {
            assert!(model.resets().iter().any(|reset| reset.field == "mobmod"));
        }
    }
    Ok(())
}

#[test]
fn aliases_and_release_boundaries_are_explicit() -> Result<()> {
    let revision = Bsim4Revision::V450;
    assert_eq!(
        revision.model_parameter_type("VTHO"),
        Some(ParameterType::Real)
    );
    assert_eq!(
        revision.model_parameter_type("MOBMOD"),
        Some(ParameterType::Integer)
    );
    assert_eq!(
        revision.model_parameter_type("version"),
        Some(ParameterType::Text)
    );
    assert_eq!(
        revision.model_parameter_type("pmos"),
        Some(ParameterType::Flag)
    );
    assert!(revision.model_parameter_type("tnfactor").is_none());
    assert_eq!(
        Bsim4Revision::V470.model_parameter_type("tnfactor"),
        Some(ParameterType::Real)
    );
    let model = Bsim4ModelDefaults::prepare(
        revision,
        [
            ("vth0", ParameterValue::Real(0.7)),
            ("VTHO", ParameterValue::Real(0.6)),
            ("PMOS", ParameterValue::Flag(true)),
            ("NMOS", ParameterValue::Flag(false)),
            ("VERSION", ParameterValue::Text("4.50".to_owned())),
            ("lvth0", ParameterValue::Real(0.1)),
            ("wvth0", ParameterValue::Real(0.2)),
            ("pvth0", ParameterValue::Real(0.3)),
        ],
        300.,
    )?;
    assert_eq!(model.polarity(), MosPolarity::Pmos);
    assert_eq!(model.version(), "4.50");
    assert_eq!(model.get("vth0"), Some(0.6));
    let binned = model.bin(1e-6, 4e-6, 2.)?;
    assert!((binned.get("vth0").ok_or("missing threshold")? - 0.95).abs() < 1e-15);
    for (name, value) in [
        ("version", ParameterValue::Text("4.7.0".to_owned())),
        ("version", ParameterValue::Text("4.5.1".to_owned())),
        ("mobmod", ParameterValue::Real(1.)),
        ("tnfactor", ParameterValue::Real(1.)),
        ("vth0", ParameterValue::Real(f64::NAN)),
    ] {
        assert!(Bsim4ModelDefaults::prepare(revision, [(name, value)], 300.).is_err());
    }
    Ok(())
}
