use anyhow::{Context, Result, ensure};
use model_normalize_ngspice::{
    ltspice::{
        bsim3::{mos_level, select_bsim3},
        parse_parameter_literal,
    },
    model_card::parse_model_card,
};

#[test]
fn vendor_selector_witnesses() -> Result<()> {
    let mut count = 0;
    for row in include_str!("fixtures/ltspice-bsim3/selectors.tsv")
        .lines()
        .skip(1)
    {
        let fields = row.split('\t').collect::<Vec<_>>();
        ensure!(fields.len() == 5, "invalid witness {row}");
        let [case, polarity, selectors, outcome, current] = fields.as_slice() else {
            anyhow::bail!("invalid witness {row}");
        };
        let card = parse_model_card(&format!(".model test {polarity} {selectors}"), 1, &[]);
        let actual = card.and_then(|card| select_bsim3(&card, parse_parameter_literal));
        match *outcome {
            "bsim3" | "warning" => {
                let selected =
                    actual?.with_context(|| format!("missing BSIM3 selection for {case}"))?;
                assert_eq!(
                    selected.unrecognized_version,
                    *outcome == "warning",
                    "{case}"
                );
                assert!(matches!(selected.level, 7 | 8 | 49));
                let sign = if *polarity == "NMOS" { 1. } else { -1. };
                let actual = current.parse::<f64>()?;
                assert!(
                    f64::mul_add(sign, -1.462_916_594_273_471e-4, actual).abs() < 1e-18,
                    "{case}"
                );
            }
            "other" => assert!(actual?.is_none(), "{case}"),
            "rejected" => assert!(actual.is_err() || actual?.is_none(), "{case}"),
            _ => anyhow::bail!("invalid outcome {outcome}"),
        }
        count += 1;
    }
    assert_eq!(count, 120);
    Ok(())
}

#[test]
fn selector_rounding_and_version_components() -> Result<()> {
    for (raw, expected) in [
        ("6.5", 7),
        ("6.9", 7),
        ("7.9", 8),
        ("8.9", 9),
        ("48.9", 49),
        ("49.5", 50),
    ] {
        let card = parse_model_card(&format!(".model n nmos level={raw}"), 1, &[])?;
        assert_eq!(
            mos_level(&card, parse_parameter_literal)?,
            expected,
            "{raw}"
        );
    }
    for (version, warn) in [
        ("3.2.999.999", false),
        ("3.3.0.0", false),
        ("3.3.0.1", true),
        ("03.03.00", false),
        ("3.3foo", false),
        ("3.3abc.9", true),
        ("3.30", true),
        ("3.3.00001", true),
        ("2.9.9", true),
    ] {
        let card = parse_model_card(&format!(".model n nmos vlevel=7 version={version}"), 1, &[])?;
        assert_eq!(
            select_bsim3(&card, parse_parameter_literal)?
                .context("missing BSIM3 selection")?
                .unrecognized_version,
            warn,
            "{version}"
        );
    }
    let card = parse_model_card(".model n nmos level={lv} version={ver}", 1, &[])?;
    let selected = select_bsim3(&card, |raw| match raw {
        "{lv}" => Ok(49.),
        "{ver}" => Ok(3.3),
        _ => anyhow::bail!("unexpected {raw}"),
    })?
    .context("missing symbolic BSIM3 selection")?;
    assert_eq!(selected.level, 49);
    assert!(!selected.unrecognized_version);
    Ok(())
}
