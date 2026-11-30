use anyhow::{Context, Result, ensure};
use model_normalize_ngspice::ltspice::parse_numeric_literal;

fn verify(table: &str, column: usize) -> Result<()> {
    for row in table.lines().skip(1) {
        let mut fields = row.split('\t');
        let literal = fields.next().context("missing literal")?;
        let bits = fields.nth(column - 1).context("missing expected bits")?;
        let expected = u64::from_str_radix(bits, 16)?;
        let observed = parse_numeric_literal(literal)
            .with_context(|| format!("decoding {literal}"))?
            .to_bits();
        ensure!(
            observed == expected,
            "{literal}: expected {expected:016x}, observed {observed:016x}"
        );
    }
    Ok(())
}

#[test]
fn decimal_power_sweep() -> Result<()> {
    verify(include_str!("fixtures/ltspice-numeric/exponents.tsv"), 1)
}

#[test]
fn large_exponent_mantissas() -> Result<()> {
    verify(
        include_str!("fixtures/ltspice-numeric/scale-holdout.tsv"),
        1,
    )
}

#[test]
fn decimal_point_location() -> Result<()> {
    verify(include_str!("fixtures/ltspice-numeric/location.tsv"), 1)
}

#[test]
fn randomized_decimal_holdout() -> Result<()> {
    verify(include_str!("fixtures/ltspice-numeric/holdout.tsv"), 1)
}

#[test]
fn expression_phase() -> Result<()> {
    verify(include_str!("fixtures/ltspice-numeric/phase.tsv"), 2)
}

#[test]
fn parameter_substitution_phase() -> Result<()> {
    use model_normalize_ngspice::ltspice::{parse_parameter_literal, substitute_parameter};
    for row in include_str!("fixtures/ltspice-numeric/phase.tsv")
        .lines()
        .skip(1)
    {
        let mut fields = row.split('\t');
        let literal = fields.next().context("missing literal")?;
        let bits = fields.nth(2).context("missing substitution bits")?;
        let expected = u64::from_str_radix(bits, 16)?;
        let observed = substitute_parameter(parse_parameter_literal(literal)?)?.to_bits();
        ensure!(
            observed == expected,
            "{literal}: expected {expected:016x}, observed {observed:016x}"
        );
    }
    Ok(())
}

#[test]
fn static_decimal_range_and_substitution_holdout() -> Result<()> {
    use model_normalize_ngspice::ltspice::{parse_parameter_literal, substitute_parameter};
    for row in include_str!("fixtures/ltspice-numeric/static.tsv")
        .lines()
        .skip(1)
    {
        let mut fields = row.split('\t');
        let literal = fields.next().context("missing static literal")?;
        let bits = fields.nth(2).context("missing static substitution bits")?;
        let expected = u64::from_str_radix(bits, 16)?;
        assert_eq!(
            substitute_parameter(parse_parameter_literal(literal)?)?.to_bits(),
            expected,
            "{literal}"
        );
    }
    for raw in ["1e-308", "1e-309", "1e-320", "4.9406564584124654e-324"] {
        assert_eq!(
            parse_parameter_literal(raw)?.to_bits(),
            raw.parse::<f64>()?.to_bits(),
            "{raw}"
        );
    }
    for raw in ["1e-324", "1e-330", "1e-400", "1e309", "1e300t"] {
        assert!(parse_parameter_literal(raw).is_err(), "{raw}");
    }
    assert_eq!(
        parse_parameter_literal("0e-400")?.to_bits(),
        0_f64.to_bits()
    );
    assert_eq!(parse_numeric_literal("1e-400")?.to_bits(), 0_f64.to_bits());
    Ok(())
}
