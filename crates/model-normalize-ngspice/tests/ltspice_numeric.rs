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
