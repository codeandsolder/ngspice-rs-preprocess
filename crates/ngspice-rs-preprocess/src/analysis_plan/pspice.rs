//! `PSpice` numerical sweeps. The native reference uses linear increment
//! magnitudes independent of sign, ordered lists, and a nested DC continuation.
//! Statistical realizations are not numerical sweep coordinates.

use super::sweep::{
    Cardinality, CoordinateLaw, CoordinateOrder, LogDirection, RangeMode, SweepAxis,
    SweepExecution, SweepTarget, range_mode, target,
};
use anyhow::{Context, Result, ensure};
use model_normalize_ngspice::{model_card::parse_spice_constant, statement_comma_field_spans};

pub(super) fn arguments(statement: &str) -> Result<Vec<String>> {
    Ok(statement_comma_field_spans(statement)?
        .into_iter()
        .skip(1)
        .map(|span| statement[span].to_owned())
        .collect())
}

fn scalar(value: &str) -> bool {
    parse_spice_constant(value).is_ok() || (value.starts_with('{') && value.ends_with('}'))
}

fn parse_axis(args: &[String], execution: SweepExecution) -> Result<(SweepAxis, &[String])> {
    let (first, rest) = args
        .split_first()
        .context("missing PSpice sweep operands")?;
    let mode = range_mode(first);
    let (target, fields) = target(if mode.is_some() { rest } else { args }, false)?;
    let (law, rest) = if fields
        .first()
        .is_some_and(|field| field.eq_ignore_ascii_case("LIST"))
    {
        ensure!(
            mode.is_none(),
            "PSpice LIST cannot be combined with a range mode"
        );
        let fields = &fields[1..];
        let count = fields.iter().take_while(|field| scalar(field)).count();
        ensure!(count > 0, "missing PSpice sweep list values");
        (
            CoordinateLaw::List {
                values: fields[..count].to_vec(),
            },
            &fields[count..],
        )
    } else {
        let (values, rest) = fields
            .split_first_chunk::<3>()
            .context("PSpice range requires start, stop and increment/density")?;
        ensure!(
            values.iter().all(|field| scalar(field)),
            "invalid PSpice sweep scalar"
        );
        let [start, stop, third] = (*values).clone();
        let law = match mode.unwrap_or(RangeMode::Linear) {
            RangeMode::Linear => CoordinateLaw::LinearMagnitude {
                start,
                stop,
                increment: third,
            },
            RangeMode::Logarithmic(interval) => CoordinateLaw::Logarithmic {
                start,
                stop,
                points_per_interval: third,
                interval,
                direction: if execution == SweepExecution::Continuation {
                    LogDirection::Increasing
                } else {
                    LogDirection::Either
                },
            },
        };
        (law, rest)
    };
    Ok((
        SweepAxis {
            target,
            law,
            execution,
            order: CoordinateOrder::Monotonic,
            cardinality: Cardinality::Nonempty,
        },
        rest,
    ))
}

pub(super) fn step(args: &[String]) -> Result<SweepAxis> {
    let (axis, rest) = parse_axis(args, SweepExecution::Independent)?;
    ensure!(
        rest.is_empty(),
        "PSpice STEP specifies one independent axis"
    );
    Ok(axis)
}

pub(super) fn dc_axes(args: &[String]) -> Result<Vec<SweepAxis>> {
    let (first, rest) = parse_axis(args, SweepExecution::Continuation)?;
    let mut axes = vec![first];
    if !rest.is_empty() {
        let (second, rest) = parse_axis(rest, SweepExecution::Continuation)?;
        ensure!(
            rest.is_empty(),
            "PSpice DC supports one inner and one outer axis"
        );
        axes.push(second);
    }
    Ok(axes)
}

pub(super) fn temperature(args: &[String]) -> Result<SweepAxis> {
    ensure!(
        !args.is_empty() && args.iter().all(|field| scalar(field)),
        "invalid PSpice temperature list"
    );
    Ok(SweepAxis {
        target: SweepTarget::Temperature,
        law: CoordinateLaw::List {
            values: args.to_vec(),
        },
        execution: SweepExecution::Independent,
        order: CoordinateOrder::Declared,
        cardinality: Cardinality::Nonempty,
    })
}

pub(super) fn statistical_directive(name: &str) -> bool {
    matches!(
        name,
        ".MC" | ".MONTE" | ".WCASE" | ".WORSTCASE" | ".DISTRIBUTION"
    )
}

/// Keep source timing operands for candidate binding, but capture the
/// bias-skip selector once as a typed flag. The original source statement
/// retains SKIPBP and the consumer uses the flag with the passive IC policy.
pub(super) fn transient(mut args: Vec<String>) -> Result<(Vec<String>, bool)> {
    let uic = args
        .last()
        .is_some_and(|field| field.eq_ignore_ascii_case("SKIPBP"));
    if uic {
        args.pop();
    }
    ensure!(
        (2..=4).contains(&args.len()) && args.iter().all(|field| scalar(field)),
        "PSpice TRAN requires print step, stop, optional output start/ceiling, and optional SKIPBP"
    );
    Ok((args, uic))
}

#[cfg(test)]
mod tests {
    #[test]
    fn transient_bias_flag_is_not_a_timing_operand() -> Result<()> {
        for (text, skip) in [
            (".TRAN 1u 1m", false),
            (".TRAN 1u 1m skipbp", true),
            (".TRAN/OP 1u 1m SKIPBP", true),
        ] {
            let (timing, flag) = super::transient(super::arguments(text)?)?;
            assert_eq!(timing, ["1u", "1m"]);
            assert_eq!(flag, skip);
        }
        for text in [
            ".TRAN 1u 1m UIC",
            ".TRAN 1u 1m SKIPBP SKIPBP",
            ".TRAN 1u SKIPBP",
            ".TRAN SKIPBP 1u 1m",
        ] {
            assert!(super::transient(super::arguments(text)?).is_err(), "{text}");
        }
        Ok(())
    }

    use super::*;
    use model_preprocess_command::WorkBudget;

    #[test]
    fn descending_linear_magnitude_and_ordered_lists() -> Result<()> {
        let budget = WorkBudget::default();
        let axis = step(&arguments(".step LIN I2 5mA,-2mA,1mA")?)?;
        let bound = axis.bind(parse_spice_constant, &budget)?;
        assert_eq!(bound.len(), 8);
        assert_eq!(bound.value(0).map(f64::to_bits), Some(5e-3_f64.to_bits()));
        assert_eq!(
            bound.value(7).map(f64::to_bits),
            Some((-2e-3_f64).to_bits())
        );
        let axis = step(&arguments(".step RES RMOD(R) LIST 3k 2k 1k")?)?;
        assert_eq!(
            axis.target,
            SweepTarget::ModelParameter {
                family: Some("RES".into()),
                model: "RMOD".into(),
                parameter: "R".into()
            }
        );
        let bound = axis.bind(parse_spice_constant, &budget)?;
        assert_eq!(bound.len(), 3);
        assert_eq!(bound.value(0).map(f64::to_bits), Some(3000_f64.to_bits()));
        for invalid in [".step param r 3 1 0", ".step param r list 2 1 3"] {
            assert!(
                step(&arguments(invalid)?)?
                    .bind(parse_spice_constant, &budget)
                    .is_err(),
                "{invalid}"
            );
        }
        Ok(())
    }

    #[test]
    fn linear_increment_sign_matches_independent_dc_and_step_reference() -> Result<()> {
        let budget = WorkBudget::default();
        let records = include_str!("../../tests/fixtures/pspice-sweep-sign.tsv");
        for row in records.lines().skip(1) {
            let fields: Vec<_> = row.split('\t').collect();
            let [command, start, stop, increment, coordinates] = fields.as_slice() else {
                anyhow::bail!("invalid reference row {row}");
            };
            let axis = match *command {
                "dc" => {
                    let mut axes = dc_axes(&arguments(&format!(".dc VG {start} {stop} {{inc}}"))?)?;
                    axes.pop().context("missing DC axis")?
                }
                "step" => step(&arguments(&format!(
                    ".step PARAM value {start} {stop} {{inc}}"
                ))?)?,
                _ => anyhow::bail!("invalid reference command"),
            };
            // Resolve increment only after candidate binding; a negative
            // literal is not a special parsing case.
            let bound = axis.bind(
                |raw| parse_spice_constant(if raw == "{inc}" { increment } else { raw }),
                &budget,
            );
            if *coordinates == "rejected" {
                assert!(bound.is_err(), "{row}");
                continue;
            }
            let bound = bound?;
            let expected = coordinates
                .split(',')
                .map(str::parse::<f64>)
                .collect::<std::result::Result<Vec<_>, _>>()?;
            assert_eq!(bound.len(), expected.len());
            for (index, value) in expected.into_iter().enumerate() {
                assert_eq!(
                    bound.value(index).map(f64::to_bits),
                    Some(value.to_bits()),
                    "{row}"
                );
            }
        }
        Ok(())
    }

    #[test]
    fn nested_dc_list_and_parameter_bounds_remain_distinct_from_step() -> Result<()> {
        let budget = WorkBudget::default();
        let axes = dc_axes(&arguments(
            ".dc TEMP LIST 0 20 27 50 80 100 PARAM Vsupply {low} 15 .5",
        )?)?;
        assert_eq!(axes.len(), 2);
        assert_eq!(axes[0].target, SweepTarget::Temperature);
        assert_eq!(axes[0].execution, SweepExecution::Continuation);
        assert_eq!(axes[0].bind(parse_spice_constant, &budget)?.len(), 6);
        assert_eq!(
            axes[1].target,
            SweepTarget::Parameter {
                name: "Vsupply".into()
            }
        );
        let bound = axes[1].bind(
            |value| {
                if value == "{low}" {
                    Ok(7.5)
                } else {
                    parse_spice_constant(value)
                }
            },
            &budget,
        )?;
        assert_eq!(bound.len(), 16);
        let axes = dc_axes(&arguments(".dc DEC NPN QFAST(IS) 1e-14 1e-18 5")?)?;
        assert!(axes[0].bind(parse_spice_constant, &budget).is_err());
        let axes = dc_axes(&arguments(".dc V1 0 2 1 V2 0 2 1 V3 0 2 1")?);
        assert!(axes.is_err());
        Ok(())
    }
}
