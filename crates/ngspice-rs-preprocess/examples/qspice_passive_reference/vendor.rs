//! Measured source-network witnesses. Noise analysis is requested natively
//! after source preparation; this deliberately does not qualify QSPICE's
//! analysis-card grammar, output naming, or frequency-grid endpoint policy.
use super::{Sample, Trace, distance, raw, run};
use anyhow::{Context, Result, ensure};
use ngspice_rs_preprocess::{
    Cancellation, InputFormat, ModelTarget, Options, Request, SourceInput, prepare,
};
use serde::Deserialize;
use std::{borrow::Cow, collections::BTreeMap, fs, path::Path, process::Command};

#[derive(Deserialize)]
struct Case {
    name: String,
    deck: String,
    rows: Trace,
}

fn prepare_case(case: &Case, dir: &Path) -> Result<(String, bool)> {
    let noise = case.deck.lines().find(|line| line.starts_with(".noise "));
    let deck = noise.map_or_else(|| case.deck.clone(), |card| case.deck.replace(card, ".op"));
    let source = dir.join("source.cir");
    fs::write(&source, deck)?;
    let bundle = prepare(
        &Request {
            format: InputFormat::QspiceDeck,
            input: SourceInput::File(source),
            libraries: Vec::new(),
            search_paths: Vec::new(),
        },
        &Options {
            model_target: ModelTarget::PreparedSolverV1,
            ..Options::default()
        },
        &Cancellation::default(),
    )?;
    for artifact in bundle.artifacts() {
        fs::write(dir.join(&artifact.filename), &artifact.bytes)?;
    }
    let primary = bundle.primary.filename;
    if let Some(card) = noise {
        let path = dir.join(&primary);
        let deck = fs::read_to_string(&path)?;
        ensure!(
            deck.lines().any(|line| line == ".op"),
            "missing native analysis anchor"
        );
        fs::write(path, deck.replace("\n.op\n", &format!("\n{card}\n")))?;
    }
    Ok((primary, noise.is_some()))
}

fn interpolate_time<'a>(
    rows: &'a Trace,
    time: f64,
    expected: &BTreeMap<String, Sample>,
) -> Result<Cow<'a, BTreeMap<String, Sample>>> {
    let index = rows.partition_point(|row| row.get("time").is_some_and(|[t, _]| *t < time));
    let upper = rows
        .get(index)
        .or_else(|| rows.last())
        .context("empty time trace")?;
    let [end, _] = *upper.get("time").context("missing time coordinate")?;
    if (end - time).abs() <= 1e-15 * time.abs().max(1e-9) {
        return Ok(Cow::Borrowed(upper));
    }
    let lower = index
        .checked_sub(1)
        .and_then(|i| rows.get(i))
        .context("reference before native output")?;
    let [start, _] = *lower.get("time").context("missing time coordinate")?;
    ensure!(
        start < time && time < end,
        "unbracketed reference time {time:e}"
    );
    let fraction = (time - start) / (end - start);
    let values = expected
        .keys()
        .map(|name| {
            let a = lower.get(name).with_context(|| format!("missing {name}"))?;
            let b = upper.get(name).with_context(|| format!("missing {name}"))?;
            Ok((
                name.clone(),
                std::array::from_fn(|i| fraction.mul_add(b[i] - a[i], a[i])),
            ))
        })
        .collect::<Result<BTreeMap<_, _>>>()?;
    Ok(Cow::Owned(values))
}

fn selected_row<'a>(
    rows: &'a Trace,
    index: usize,
    expected: &BTreeMap<String, Sample>,
) -> Result<Cow<'a, BTreeMap<String, Sample>>> {
    if let Some([time, _]) = expected.get("time") {
        return interpolate_time(rows, *time, expected);
    }
    let Some([frequency, _]) = expected.get("frequency") else {
        return rows
            .get(index)
            .map(Cow::Borrowed)
            .context("missing DC/OP point");
    };
    rows.iter()
        .find(|row| {
            row.get("frequency")
                .is_some_and(|[actual, _]| (actual - frequency).abs() <= 1e-8 * frequency.abs())
        })
        .map(Cow::Borrowed)
        .context("missing common frequency")
}

fn compare_row(
    actual: &BTreeMap<String, Sample>,
    expected: &BTreeMap<String, Sample>,
    noise: bool,
) -> Result<usize> {
    let mut count = 0;
    for (name, value) in expected {
        if matches!(name.as_str(), "frequency" | "time") {
            continue;
        }
        let native_name = if noise {
            name.strip_prefix("v(")
                .and_then(|s| s.strip_suffix(')'))
                .context("invalid noise output name")?
        } else {
            name
        };
        let mut sample = *actual
            .get(name)
            .or_else(|| actual.get(native_name))
            .with_context(|| format!("missing {name}"))?;
        if noise {
            ensure!(sample[1] == 0., "complex noise spectrum");
            sample[0] *= sample[0];
        }
        let tolerance = if noise {
            2e-5 * value[0].abs().max(1e-30)
        } else if let Some([time, _]) = expected.get("time") {
            // Refined 1 ns maximum timestep witnesses; compare the initial
            // algebraic solution separately from time integration error.
            if *time == 0. { 1e-10 } else { 2e-7 }
        } else {
            2e-7 * value[0].hypot(value[1]).max(1e-10)
        };
        ensure!(
            distance(sample, *value) <= tolerance,
            "{name}: {sample:?} != {value:?}"
        );
        count += 1;
    }
    Ok(count)
}

fn check_case(case: &Case, solver: &Path) -> Result<usize> {
    let dir = tempfile::tempdir()?;
    let (primary, noise) = prepare_case(case, dir.path())?;
    run(Command::new(solver).current_dir(dir.path()).args([
        "simulate",
        "--format",
        "ascii",
        "--output",
        "actual.raw",
        &primary,
    ]))?;
    let rows = raw(&dir.path().join("actual.raw"))?;
    ensure!(
        !rows.is_empty() && !case.rows.is_empty(),
        "empty reference trace"
    );
    case.rows
        .iter()
        .enumerate()
        .try_fold(0, |count, (index, expected)| {
            let actual = selected_row(&rows, index, expected)?;
            Ok(count
                + compare_row(&actual, expected, noise)
                    .with_context(|| format!("point {index}"))?)
        })
}

pub fn check(solver: &Path, prefix: Option<&str>) -> Result<()> {
    let mut count = 0;
    let mut comparisons = 0;
    let mut failures = Vec::new();
    for fixture in [
        include_str!("../../tests/fixtures/qspice-passive/static.json"),
        include_str!("../../tests/fixtures/qspice-passive/startup-static.json"),
        include_str!("../../tests/fixtures/qspice-passive/multiplicity-noisy.json"),
        include_str!("../../tests/fixtures/qspice-passive/startup-transient.json"),
        include_str!("../../tests/fixtures/qspice-passive/winding-bias-signed-loss.json"),
    ] {
        let cases: Vec<Case> = serde_json::from_str(fixture)?;
        for case in cases
            .iter()
            .filter(|case| prefix.is_none_or(|p| case.name.starts_with(p)))
        {
            count += 1;
            match check_case(case, solver) {
                Ok(passed) => comparisons += passed,
                Err(error) => failures.push(format!("{}: {error:#}", case.name)),
            }
        }
    }
    ensure!(count > 0, "no measured case matches the requested prefix");
    for failure in &failures {
        eprintln!("{failure}");
    }
    let passed_cases = count - failures.len();
    println!(
        "QSPICE64 measured physical networks: {passed_cases}/{count} cases passed, {comparisons} comparisons"
    );
    ensure!(
        failures.is_empty(),
        "{} physical reference cases failed",
        failures.len()
    );
    Ok(())
}
