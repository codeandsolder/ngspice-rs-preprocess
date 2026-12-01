//! Execute independently authored `PSpice` witnesses through the complete
//! prepared-bundle consumer, including original analysis and output intent.
//! No reference model parameters, source directives or circuit rows are
//! rewritten for the solver.
use anyhow::{Context, Result, ensure};
use ngspice_rs_preprocess::{
    Cancellation, InputFormat, ModelTarget, Options, Request, SourceInput,
    bundle::{validate, write_manifest},
    prepare,
};
use serde::Deserialize;
use std::{fs, path::Path, process::Command};

type Row = [f64; 4];

#[derive(Deserialize)]
struct Edge {
    before: Row,
    after: Row,
}

#[derive(Deserialize)]
struct Witness {
    name: String,
    deck: String,
    dc: Option<Vec<Row>>,
    continuous: Option<Vec<Row>>,
    initial: Option<Row>,
    transitions: Option<Vec<Edge>>,
    #[serde(rename = "final")]
    last: Option<Row>,
    rejected: Option<String>,
}

const RECORDS: &str = include_str!(
    "../../model-normalize-ngspice/tests/fixtures/pspice-digital/threshold-switch-witness.jsonl"
);
const USAGE: &str = "usage: pspice_threshold_reference SPICE_RS [CASE_PREFIX]";

/// Invoke the public consumer with a fully materialized bundle. The
/// original source is deliberately removed before native execution.
fn run(solver: &Path, deck: &str) -> Result<std::process::Output> {
    let directory = tempfile::tempdir()?;
    let source = directory.path().join("source.cir");
    fs::write(&source, deck)?;
    let bundle = prepare(
        &Request {
            format: InputFormat::PspiceDeck,
            input: SourceInput::File(source.clone()),
            libraries: Vec::new(),
            search_paths: Vec::new(),
        },
        &Options {
            model_target: ModelTarget::PreparedSolverV1,
            ..Options::default()
        },
        &Cancellation::default(),
    )?;
    validate(&bundle)?;
    let output = directory.path().join("prepared");
    fs::create_dir(&output)?;
    for artifact in bundle.artifacts() {
        fs::write(output.join(&artifact.filename), &artifact.bytes)?;
    }
    write_manifest(&bundle, fs::File::create(output.join("manifest.json"))?)?;
    fs::remove_file(source)?;
    Command::new(solver)
        .current_dir(directory.path())
        .args([
            "simulate-bundle",
            "--format",
            "ascii",
            "--output",
            "actual.raw",
        ])
        .arg(&output)
        .output()
        .context("run prepared threshold-switch witness")
}

fn print_rows(stdout: &str) -> Result<Vec<Row>> {
    let mut rows = Vec::new();
    let mut table = false;
    for line in stdout.lines() {
        let mut fields = line.split_whitespace();
        let Some(first) = fields.next() else {
            continue;
        };
        if first == "point" {
            ensure!(!table, "unexpected second printed plot");
            let columns: Vec<_> = fields.collect();
            let [_, control, voltage, current] = columns.as_slice() else {
                anyhow::bail!("unexpected printed columns {columns:?}");
            };
            ensure!(
                control.eq_ignore_ascii_case("v(3)")
                    && voltage.eq_ignore_ascii_case("v(2)")
                    && current.eq_ignore_ascii_case("i(vd)"),
                "unexpected printed columns {columns:?}"
            );
            table = true;
            continue;
        }
        let Some(index) = first.parse::<usize>().ok().filter(|_| table) else {
            continue;
        };
        let row: Row = fields
            .map(str::parse::<f64>)
            .collect::<std::result::Result<Vec<_>, _>>()?
            .try_into()
            .map_err(|row: Vec<_>| anyhow::anyhow!("unexpected printed row {row:?}"))?;
        ensure!(
            index == rows.len() && row.iter().all(|value| value.is_finite()),
            "invalid printed row {index}: {row:?}"
        );
        rows.push(row);
    }
    ensure!(!rows.is_empty(), "missing printed results: {stdout}");
    Ok(rows)
}

fn close(actual: f64, expected: f64, relative: f64, absolute: f64) -> Result<()> {
    let tolerance = relative.mul_add(expected.abs(), absolute);
    ensure!(
        actual.is_finite() && (actual - expected).abs() <= tolerance,
        "{actual:.17e} != {expected:.17e} (bound {tolerance:e})"
    );
    Ok(())
}

fn numeric(actual: Row, expected: Row) -> Result<()> {
    // The independently qualified continuous resistance comparison uses
    // 1 uV absolute and 1 ppm relative at the 100-ohm load. Current follows
    // the same voltage error bound divided by that measured load.
    for (a, e, absolute) in [
        (actual[1], expected[1], 1e-6),
        (actual[2], expected[2], 1e-6),
        (actual[3], expected[3], 1e-8),
    ] {
        close(a, e, 1e-6, absolute)?;
    }
    Ok(())
}

fn rail(row: Row) -> Result<bool> {
    let on = row[2] > 0.5;
    let voltage = if on { 100. / 110. } else { 100. / 1100. };
    close(row[2], voltage, 1e-9, 1e-12)?;
    close(row[3], -voltage / 100., 1e-9, 1e-14)?;
    Ok(on)
}

fn interpolate(rows: &[Row], time: f64) -> Result<Row> {
    let index = rows.partition_point(|row| row[0] < time);
    if index == 0 {
        close(rows[0][0], time, 0., 2e-15)?;
        return Ok(rows[0]);
    }
    if index == rows.len() {
        let last = *rows.last().context("missing transient endpoint")?;
        close(last[0], time, 0., 2e-15)?;
        return Ok(last);
    }
    let before = rows[index - 1];
    let after = rows[index];
    let fraction = (time - before[0]) / (after[0] - before[0]);
    let mut row = before;
    row[0] = time;
    for column in 1..row.len() {
        row[column] = (after[column] - before[column]).mul_add(fraction, before[column]);
    }
    Ok(row)
}

fn check_transient(rows: &[Row], initial: Row, last: Row, edges: &[Edge]) -> Result<()> {
    let first = *rows.first().context("missing transient start")?;
    let end = *rows.last().context("missing transient end")?;
    close(first[0], initial[0], 0., 2e-15)?;
    close(end[0], last[0], 0., 2e-15)?;
    numeric(first, initial)?;
    numeric(end, last)?;
    let states = rows.iter().copied().map(rail).collect::<Result<Vec<_>>>()?;
    let actual = rows
        .windows(2)
        .zip(states.windows(2))
        .filter_map(|(pair, state)| {
            (state[0] != state[1]).then_some((pair[0][0], pair[1][0], state[1]))
        })
        .collect::<Vec<_>>();
    ensure!(
        actual.len() == edges.len(),
        "expected {} edges, got {actual:?}",
        edges.len()
    );
    for ((before, after, on), edge) in actual.into_iter().zip(edges) {
        ensure!(on == (edge.after[2] > 0.5), "incorrect output transition");
        // These are reference *print brackets*, not internal event times.
        // Compare intervals directly, with the established 2 fs numerical
        // allowance; never treat interpolated vendor print rows as a ramp.
        ensure!(
            before <= edge.after[0] + 2e-15 && after >= edge.before[0] - 2e-15,
            "native [{before:e}, {after:e}] outside reference [{:e}, {:e}]",
            edge.before[0],
            edge.after[0]
        );
    }
    Ok(())
}

impl Witness {
    fn verify(&self, solver: &Path) -> Result<()> {
        let output = run(solver, &self.deck)?;
        let stdout = std::str::from_utf8(&output.stdout)?;
        let stderr = String::from_utf8_lossy(&output.stderr);
        if let Some(reason) = &self.rejected {
            let diagnostic = stderr.to_ascii_lowercase();
            let delay = diagnostic.contains("delay")
                && (diagnostic.contains("negative") || diagnostic.contains("invalid"));
            let hysteresis = diagnostic.contains("hysteresis")
                && (diagnostic.contains("negative") || diagnostic.contains("invalid"));
            let expected = match reason.as_str() {
                "negative TD" => delay,
                "negative IH" => hysteresis,
                "negative TD and IH" => delay || hysteresis,
                _ => anyhow::bail!("unknown reference rejection {reason}"),
            };
            ensure!(
                !output.status.success() && expected,
                "expected {reason}: {stdout}\n{stderr}"
            );
            return Ok(());
        }
        ensure!(output.status.success(), "{stdout}\n{stderr}");
        let rows = print_rows(stdout)?;
        if let Some(dc) = &self.dc {
            ensure!(
                rows.len() == dc.len(),
                "expected {} DC points, got {}",
                dc.len(),
                rows.len()
            );
            for (&actual, &expected) in rows.iter().zip(dc) {
                close(actual[0], expected[0], 1e-10, 1e-12)?;
                numeric(actual, expected)?;
            }
            return Ok(());
        }
        ensure!(
            rows.windows(2).all(|pair| pair[0][0] <= pair[1][0]),
            "nonmonotonic transient"
        );
        if let Some(samples) = &self.continuous {
            for &expected in samples {
                numeric(interpolate(&rows, expected[0])?, expected)?;
            }
            return Ok(());
        }
        check_transient(
            &rows,
            self.initial.context("missing measured initial state")?,
            self.last.context("missing measured final state")?,
            self.transitions
                .as_deref()
                .context("missing measured transitions")?,
        )
    }
}

fn main() -> Result<()> {
    let mut args = std::env::args_os().skip(1);
    let solver = fs::canonicalize(args.next().context(USAGE)?)?;
    let prefix = args
        .next()
        .map(|value| value.to_string_lossy().into_owned());
    ensure!(args.next().is_none(), "{USAGE}");
    let mut passed = 0;
    let mut failed = 0;
    for line in RECORDS.lines() {
        let witness: Witness = serde_json::from_str(line)?;
        if prefix
            .as_ref()
            .is_some_and(|prefix| !witness.name.starts_with(prefix))
        {
            continue;
        }
        match witness.verify(&solver) {
            Ok(()) => {
                passed += 1;
                println!("PASS {}", witness.name);
            }
            Err(error) => {
                failed += 1;
                eprintln!("FAIL {}: {error:#}", witness.name);
            }
        }
    }
    ensure!(passed + failed > 0, "no matching reference witnesses");
    ensure!(failed == 0, "{passed} passed, {failed} failed");
    println!("{passed} complete prepared-bundle witnesses passed");
    Ok(())
}
