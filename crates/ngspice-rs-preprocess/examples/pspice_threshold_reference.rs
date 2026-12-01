//! Verify the actual prepared threshold-switch network against analytic
//! DC hysteresis and control-loading laws, without a vendor TD assumption.
use anyhow::{Context, Result, ensure};
use ngspice_rs_preprocess::{
    Cancellation, InputFormat, ModelTarget, Options, Request, SourceInput, prepare,
};
use std::{fs, path::Path, process::Command};

fn deck(delay: &str) -> String {
    format!(
        "PSpice short-transition reference\n\
         .options gmin=1e-9\n\
         .param threshold=-1 delay={delay}\n\
         .model BASE VSWITCH(VT={{threshold}} VH=.5 TD={{delay}} RON=10 ROFF=1000)\n\
         .subckt CELL p q cp cn PARAMS: threshold=99 delay=2n local_r=10\n\
         .model CHILD AKO:BASE VSWITCH(RON={{local_r}})\n\
         S1 p q cp cn CHILD\n\
         .ends CELL\n\
         Vcontrol c ref 0\n\
         Vref ref 0 .25\n\
         Vbias p 0 1\n\
         Gcontrol 0 sense c ref 1m\n\
         Vsense sense 0 0\n\
         X1 p out1 c ref CELL PARAMS: local_r=10\n\
         X2 p out2 c ref CELL PARAMS: local_r=20\n\
         W1 p out3 Vsense CURRENT\n\
         .model CURRENT ISWITCH(IT=-1m IH=.5m TD={{delay}} RON=30 ROFF=1000)\n\
         R1 out1 0 100\n\
         R2 out2 0 100\n\
         R3 out3 0 100\n\
         .end\n"
    )
}

fn run(solver: &Path, delay: &str, sweep: &str) -> Result<std::process::Output> {
    let directory = tempfile::tempdir()?;
    let source = directory.path().join("source.cir");
    fs::write(&source, deck(delay))?;
    let bundle = prepare(
        &Request {
            format: InputFormat::PspiceDeck,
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
        fs::write(directory.path().join(&artifact.filename), &artifact.bytes)?;
    }
    // The PSpice adapter exports analysis intent separately. This witness
    // supplies a native DC analysis to the resulting electrical deck.
    let primary = directory.path().join(&bundle.primary.filename);
    let text = fs::read_to_string(&primary)?;
    let circuit = text
        .trim_end()
        .strip_suffix(".end")
        .context("missing deck terminator")?;
    fs::write(
        &primary,
        format!(
            "{circuit}.dc Vcontrol {sweep}\n.print dc v(out1) v(out2) v(out3) i(vcontrol) i(vsense)\n.end\n"
        ),
    )?;
    Command::new(solver)
        .current_dir(directory.path())
        .args([
            "simulate",
            "--output",
            "actual.raw",
            &bundle.primary.filename,
        ])
        .output()
        .context("run prepared threshold-switch witness")
}

fn close(actual: f64, expected: f64, label: &str) -> Result<()> {
    let tolerance = 1e-9f64.mul_add(expected.abs(), 1e-15);
    ensure!(
        actual.is_finite() && (actual - expected).abs() <= tolerance,
        "{label}: {actual:e} != {expected:e}"
    );
    Ok(())
}

fn check(solver: &Path, rising: bool) -> Result<()> {
    let sweep = if rising { "-2 0 .25" } else { "0 -2 -.25" };
    let output = run(solver, "0", sweep)?;
    let stdout = std::str::from_utf8(&output.stdout)?;
    ensure!(
        output.status.success(),
        "{stdout}\n{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let mut count = 0;
    for line in stdout.lines() {
        let mut fields = line.split_whitespace();
        let Some(index) = fields.next().and_then(|field| field.parse::<usize>().ok()) else {
            continue;
        };
        let values = fields
            .map(str::parse::<f64>)
            .collect::<std::result::Result<Vec<_>, _>>()?;
        let [control, out1, out2, out3, drive, sense] = values.as_slice() else {
            anyhow::bail!("unexpected printed DC row {line}");
        };
        ensure!(index == count && index < 9, "unexpected DC point {index}");
        let expected_control = if rising {
            0.25f64.mul_add(f64::from(u32::try_from(index)?), -2.)
        } else {
            -0.25 * f64::from(u32::try_from(index)?)
        };
        close(*control, expected_control, "sweep coordinate")?;
        // Rising equality switches on; falling equality retains the on state.
        let on = if rising {
            *control >= -0.5
        } else {
            *control >= -1.5
        };
        for (actual, resistance) in [(*out1, 10.), (*out2, 20.), (*out3, 30.)] {
            let resistance = if on { resistance } else { 1000. };
            close(actual, 100. / (100. + resistance), "loaded switch output")?;
        }
        close(*drive, -2e-9 * control, "two differential GMIN shunts")?;
        close(*sense, 1e-3 * control, "signed named branch current")?;
        count += 1;
    }
    ensure!(count == 9, "incomplete DC witness: {count} points");
    println!("{sweep}: {count} points, all analytic checks passed");
    Ok(())
}

const USAGE: &str = "usage: pspice_threshold_reference SPICE_RS";

fn main() -> Result<()> {
    let mut args = std::env::args_os().skip(1);
    let solver = fs::canonicalize(args.next().context(USAGE)?)?;
    ensure!(args.next().is_none(), "{USAGE}");
    check(&solver, true)?;
    check(&solver, false)?;
    let rejected = run(&solver, "2n", "-2 0 .25")?;
    ensure!(
        !rejected.status.success()
            && String::from_utf8_lossy(&rejected.stderr).contains("qualified cancellation policy"),
        "nonzero TD must retain its value and reject unqualified cancellation: {}\n{}",
        String::from_utf8_lossy(&rejected.stdout),
        String::from_utf8_lossy(&rejected.stderr)
    );
    println!("Nonzero candidate TD rejected without assuming a cancellation law");
    Ok(())
}
