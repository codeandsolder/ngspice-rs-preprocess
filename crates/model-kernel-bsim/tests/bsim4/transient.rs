//! Independent transient residual qualification at accepted native time points.

use std::{
    fmt::Write as _,
    io::Write as _,
    process::{Command, Stdio},
};

use super::{
    Artifact, Bsim4Kernel, Case, REVISIONS, TestResult, close, node_name, sample, source_fields,
};

fn deck(case: Case, artifact: &Artifact<Bsim4Kernel>) -> TestResult<String> {
    let polarity = if case.sign > 0. { "nmos" } else { "pmos" };
    let version = case.revision.version();
    let model = source_fields(case.model_fields());
    let instance = source_fields(Case::instance_fields());
    let mut deck = String::from("Native BSIM4 full topology transient witness\n");
    let values = case.coordinates(artifact);
    for (row, (node, amplitude, frequency)) in [
        ("d", 0.05, 3e9),
        ("g", 0.18, 10e9),
        ("s", 0.02, 5e9),
        ("b", 0.015, 7e9),
    ]
    .into_iter()
    .enumerate()
    {
        writeln!(
            deck,
            "v{node} {node} 0 sin({} {} {frequency})",
            values[row],
            case.sign * amplitude,
        )?;
    }
    writeln!(
        deck,
        "m1 d g s b n {instance}\n.model n {polarity} level=54 version={version} {model}\n.options temp=57 tnom=27 gmin=1e-12 reltol=1e-8 abstol=1e-17 vntol=1e-11 method=gear maxord=1 bypass=0\n.control\nset num_threads=1\nset numdgt=17\nset wr_singlescale"
    )?;
    let nodes = artifact
        .descriptor()
        .equations
        .iter()
        .map(|row| node_name(&row.name))
        .collect::<TestResult<Vec<_>>>()?;
    let voltages = nodes
        .iter()
        .map(|node| format!("v({node})"))
        .collect::<Vec<_>>()
        .join(" ");
    let mut vectors = format!("{voltages} i(vd) i(vg) i(vs) i(vb)");
    if case.nqs {
        vectors.push_str(" @m1[qdef] @m1[qg] @m1[qb] @m1[gtau]");
    }
    writeln!(
        deck,
        "save {vectors}\ntran 0.1p 50p 0 0.1p\nwrdata trace.tsv {vectors}\nquit\n.endc\n.end"
    )?;
    Ok(deck)
}

fn trace(deck: &str, columns: usize) -> TestResult<Vec<Vec<f64>>> {
    let directory = tempfile::tempdir()?;
    let mut child = Command::new("timeout")
        .current_dir(directory.path())
        .args(["15s", "ngspice", "-b", "-n"])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()?;
    child
        .stdin
        .take()
        .ok_or("missing native stdin")?
        .write_all(deck.as_bytes())?;
    let output = child.wait_with_output()?;
    let stdout = String::from_utf8_lossy(&output.stdout);
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        output.status.success()
            && !stdout.contains("aborted")
            && !stderr.contains("unrecognized parameter"),
        "{deck}\n{stdout}\n{stderr}"
    );
    let data = std::fs::read_to_string(directory.path().join("trace.tsv"))?;
    let mut trace = Vec::new();
    for line in data.lines() {
        let row = line
            .split_whitespace()
            .map(str::parse::<f64>)
            .collect::<Result<Vec<_>, _>>()?;
        assert_eq!(row.len(), columns);
        trace.push(row);
    }
    assert!(trace.len() > 400, "{deck}\n{stdout}\n{stderr}");
    Ok(trace)
}

fn check(case: Case) -> TestResult<usize> {
    let (artifact, prepared) = case.compile()?;
    let width = artifact.descriptor().equations.len();
    let trace = trace(
        &deck(case, &artifact)?,
        width + 5 + 4 * usize::from(case.nqs),
    )?;
    let deficit = artifact.metadata(&prepared)?.layout.deficit;
    let mut previous = sample(&artifact, &prepared, &trace[0][1..=width])?;
    let mut count = 0;
    for (step, pair) in trace.windows(2).enumerate() {
        let before = &pair[0];
        let now = &pair[1];
        let dt = now[0] - before[0];
        assert!(dt > 0.);
        let current = sample(&artifact, &prepared, &now[1..=width])?;
        for (row, (&f, &q)) in current.f.iter().zip(&current.q).enumerate() {
            let storage = (q - previous.q[row]) / dt;
            if deficit == Some(row) {
                // Native transient Newton acceptance does not require the
                // internal charge equation to have zero exact residual.
                // Its public asks independently expose both constitutive
                // values at each accepted load. OP lacks intrinsic Q asks.
                let native = |point: &[f64]| {
                    let asks = &point[width + 5..];
                    let multiplier = 2.;
                    let rate_multiplier = if case.revision == super::Bsim4Revision::V464 {
                        multiplier
                    } else {
                        1.
                    };
                    let native_f = case.sign * rate_multiplier * asks[0] * asks[3];
                    let native_q = case.sign
                        * (multiplier
                            * model_compact_intrinsic::PreparedBsim4NativeNqs::STATE_SCALE
                            * asks[0]
                            + asks[1]
                            + asks[2]);
                    (native_f, native_q)
                };
                let (native_f, native_q) = native(now);
                close("deficit F", f, native_f, 2e-6, 2e-10);
                close("deficit Q", q, native_q, 2e-6, 1e-25);
                if step > 0 {
                    let native_storage = (native_q - native(before).1) / dt;
                    close(
                        "deficit integrated residual",
                        f + storage,
                        native_f + native_storage,
                        2e-6,
                        2e-6_f64.mul_add(f.abs().max(storage.abs()), 2e-10),
                    );
                }
                count += 1;
                continue;
            }
            let expected = now[width + 1..width + 5].get(row).map_or(0., |i| -i);
            let scale = f.abs().max(storage.abs());
            close(
                &format!("{case:?} native transient t={:e} row={row}", now[0]),
                f + storage,
                expected,
                2e-6,
                2e-6_f64.mul_add(scale, 2e-10),
            );
            count += 1;
        }
        previous = current;
    }
    Ok(count)
}

#[test]
#[ignore = "requires independent ngspice 47 on PATH"]
fn native_full_topology_transient_residual() -> TestResult {
    let mut count = 0;
    for revision in REVISIONS {
        for sign in [1., -1.] {
            for reverse in [false, true] {
                for (gate, body, series, nqs) in [
                    (0, 0, 0, false),
                    (1, 1, 1, true),
                    (2, 2, 1, false),
                    (3, 2, 1, true),
                ] {
                    count += check(Case {
                        revision,
                        sign,
                        gate,
                        body,
                        series,
                        nqs,
                        ac_nqs: false,
                        thermal: 0,
                        reverse,
                    })?;
                }
            }
        }
    }
    assert!(count > 50_000);
    eprintln!("validated {count} native backward-Euler residual components");
    Ok(())
}
