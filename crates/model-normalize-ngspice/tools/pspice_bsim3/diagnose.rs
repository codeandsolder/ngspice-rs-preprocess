//! Native and ngspice `PSpice`-compatible dispatch diagnostic, not vendor evidence.
use super::contract::SELECTORS;
use anyhow::{Context, Result, ensure};
use model_preprocess_command::{Cancellation, ProcessLimits, capture};
use std::{collections::BTreeMap, ffi::OsString, fmt::Write, fs, path::Path};

const NAMES: [&str; 5] = ["id", "gm", "gds", "gmbs", "capbd"];

fn deck(level: u8, version: Option<&str>) -> Result<String> {
    let selector = version.map_or_else(String::new, |value| format!(" version={value}"));
    let mut deck = format!("BSIM3 selector characterization
Vd d 0 0.1
Vg g 0 0.8
Vb b 0 -0.2
M1 d g 0 b mm l=1u w=5u ad=10p as=10p pd=12u ps=12u nrd=0 nrs=0 m=2
.model mm nmos level={level}{selector} vth0=.6 k1=.5 k2=-.02 tox=8n capmod=3 mobmod=1 rdsw=150 cj=1m cjsw=2e-10 cjswg=3e-10 tcj=.001 tcjsw=.002 tcjswg=.003 noimod=4 kf=1e-25
.options temp=27 tnom=27 bypass=0 reltol=1e-10 abstol=1e-15 vntol=1e-12
.control
set numdgt=17
set num_threads=1
");
    for temp in [27, 77, 77, 27] {
        write!(deck, "set temp={temp}\nop\nprint")?;
        for name in NAMES {
            write!(deck, " @m1[{name}]")?;
        }
        deck.push('\n');
    }
    deck.push_str("showmod m1\nquit\n.endc\n.end\n");
    Ok(deck)
}

fn sample(
    binary: &Path,
    root: &Path,
    native: bool,
    level: u8,
    version: Option<&str>,
) -> Result<Vec<f64>> {
    fs::write(root.join("probe.cir"), deck(level, version)?)?;
    fs::write(
        root.join(".spiceinit"),
        if native { "" } else { "set ngbehavior=psa\n" },
    )?;
    let mut arguments = Vec::<OsString>::new();
    if native {
        arguments.push("-n".into());
    }
    arguments.extend(["-b".into(), "probe.cir".into()]);
    let result = capture(
        binary,
        root,
        &arguments,
        &[],
        ProcessLimits::default(),
        &Cancellation::default(),
    )?;
    let stdout = std::str::from_utf8(&result.stdout)?;
    ensure!(
        result.status.success() && stdout.matches("No. of Data Rows : 1").count() == 4,
        "diagnostic failed: {stdout}\n{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let mut values = Vec::new();
    for name in NAMES {
        let key = format!("@m1[{name}]");
        let matches = stdout
            .lines()
            .filter_map(|line| {
                let (field, value) = line.split_once('=')?;
                (field.trim() == key).then_some(value.trim())
            })
            .map(str::parse::<f64>)
            .collect::<std::result::Result<Vec<_>, _>>()?;
        ensure!(
            matches.len() == 4 && matches.iter().all(|value| value.is_finite()),
            "incomplete diagnostic {key}"
        );
        values.extend(matches);
    }
    Ok(values)
}

fn same(a: &[f64], b: &[f64]) -> bool {
    a.len() == b.len()
        && a.iter()
            .zip(b)
            .all(|(&x, &y)| (x - y).abs() <= (1e-9 * x.abs().max(y.abs())).max(1e-22))
}

fn show_caps(values: &[f64]) -> String {
    values
        .iter()
        .skip(16)
        .map(|value| format!("{value:.14e}"))
        .collect::<Vec<_>>()
        .join(" ")
}

pub fn diagnose(binary: &Path) -> Result<()> {
    let binary = binary.canonicalize()?;
    let root = tempfile::tempdir()?;
    let mut references = BTreeMap::new();
    for version in ["3.2", "3.2.2", "3.2.3", "3.2.4", "3.3"] {
        let values = sample(&binary, root.path(), true, 8, Some(version))?;
        println!(
            "native {version} capbd {} gm {:.14e}",
            show_caps(&values),
            values.get(4).context("missing gm")?
        );
        references.insert(version, values);
    }
    for level in [6, 7] {
        for version in SELECTORS
            .into_iter()
            .filter(|version| *version != Some("3.1"))
        {
            let label = version.unwrap_or("omitted");
            match sample(&binary, root.path(), false, level, version) {
                Ok(values) => {
                    let matched = references
                        .iter()
                        .filter(|(_, reference)| same(&values, reference))
                        .map(|(version, _)| *version)
                        .collect::<Vec<_>>()
                        .join(",");
                    let matched = if matched.is_empty() {
                        "distinct"
                    } else {
                        &matched
                    };
                    println!("psa {level} {label} {matched} {}", show_caps(&values));
                }
                Err(error) => {
                    println!("psa {level} {label} ERROR");
                    eprintln!("{error:#}");
                }
            }
        }
    }
    Ok(())
}
