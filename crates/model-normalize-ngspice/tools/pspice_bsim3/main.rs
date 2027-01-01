//! Reproducible `PSpice` selector witness generation and complete print capture.
mod capture;
mod contract;
mod diagnose;
mod generate;

use anyhow::{Context, Result, bail, ensure};
use std::path::Path;

fn main() -> Result<()> {
    let mut args = std::env::args_os().skip(1);
    let command = args.next().context("usage: pspice_bsim3_witness generate OUTPUT | capture MANIFEST RUNS OUTPUT MODE | diagnose NGSPICE")?;
    match command.to_str() {
        Some("generate") => {
            let output = args.next().context("missing new output directory")?;
            ensure!(args.next().is_none(), "unexpected generate arguments");
            generate::generate(Path::new(&output))
        }
        Some("capture") => {
            let manifest = args.next().context("missing deck manifest")?;
            let runs = args.next().context("missing run directory")?;
            let output = args.next().context("missing new output file")?;
            let mode = args.next().context("missing capture mode")?;
            ensure!(args.next().is_none(), "unexpected capture arguments");
            capture::capture(
                Path::new(&manifest),
                Path::new(&runs),
                Path::new(&output),
                capture::Mode::parse(mode.to_str().context("invalid capture mode")?)?,
            )
        }
        Some("diagnose") => {
            let binary = args.next().context("missing ngspice executable")?;
            ensure!(args.next().is_none(), "unexpected diagnose arguments");
            diagnose::diagnose(Path::new(&binary))
        }
        _ => bail!("unknown witness command"),
    }
}
