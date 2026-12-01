//! Read independent reference equations from an immutable native source tree.
use std::{
    path::{Path, PathBuf},
    process::Command,
};

const REVISION: &str = "972dbf45db1e47d18bc4fda5d8bb829aff2d0e05";

pub struct PinnedNativeSource {
    repository: PathBuf,
}

impl PinnedNativeSource {
    pub fn discover() -> Result<Self, String> {
        for ancestor in Path::new(env!("CARGO_MANIFEST_DIR")).ancestors() {
            for suffix in ["projects/ngspice", "ngspice"] {
                let repository = ancestor.join(suffix);
                if !repository.join(".git").exists() {
                    continue;
                }
                let object = format!("{REVISION}:src/spicelib/devices/hisimhv2/hsmhv2eval.c");
                let output = Command::new("git")
                    .arg("-C")
                    .arg(&repository)
                    .args(["cat-file", "-e", &object])
                    .output()
                    .map_err(|error| error.to_string())?;
                if output.status.success() {
                    return Ok(Self { repository });
                }
            }
        }
        Err(format!(
            "ngspice repository containing pinned revision {REVISION} not found"
        ))
    }

    pub fn device_file(&self, path: &str) -> Result<String, String> {
        let object = format!("{REVISION}:src/spicelib/devices/{path}");
        let output = Command::new("git")
            .arg("-C")
            .arg(&self.repository)
            .args(["show", &object])
            .output()
            .map_err(|error| error.to_string())?;
        if !output.status.success() {
            return Err(format!(
                "cannot read native source {object}: {}",
                String::from_utf8_lossy(&output.stderr)
            ));
        }
        String::from_utf8(output.stdout).map_err(|error| error.to_string())
    }
}

/// Execute an extracted C witness through the existing managed compiler.
/// Spool input to a temporary file so large input and output matrices cannot
/// deadlock against each other's pipe capacity.
pub fn run_native<const OUTPUTS: usize, Input: AsRef<[f64]>>(
    source: &str,
    cases: &[Input],
) -> Result<Vec<[f64; OUTPUTS]>, Box<dyn std::error::Error>> {
    use std::{
        fs::{self, File},
        io::{BufWriter, Write as _},
        process::Stdio,
    };

    let temporary = tempfile::tempdir()?;
    let program = temporary.path().join("oracle.c");
    let executable = temporary.path().join("oracle");
    let input = temporary.path().join("input.txt");
    fs::write(&program, source)?;
    let compiled = Command::new("sccache")
        .args(["cc", "-std=c11", "-O2"])
        .arg(&program)
        .args(["-lm", "-o"])
        .arg(&executable)
        .output()?;
    if !compiled.status.success() {
        return Err(format!(
            "native C compilation failed: {}",
            String::from_utf8_lossy(&compiled.stderr)
        )
        .into());
    }
    {
        let mut writer = BufWriter::new(File::create(&input)?);
        for case in cases {
            for (index, value) in case.as_ref().iter().enumerate() {
                if index != 0 {
                    writer.write_all(b" ")?;
                }
                write!(writer, "{value}")?;
            }
            writer.write_all(b"\n")?;
        }
        writer.flush()?;
    }
    let output = Command::new(&executable)
        .stdin(Stdio::from(File::open(&input)?))
        .output()?;
    if !output.status.success() {
        return Err(format!(
            "native C evaluation failed: {}",
            String::from_utf8_lossy(&output.stderr)
        )
        .into());
    }
    let stdout = String::from_utf8(output.stdout)?;
    let mut rows = Vec::with_capacity(cases.len());
    for (index, line) in stdout.lines().enumerate() {
        let mut fields = line.split_whitespace();
        let mut row = [0.; OUTPUTS];
        for value in &mut row {
            *value = fields
                .next()
                .ok_or_else(|| format!("native row {index}: fewer than {OUTPUTS} fields"))?
                .parse::<f64>()?;
            if !value.is_finite() {
                return Err(format!("native row {index}: nonfinite output {value}").into());
            }
        }
        if fields.next().is_some() {
            return Err(format!("native row {index}: more than {OUTPUTS} fields").into());
        }
        rows.push(row);
    }
    if rows.len() != cases.len() {
        return Err(format!(
            "native C emitted {} rows for {} input cases",
            rows.len(),
            cases.len()
        )
        .into());
    }
    Ok(rows)
}
