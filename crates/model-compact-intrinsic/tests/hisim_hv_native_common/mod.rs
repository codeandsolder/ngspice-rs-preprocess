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
