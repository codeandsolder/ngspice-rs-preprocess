use anyhow::{Result, bail, ensure};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::{collections::BTreeMap, fmt::Write};

pub const SELECTORS: [Option<&str>; 14] = [
    None,
    Some("3.1"),
    Some("3.2"),
    Some("3.20"),
    Some("3.21"),
    Some("3.22"),
    Some("3.23"),
    Some("3.24"),
    Some("3.2.0"),
    Some("3.2.1"),
    Some("3.2.2"),
    Some("3.2.3"),
    Some("3.2.4"),
    Some("3.3"),
];

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
pub struct Spec {
    pub file: String,
    pub level: u8,
    pub selector: Option<String>,
    pub polarity: String,
    pub analysis: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub geometry: Option<u8>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub excited: Option<String>,
}

#[derive(Deserialize, Serialize)]
pub struct Archive {
    pub provenance: String,
    pub capture: String,
    pub cases: Vec<Case>,
    pub tables_by_sha256: BTreeMap<String, Vec<Table>>,
}

#[derive(Deserialize, Serialize)]
pub struct Case {
    #[serde(flatten)]
    pub spec: Spec,
    pub errors: Vec<String>,
    pub warnings: Vec<String>,
    pub printed_version: Vec<String>,
    pub information: Vec<String>,
    pub row_count: usize,
    pub table_sha256: Option<String>,
    pub deck_sha256: String,
    pub output_sha256: String,
    pub runner_sha256: String,
}

// Alphabetical fields match the canonical sorted-key JSON table digest.
#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
pub struct Table {
    pub analysis: String,
    pub columns: Vec<String>,
    pub rows: Vec<Vec<String>>,
    pub temperature_c: String,
}

pub fn digest_bytes(bytes: &[u8]) -> Result<String> {
    let mut result = String::with_capacity(64);
    for byte in Sha256::digest(bytes) {
        write!(result, "{byte:02x}")?;
    }
    Ok(result)
}

pub fn digest(tables: &[Table]) -> Result<String> {
    digest_bytes(&serde_json::to_vec(tables)?)
}

pub(super) const TEMPERATURES: [&str; 2] = ["27.000", "77.000"];
pub(super) const PRINT_NUMBER_PATTERN: &str = r"^[+-]?\d+\.\d+E[+-]\d+$";

pub(super) struct Expected {
    pub(super) analysis: &'static str,
    pub(super) scale: &'static str,
    pub(super) columns: &'static [&'static str],
    pub(super) grid: Vec<String>,
}

impl Expected {
    pub(super) fn new(spec: &Spec) -> Result<Self> {
        let (analysis, scale, columns, grid) = match spec.analysis.as_str() {
            "admission" => {
                let sign = if spec.polarity == "PMOS" { "-" } else { "" };
                (
                    "DC TRANSFER CURVES",
                    "VG",
                    &["I(VD)", "I(VS)", "I(VB)"][..],
                    (1..=19)
                        .map(|i| format!("{sign}{}.{}", i / 10, i % 10))
                        .collect(),
                )
            }
            "ac" => (
                "AC ANALYSIS",
                "FREQ",
                &[
                    "IR(VD)", "II(VD)", "IR(VG)", "II(VG)", "IR(VS)", "II(VS)", "IR(VB)", "II(VB)",
                ][..],
                ["1e6", "5.005e8", "1e9"]
                    .into_iter()
                    .map(str::to_owned)
                    .collect(),
            ),
            "transient" => (
                "TRANSIENT ANALYSIS",
                "TIME",
                &["I(VD)", "I(VG)", "I(VS)", "I(VB)"][..],
                (0..=50).map(|i| format!("{i}e-10")).collect(),
            ),
            other => bail!("unknown analysis {other}"),
        };
        Ok(Self {
            analysis,
            scale,
            columns,
            grid,
        })
    }

    pub(super) fn check_grid(&self, axis: &[&str]) -> Result<()> {
        ensure!(axis.len() == self.grid.len(), "incomplete grid");
        // Some NUMDGT=8 coordinates are rounded through binary32.
        // Match only the exact decimal target or its printed binary32
        // representation, never an arbitrary numerical tolerance.
        for (printed, target) in axis.iter().zip(&self.grid) {
            let actual = printed.parse::<f64>()?.to_bits();
            let ideal = target.parse::<f64>()?.to_bits();
            let rounded = format!("{:.7e}", target.parse::<f32>()?)
                .parse::<f64>()?
                .to_bits();
            ensure!(
                actual == ideal || actual == rounded,
                "unexpected grid coordinate {printed}, wanted {target}"
            );
        }
        Ok(())
    }
}
