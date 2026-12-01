use anyhow::Result;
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
