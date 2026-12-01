//! Integrity and completeness of the independent vendor witness archive.
//! These are reference-data checks, not a claim that the native physical
//! implementation matches a licensed `PSpice` BSIM3.2 engine.
use anyhow::{Context, Result};
use std::collections::{BTreeMap, BTreeSet};

#[path = "../tools/pspice_bsim3/contract.rs"]
mod contract;
use contract::{Archive, Case, SELECTORS, Table, digest};

type Identity<'a> = (
    u8,
    Option<&'a str>,
    &'a str,
    &'a str,
    Option<u8>,
    Option<&'a str>,
);

impl Case {
    fn identity(&self) -> Identity<'_> {
        (
            self.spec.level,
            self.spec.selector.as_deref(),
            &self.spec.polarity,
            &self.spec.analysis,
            self.spec.geometry,
            self.spec.excited.as_deref(),
        )
    }

    fn default_identity(&self) -> Identity<'_> {
        let (level, _, polarity, analysis, geometry, excited) = self.identity();
        (level, None, polarity, analysis, geometry, excited)
    }

    fn restricted(&self) -> bool {
        self.spec.level == 7 && !matches!(self.spec.selector.as_deref(), None | Some("3.1"))
    }
}

fn expected_identities() -> BTreeSet<Identity<'static>> {
    let mut cases = BTreeSet::new();
    for level in [6, 7] {
        for selector in SELECTORS {
            for polarity in ["NMOS", "PMOS"] {
                cases.insert((level, selector, polarity, "admission", None, None));
                if level == 7 && matches!(selector, None | Some("3.1")) {
                    cases.insert((level, selector, polarity, "transient", None, None));
                    for geometry in [0, 1] {
                        for excited in ["D", "G", "S", "B"] {
                            cases.insert((
                                level,
                                selector,
                                polarity,
                                "ac",
                                Some(geometry),
                                Some(excited),
                            ));
                        }
                    }
                }
            }
        }
    }
    cases
}

fn valid_digest(digest: &str) -> bool {
    digest.len() == 64
        && digest
            .bytes()
            .all(|byte| byte.is_ascii_digit() || (b'a'..=b'f').contains(&byte))
}

fn validate_tables(case: &Case, tables: &[Table]) -> Result<usize> {
    let (analysis, columns, rows, first, last) = match case.spec.analysis.as_str() {
        "admission" => (
            "DC TRANSFER CURVES",
            &["VG", "I(VD)", "I(VS)", "I(VB)"][..],
            19,
            0.1,
            1.9,
        ),
        "ac" => (
            "AC ANALYSIS",
            &[
                "FREQ", "IR(VD)", "II(VD)", "IR(VG)", "II(VG)", "IR(VS)", "II(VS)", "IR(VB)",
                "II(VB)",
            ][..],
            3,
            1e6,
            1e9,
        ),
        "transient" => (
            "TRANSIENT ANALYSIS",
            &["TIME", "I(VD)", "I(VG)", "I(VS)", "I(VB)"][..],
            51,
            0.,
            5e-9,
        ),
        other => anyhow::bail!("unexpected analysis {other}"),
    };
    assert_eq!(tables.len(), 2, "{}", case.spec.file);
    let direction = if case.spec.analysis == "admission" && case.spec.polarity == "PMOS" {
        -1.
    } else {
        1.
    };
    for (table, temperature) in tables.iter().zip(["27.000", "77.000"]) {
        assert_eq!(table.temperature_c, temperature, "{}", case.spec.file);
        assert_eq!(table.analysis, analysis, "{}", case.spec.file);
        assert_eq!(table.columns, columns, "{}", case.spec.file);
        assert_eq!(table.rows.len(), rows, "{}", case.spec.file);
        let mut previous = f64::NEG_INFINITY;
        for row in &table.rows {
            assert_eq!(row.len(), columns.len(), "{}", case.spec.file);
            let mut numbers = row.iter().map(|value| value.parse::<f64>());
            let coordinate = numbers.next().context("missing sample coordinate")?? * direction;
            assert!(
                coordinate.is_finite() && coordinate > previous,
                "{}",
                case.spec.file
            );
            previous = coordinate;
            for number in numbers {
                assert!(number?.is_finite(), "{}", case.spec.file);
            }
        }
        let start = table.rows[0][0].parse::<f64>()? * direction;
        let end = table.rows[rows - 1][0].parse::<f64>()? * direction;
        assert_eq!(start.to_bits(), f64::to_bits(first));
        assert_eq!(end.to_bits(), f64::to_bits(last));
    }
    assert_eq!(case.row_count, 2 * rows, "{}", case.spec.file);
    Ok(2 * rows * (columns.len() - 1))
}

#[test]
fn pspice_lite_archive_preserves_complete_hash_bound_terminal_tables() -> Result<()> {
    let archive: Archive =
        serde_json::from_str(include_str!("fixtures/pspice-bsim3/lite-17.2.json"))?;
    assert_eq!(archive.capture, "lite-17.2");
    assert!(archive.provenance.contains("17.2.0") && archive.provenance.contains("NUMDGT=8"));
    let mut cases = BTreeMap::new();
    let mut files = BTreeSet::new();
    let mut decks = BTreeSet::new();
    let mut used = BTreeSet::new();
    let mut scalars = 0;
    let mut licensed = 0;
    let mut samples = 0;
    for case in &archive.cases {
        assert!(cases.insert(case.identity(), case).is_none());
        assert!(files.insert(&case.spec.file));
        assert!(decks.insert(&case.deck_sha256));
        for hash in [&case.deck_sha256, &case.output_sha256, &case.runner_sha256] {
            assert!(valid_digest(hash));
        }
        assert!(
            case.warnings.is_empty(),
            "{}: {:?}",
            case.spec.file,
            case.warnings
        );
        if case.restricted() {
            assert_eq!(case.spec.analysis, "admission");
            assert_eq!(case.errors.len(), 1);
            assert!(case.errors[0].contains("ORPSIM-15669"));
            assert!(case.table_sha256.is_none());
            assert_eq!(case.row_count, 0);
            licensed += 1;
        } else {
            assert!(case.errors.is_empty(), "{}", case.spec.file);
            if case.spec.level == 7 {
                assert_eq!(case.printed_version, ["3.1"]);
                assert!(
                    case.information
                        .iter()
                        .any(|info| info.contains("ORPSIM-15454"))
                );
            }
            let key = case.table_sha256.as_ref().context("missing table hash")?;
            let tables = archive
                .tables_by_sha256
                .get(key)
                .context("missing reference tables")?;
            assert_eq!(digest(tables)?, *key);
            used.insert(key);
            scalars += validate_tables(case, tables)?;
            samples += case.row_count;
        }
    }
    assert_eq!(
        cases.keys().copied().collect::<BTreeSet<_>>(),
        expected_identities()
    );
    assert_eq!(used.len(), archive.tables_by_sha256.len());
    assert_eq!(used.len(), 22);
    assert_eq!(licensed, 24);
    assert_eq!(samples, 1_816);
    assert_eq!(scalars, 6_816);
    for case in &archive.cases {
        if !case.restricted() {
            let default = cases
                .get(&case.default_identity())
                .context("missing matching default case")?;
            assert_eq!(
                case.table_sha256, default.table_sha256,
                "{}",
                case.spec.file
            );
        }
    }
    Ok(())
}
