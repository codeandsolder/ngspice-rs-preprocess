//! Integrity and completeness of the independent vendor witness archive.
//! These are reference-data checks, not a claim that the native physical
//! implementation matches a licensed `PSpice` BSIM3.2 engine.
use anyhow::{Context, Result};
use std::{
    collections::{BTreeMap, BTreeSet},
    fs,
};

#[path = "../tools/pspice_bsim3/contract.rs"]
mod contract;
#[path = "../tools/pspice_bsim3/generate.rs"]
mod generate;
use contract::{
    Archive, Case, Expected, PRINT_NUMBER_PATTERN, SELECTORS, Spec, TEMPERATURES, Table, digest,
    digest_bytes,
};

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

fn validate_tables(case: &Case, tables: &[Table], number: &regex::Regex) -> Result<usize> {
    let expected = Expected::new(&case.spec)?;
    assert_eq!(tables.len(), TEMPERATURES.len(), "{}", case.spec.file);
    for (table, temperature) in tables.iter().zip(TEMPERATURES) {
        assert_eq!(table.temperature_c, temperature, "{}", case.spec.file);
        assert_eq!(table.analysis, expected.analysis, "{}", case.spec.file);
        assert_eq!(
            table.columns.first().map(String::as_str),
            Some(expected.scale)
        );
        assert_eq!(table.columns[1..], *expected.columns, "{}", case.spec.file);
        for row in &table.rows {
            assert_eq!(row.len(), table.columns.len(), "{}", case.spec.file);
            for value in row {
                assert!(
                    number.is_match(value) && value.parse::<f64>()?.is_finite(),
                    "{}",
                    case.spec.file
                );
            }
        }
        let axis = table
            .rows
            .iter()
            .map(|row| row[0].as_str())
            .collect::<Vec<_>>();
        expected.check_grid(&axis)?;
    }
    let rows = expected.grid.len() * TEMPERATURES.len();
    assert_eq!(case.row_count, rows, "{}", case.spec.file);
    Ok(rows * expected.columns.len())
}

fn check_authored_inventory(archive: &Archive) -> Result<()> {
    let temporary = tempfile::tempdir()?;
    let directory = temporary.path().join("witnesses");
    generate::generate(&directory)?;
    let manifest: Vec<Spec> = serde_json::from_slice(&fs::read(directory.join("manifest.json"))?)?;
    assert_eq!(manifest.len(), 308);
    let admitted = manifest.iter().filter(|spec| {
        spec.analysis == "admission"
            || (spec.level == 7 && matches!(spec.selector.as_deref(), None | Some("3.1")))
    });
    let count = admitted.clone().count();
    assert_eq!(count, 92);
    assert_eq!(archive.cases.len(), count);
    for (case, expected) in archive.cases.iter().zip(admitted) {
        assert_eq!(&case.spec, expected);
        let deck = fs::read(directory.join("decks").join(&expected.file))?;
        assert_eq!(case.deck_sha256, digest_bytes(&deck)?);
    }
    Ok(())
}

#[test]
fn pspice_lite_archive_preserves_complete_hash_bound_terminal_tables() -> Result<()> {
    let archive: Archive =
        serde_json::from_str(include_str!("fixtures/pspice-bsim3/lite-17.2.json"))?;
    assert_eq!(archive.capture, "lite-17.2");
    assert!(archive.provenance.contains("17.2.0") && archive.provenance.contains("NUMDGT=8"));
    check_authored_inventory(&archive)?;
    let number = regex::Regex::new(PRINT_NUMBER_PATTERN)?;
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
            scalars += validate_tables(case, tables, &number)?;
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

#[test]
fn archived_grid_and_numeric_lexemes_are_validated_not_just_hashed() -> Result<()> {
    let archive: Archive =
        serde_json::from_str(include_str!("fixtures/pspice-bsim3/lite-17.2.json"))?;
    let case = archive
        .cases
        .iter()
        .find(|case| !case.restricted() && case.spec.analysis == "ac")
        .context("missing complex AC witness")?;
    let key = case.table_sha256.as_ref().context("missing table hash")?;
    let original = archive
        .tables_by_sha256
        .get(key)
        .context("missing AC table")?;
    let expected = Expected::new(&case.spec)?;
    let mut altered = original.clone();
    altered[0].rows[1][0] = "5.0060000E+08".to_owned();
    let axis = altered[0]
        .rows
        .iter()
        .map(|row| row[0].as_str())
        .collect::<Vec<_>>();
    assert!(expected.check_grid(&axis).is_err());
    let number = regex::Regex::new(PRINT_NUMBER_PATTERN)?;
    for invalid in ["NaN", "Inf", "1.2", "1.0E+999999999999999999999"] {
        assert!(!(number.is_match(invalid) && invalid.parse::<f64>().is_ok_and(f64::is_finite)));
    }
    Ok(())
}
