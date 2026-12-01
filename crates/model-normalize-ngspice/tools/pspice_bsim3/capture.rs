use super::{
    contract::{Archive, Case, Spec, Table, digest, digest_bytes},
    generate::{witnesses, write_json},
};
use anyhow::{Context, Result, bail, ensure};
use regex::Regex;
use std::{collections::BTreeMap, fs, path::Path};

const TEMPERATURES: [&str; 2] = ["27.000", "77.000"];

#[derive(Clone, Copy)]
pub enum Mode {
    Lite,
    Complete,
}

impl Mode {
    pub fn parse(value: &str) -> Result<Self> {
        match value {
            "lite-17.2" => Ok(Self::Lite),
            "complete" => Ok(Self::Complete),
            _ => bail!("expected lite-17.2 or complete capture"),
        }
    }

    const fn label(self) -> &'static str {
        match self {
            Self::Lite => "lite-17.2",
            Self::Complete => "complete",
        }
    }

    fn includes(self, case: &Spec) -> bool {
        matches!(self, Self::Complete)
            || case.analysis == "admission"
            || (case.level == 7 && matches!(case.selector.as_deref(), None | Some("3.1")))
    }

    fn allows_error(self, case: &Spec, errors: &[String]) -> bool {
        matches!(self, Self::Complete)
            || (case.level == 7
                && case.analysis == "admission"
                && !matches!(case.selector.as_deref(), None | Some("3.1"))
                && errors.iter().all(|error| error.contains("ORPSIM-15669")))
    }
}

struct Report {
    errors: Vec<String>,
    warnings: Vec<String>,
    versions: Vec<String>,
    information: Vec<String>,
    pages: Vec<Table>,
}

struct Parser {
    section: Regex,
    analysis: Regex,
    number: Regex,
    column: Regex,
    version: Regex,
}

impl Parser {
    fn new() -> Result<Self> {
        Ok(Self {
            section: Regex::new(r"^\*{4}\s")?,
            analysis: Regex::new(
                r"^\*{4}\s+(DC TRANSFER CURVES|AC ANALYSIS|TRANSIENT ANALYSIS)\s+TEMPERATURE\s*=\s*([+-]?\d+(?:\.\d+)?)\s+DEG C$",
            )?,
            number: Regex::new(r"^[+-]?\d+\.\d+E[+-]\d+$")?,
            column: Regex::new(r"^(VG|FREQ|TIME)\s+I(?:R|I)?\(")?,
            version: Regex::new(r"^VERSION\s+(\S+)")?,
        })
    }

    fn number(&self, token: &str) -> bool {
        self.number.is_match(token) && token.parse::<f64>().is_ok_and(f64::is_finite)
    }

    fn parse(&self, source: &str) -> Result<Report> {
        ensure!(source.is_ascii(), "non-ASCII vendor output");
        let mut report = Report {
            errors: Vec::new(),
            warnings: Vec::new(),
            versions: Vec::new(),
            information: Vec::new(),
            pages: Vec::new(),
        };
        let mut analysis = None;
        let mut page = None;
        for line in source.split(['\r', '\n', '\x0c']).map(str::trim) {
            if line.is_empty() {
                continue;
            }
            if line.starts_with("ERROR(") {
                report.errors.push(line.to_owned());
            }
            if line.starts_with("WARNING(") {
                report.warnings.push(line.to_owned());
            }
            if line.starts_with("INFO(") {
                report.information.push(line.to_owned());
            }
            if let Some(version) = self.version.captures(line) {
                report.versions.push(version[1].to_owned());
            }
            if let Some(heading) = self.analysis.captures(line) {
                analysis = Some((heading[1].to_owned(), heading[2].to_owned()));
                page = None;
            } else if self.section.is_match(line) || line == "JOB CONCLUDED" {
                analysis = None;
                page = None;
            } else if self.column.is_match(line) {
                let (name, temperature) = analysis
                    .as_ref()
                    .context("table without analysis temperature")?;
                report.pages.push(Table {
                    analysis: name.clone(),
                    columns: line.split_whitespace().map(str::to_owned).collect(),
                    rows: Vec::new(),
                    temperature_c: temperature.clone(),
                });
                page = Some(report.pages.len() - 1);
            } else if let Some(index) = page {
                let current = &mut report.pages[index];
                let row: Vec<_> = line.split_whitespace().collect();
                ensure!(
                    row.len() == current.columns.len()
                        && row.iter().all(|value| self.number(value)),
                    "malformed numeric row: {line}"
                );
                current
                    .rows
                    .push(row.into_iter().map(str::to_owned).collect());
            }
        }
        ensure!(
            report.errors.is_empty() || report.pages.is_empty(),
            "partial result with simulation error"
        );
        ensure!(
            !report.errors.is_empty() || source.contains("JOB CONCLUDED"),
            "simulation did not conclude"
        );
        Ok(report)
    }

    fn check_echo(&self, source: &str, deck: &str) -> Result<()> {
        let mut cards = deck.lines();
        let title = cards.next().context("missing deck title")?;
        let mut lines = source.lines();
        let mut titles = Vec::new();
        loop {
            let line = lines.next().context("missing circuit description")?.trim();
            if line == "****     CIRCUIT DESCRIPTION" {
                break;
            }
            if !line.is_empty() && !self.section.is_match(line) {
                titles.push(line);
            }
        }
        ensure!(
            titles == [title],
            "vendor report title differs from executed deck"
        );
        let first = lines
            .find(|line| line.starts_with("VD "))
            .context("missing first circuit card")?;
        let mut echo = vec![first];
        for line in lines {
            echo.push(line);
            if line == ".END" {
                break;
            }
        }
        ensure!(
            echo.into_iter().eq(cards),
            "vendor report circuit echo differs from executed deck"
        );
        Ok(())
    }
}

type PrintGroups = BTreeMap<(String, Vec<String>), Vec<Vec<String>>>;

struct Expected {
    analysis: &'static str,
    scale: &'static str,
    columns: &'static [&'static str],
    grid: Vec<String>,
}

impl Expected {
    fn new(spec: &Spec) -> Result<Self> {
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

    fn check_grid(&self, axis: &[&str]) -> Result<()> {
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

    fn check_page(&self, page: &Table) -> Result<()> {
        ensure!(
            page.analysis == self.analysis
                && TEMPERATURES.contains(&page.temperature_c.as_str())
                && page.columns.len() >= 2
                && page.columns[0] == self.scale
                && !page.rows.is_empty(),
            "unexpected or empty print page {:?}",
            page.columns
        );
        for (index, column) in page.columns.iter().enumerate().skip(1) {
            ensure!(
                self.columns.contains(&column.as_str()) && !page.columns[..index].contains(column),
                "unexpected or duplicate vector {column}"
            );
        }
        ensure!(
            page.rows.iter().all(|row| row.len() == page.columns.len()),
            "invalid page row width"
        );
        Ok(())
    }

    fn assemble(&self, pages: Vec<Table>) -> Result<Vec<Table>> {
        let mut groups = PrintGroups::new();
        for page in pages {
            self.check_page(&page)?;
            groups
                .entry((page.temperature_c, page.columns))
                .or_default()
                .extend(page.rows);
        }
        TEMPERATURES
            .into_iter()
            .map(|temperature| self.assemble_temperature(temperature, &groups))
            .collect()
    }

    fn assemble_temperature(&self, temperature: &str, groups: &PrintGroups) -> Result<Table> {
        let mut coordinates: Option<Vec<&str>> = None;
        let mut vectors = BTreeMap::<&str, Vec<&str>>::new();
        for ((temp, header), rows) in groups {
            if temp != temperature {
                continue;
            }
            let axis: Vec<_> = rows.iter().map(|row| row[0].as_str()).collect();
            self.check_grid(&axis)?;
            if let Some(previous) = &coordinates {
                ensure!(*previous == axis, "printed page grids disagree");
            } else {
                coordinates = Some(axis);
            }
            for (index, name) in header.iter().enumerate().skip(1) {
                ensure!(
                    vectors
                        .insert(name, rows.iter().map(|row| row[index].as_str()).collect())
                        .is_none(),
                    "duplicate vector {name} at {temperature}"
                );
            }
        }
        let axis = coordinates.context("missing temperature grid")?;
        ensure!(
            vectors.len() == self.columns.len()
                && self.columns.iter().all(|name| vectors.contains_key(name)),
            "incomplete vectors at {temperature}"
        );
        let rows = axis
            .iter()
            .enumerate()
            .map(|(index, coordinate)| {
                std::iter::once(*coordinate)
                    .chain(self.columns.iter().map(|name| vectors[name][index]))
                    .map(str::to_owned)
                    .collect()
            })
            .collect();
        Ok(Table {
            analysis: self.analysis.to_owned(),
            columns: std::iter::once(self.scale)
                .chain(self.columns.iter().copied())
                .map(str::to_owned)
                .collect(),
            rows,
            temperature_c: temperature.to_owned(),
        })
    }
}

fn capture_case(
    parser: &Parser,
    mode: Mode,
    spec: Spec,
    authored: &str,
    dir: &Path,
) -> Result<(Case, Vec<Table>)> {
    let deck = fs::read(dir.join("probe.cir"))?;
    ensure!(
        deck == authored.as_bytes(),
        "executed deck differs from authored deck"
    );
    let raw = fs::read(dir.join("probe.out"))?;
    let log = fs::read(dir.join("run.log"))?;
    let source = std::str::from_utf8(&raw)?;
    let runner = std::str::from_utf8(&log)?;
    ensure!(
        runner.contains("PSpice 17.2.0 (March 2016)"),
        "unexpected reference executable version"
    );
    parser.check_echo(source, authored)?;
    let report = parser.parse(source)?;
    let tables = if report.errors.is_empty() {
        ensure!(
            runner.contains("Simulation complete."),
            "runner did not report completion"
        );
        Expected::new(&spec)?.assemble(report.pages)?
    } else {
        ensure!(
            source.contains("ABORTING SIMULATION")
                && runner.contains("Run aborted")
                && !runner.contains("Simulation complete."),
            "inconsistent failure diagnostics"
        );
        ensure!(
            mode.allows_error(&spec, &report.errors),
            "unexpected simulator error: {:?}",
            report.errors
        );
        Vec::new()
    };
    let row_count = tables.iter().map(|table| table.rows.len()).sum();
    let table_sha256 = if tables.is_empty() {
        None
    } else {
        Some(digest(&tables)?)
    };
    Ok((
        Case {
            spec,
            errors: report.errors,
            warnings: report.warnings,
            printed_version: report.versions,
            information: report.information,
            row_count,
            table_sha256,
            deck_sha256: digest_bytes(&deck)?,
            output_sha256: digest_bytes(&raw)?,
            runner_sha256: digest_bytes(&log)?,
        },
        tables,
    ))
}

pub fn capture(manifest: &Path, runs: &Path, output: &Path, mode: Mode) -> Result<()> {
    let specs: Vec<Spec> = serde_json::from_slice(&fs::read(manifest)?)?;
    let authored = witnesses();
    ensure!(
        specs.iter().eq(authored.iter().map(|(spec, _)| spec)),
        "manifest differs from authored inventory"
    );
    let decks = manifest
        .parent()
        .context("missing manifest directory")?
        .join("decks");
    let parser = Parser::new()?;
    let mut cases = Vec::new();
    let mut tables_by_sha256 = BTreeMap::new();
    for (spec, deck) in authored {
        let stem = Path::new(&spec.file)
            .file_stem()
            .context("missing deck stem")?;
        let dir = runs.join(stem);
        if !mode.includes(&spec) {
            ensure!(
                !dir.exists(),
                "unexpected run in Lite capture: {}",
                spec.file
            );
            continue;
        }
        ensure!(
            fs::read(decks.join(&spec.file))? == deck.as_bytes(),
            "authored deck changed: {}",
            spec.file
        );
        let label = spec.file.clone();
        let (case, tables) =
            capture_case(&parser, mode, spec, &deck, &dir).with_context(|| label)?;
        if let Some(key) = &case.table_sha256 {
            match tables_by_sha256.entry(key.clone()) {
                std::collections::btree_map::Entry::Occupied(previous) => {
                    ensure!(previous.get() == &tables, "table digest collision");
                }
                std::collections::btree_map::Entry::Vacant(slot) => {
                    slot.insert(tables);
                }
            }
        }
        cases.push(case);
    }
    let archive = Archive {
        provenance: "Cadence PSpice 17.2.0 (March 2016), NUMDGT=8; voltage-source current sign"
            .to_owned(),
        capture: mode.label().to_owned(),
        cases,
        tables_by_sha256,
    };
    write_json(output, &archive)?;
    println!(
        "{} cases, {} complete sample rows, {} unique table sets",
        archive.cases.len(),
        archive
            .cases
            .iter()
            .map(|case| case.row_count)
            .sum::<usize>(),
        archive.tables_by_sha256.len()
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fmt::Write;

    const SCALE: [&str; 3] = ["1.0000000E+06", "5.0050000E+08", "1.0000000E+09"];
    const GROUPS: [&[&str]; 4] = [
        &["IR(VD)", "II(VD)", "IR(VG)"],
        &["II(VG)"],
        &["IR(VS)", "II(VS)", "IR(VB)"],
        &["II(VB)"],
    ];

    fn spec(analysis: &str) -> Spec {
        Spec {
            file: "test.cir".to_owned(),
            level: 7,
            selector: None,
            polarity: "NMOS".to_owned(),
            analysis: analysis.to_owned(),
            geometry: None,
            excited: None,
        }
    }

    fn source() -> Result<String> {
        let mut source = String::new();
        for temp in TEMPERATURES {
            for (offset, columns) in GROUPS.into_iter().enumerate() {
                write!(
                    source,
                    " ****     AC ANALYSIS     TEMPERATURE = {temp} DEG C\r\n*******************\r\n\r\nFREQ {}\r\n\r\n",
                    columns.join(" ")
                )?;
                for (n, coordinate) in SCALE.into_iter().enumerate() {
                    source.push_str(coordinate);
                    for i in 0..columns.len() {
                        write!(source, " {}.0000000E-06", 1 + 3 * offset + n + i)?;
                    }
                    source.push_str("\r\n");
                }
                source.push_str("\x0c\r\n");
            }
        }
        source.push_str("JOB CONCLUDED\r\n");
        Ok(source)
    }

    #[test]
    fn joins_every_paged_column_by_exact_coordinate() -> Result<()> {
        let parser = Parser::new()?;
        let expected = Expected::new(&spec("ac"))?;
        let report = parser.parse(&source()?)?;
        assert_eq!(report.pages.len(), 8);
        let full = expected.assemble(report.pages.clone())?;
        for table in &full {
            assert_eq!(table.rows.len(), 3);
            assert_eq!(table.columns.len(), 9);
            assert_eq!(
                table.rows[0],
                [
                    SCALE[0],
                    "1.0000000E-06",
                    "2.0000000E-06",
                    "3.0000000E-06",
                    "4.0000000E-06",
                    "7.0000000E-06",
                    "8.0000000E-06",
                    "9.0000000E-06",
                    "10.0000000E-06",
                ]
            );
        }
        let mut repeated = report.pages;
        let mut next = repeated[0].clone();
        next.rows = repeated[0].rows.split_off(1);
        repeated.insert(1, next);
        assert_eq!(expected.assemble(repeated)?, full);
        Ok(())
    }

    #[test]
    fn incomplete_or_transplanted_print_pages_fail() -> Result<()> {
        let expected = Expected::new(&spec("ac"))?;
        let pages = Parser::new()?.parse(&source()?)?.pages;
        for operation in 0..8 {
            let mut mutated = pages.clone();
            match operation {
                0 => {
                    mutated.remove(1);
                }
                1 => mutated[1].rows.clear(),
                2 => mutated.insert(1, mutated[0].clone()),
                3 => mutated[1].rows[1][0] = "5.0060000E+08".to_owned(),
                4 => mutated[1].temperature_c = "28.000".to_owned(),
                5 => {
                    mutated[1].rows.pop();
                }
                6 => mutated[1].rows.reverse(),
                _ => mutated[1].columns[1] = "IR(VD)".to_owned(),
            }
            assert!(expected.assemble(mutated).is_err(), "mutation {operation}");
        }
        Ok(())
    }

    #[test]
    fn invalid_rows_or_failed_run_cannot_be_captured() -> Result<()> {
        let parser = Parser::new()?;
        let source = source()?;
        for mutation in [
            source.replacen("1.0000000E-06", "NaN", 1),
            source.replacen("1.0000000E-06", "1.0000000E-06 2.0000000E-06", 1),
            source.replace("JOB CONCLUDED", "ERROR(ORPSIM-1234): invalid"),
            source.replace("JOB CONCLUDED", ""),
        ] {
            assert!(parser.parse(&mutation).is_err());
        }
        Ok(())
    }

    #[test]
    fn accepts_only_exact_decimal_or_printed_binary32_grid() -> Result<()> {
        let expected = Expected::new(&spec("admission"))?;
        let mut axis: Vec<_> = expected.grid.iter().map(String::as_str).collect();
        expected.check_grid(&axis)?;
        axis[2] = "3.0000001E-01";
        expected.check_grid(&axis)?;
        axis[2] = "3.0000002E-01";
        assert!(expected.check_grid(&axis).is_err());
        Ok(())
    }

    #[test]
    fn circuit_echo_binds_both_title_and_actual_cards() -> Result<()> {
        let parser = Parser::new()?;
        let deck = "Independent reference\nVD D 0 0.1\n.END\n";
        let report = "**** reference\n\n Independent reference\n ****     CIRCUIT DESCRIPTION\n***\nVD D 0 0.1\n.END\n";
        parser.check_echo(report, deck)?;
        for changed in [
            deck.replace("0.1", "0.2"),
            deck.replace("Independent", "Other"),
        ] {
            assert!(parser.check_echo(report, &changed).is_err());
        }
        Ok(())
    }
}
