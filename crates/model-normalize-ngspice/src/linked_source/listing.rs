//! HSPICE listing protection is source metadata, not an electrical model.
//! Capture it on the admitted, expanded statement stream before lowering.

use super::{LinkedLocation, SourceDialect};
use anyhow::{Result, ensure};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

/// A protected physical source interval within one admitted visit.
/// Ranges contain active source statements, not skipped library sections.
#[derive(Clone, Copy, Debug, Eq, PartialEq, Serialize, Deserialize)]
pub struct ListingSpan {
    /// Index into the source occurrence table.
    pub visit: usize,
    /// First physical source line, inclusive.
    pub first_line: usize,
    /// Last physical source line, inclusive.
    pub last_line: usize,
}

/// Source listing boundary, independent of encrypted-container syntax.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum ListingMarker {
    /// Begin restricted listing.
    Begin,
    /// Restore ordinary listing.
    End,
}

/// Recognize only the operandless HSPICE directives, after lexical comment
/// removal. Argument-bearing directives are not listing markers.
/// # Errors
/// A recognized directive has an operand.
pub fn listing_marker(dialect: SourceDialect, text: &str) -> Result<Option<ListingMarker>> {
    if dialect != SourceDialect::Hspice {
        return Ok(None);
    }
    let mut fields = text.split_ascii_whitespace();
    let name = fields.next().unwrap_or_default();
    let marker = if name.eq_ignore_ascii_case(".PROT") || name.eq_ignore_ascii_case(".PROTECT") {
        ListingMarker::Begin
    } else if name.eq_ignore_ascii_case(".UNPROT") || name.eq_ignore_ascii_case(".UNPROTECT") {
        ListingMarker::End
    } else {
        return Ok(None);
    };
    ensure!(
        fields.next().is_none(),
        "HSPICE listing directive {name} has operands"
    );
    Ok(Some(marker))
}

/// One active logical statement with its physical source span.
pub struct ListingRow<'a> {
    /// Effective dialect after resource admission.
    pub dialect: SourceDialect,
    /// Original logical statement.
    pub text: &'a str,
    /// Its admitted resource occurrence and scope.
    pub location: LinkedLocation,
    /// First physical line.
    pub first_line: usize,
    /// Last physical line, including continuations.
    pub last_line: usize,
}

/// Capture the protected active statements of one independent linked root.
///
/// Includes and selected library sections follow the admitted stream order.
/// The markers themselves remain source metadata. A separate catalog root
/// cannot close or open another root's region.
/// # Errors
/// Invalid or unbalanced markers, or inconsistent physical spans.
pub fn capture_listing_protection<'a>(
    rows: impl IntoIterator<Item = ListingRow<'a>>,
) -> Result<Vec<ListingSpan>> {
    let mut open = None;
    let mut by_visit: BTreeMap<usize, Vec<ListingSpan>> = BTreeMap::new();
    for row in rows {
        let marker = listing_marker(row.dialect, row.text)?;
        match marker {
            Some(ListingMarker::Begin) => {
                ensure!(
                    open.is_none(),
                    "nested HSPICE listing protection at visit {} line {}",
                    row.location.visit,
                    row.first_line
                );
                open = Some((row.location.visit, row.first_line));
            }
            Some(ListingMarker::End) => {
                ensure!(
                    open.take().is_some(),
                    "unmatched HSPICE listing protection end at visit {} line {}",
                    row.location.visit,
                    row.first_line
                );
            }
            None if open.is_some() => {
                ensure!(
                    row.first_line > 0 && row.last_line >= row.first_line,
                    "invalid protected source span"
                );
                let spans = by_visit.entry(row.location.visit).or_default();
                if let Some(previous) = spans.last_mut() {
                    ensure!(
                        row.first_line > previous.last_line,
                        "overlapping protected source spans"
                    );
                    if previous.last_line.checked_add(1) == Some(row.first_line) {
                        previous.last_line = row.last_line;
                        continue;
                    }
                }
                spans.push(ListingSpan {
                    visit: row.location.visit,
                    first_line: row.first_line,
                    last_line: row.last_line,
                });
            }
            None => (),
        }
    }
    ensure!(
        open.is_none(),
        "unclosed HSPICE listing protection at {open:?}"
    );
    Ok(by_visit.into_values().flatten().collect())
}
