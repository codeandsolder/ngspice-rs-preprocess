//! Shared lexical attribute binding for specialized source declarations.
use super::BuiltinDeclaration;
use crate::{
    linked_source::SourceOrigin,
    param_expression::SpiceExpression,
    qspice::{Feature, numeric, reject},
};
use anyhow::{Result, ensure};
use model_preprocess_command::WorkBudget;
use std::ops::Range;

#[derive(Clone, Debug)]
pub(super) struct StaticValue {
    text: String,
    pub(super) expression: SpiceExpression,
}

impl StaticValue {
    pub(super) fn native(&self) -> &str {
        let text = self.text.trim();
        text.strip_prefix('{')
            .and_then(|inner| inner.strip_suffix('}'))
            .or_else(|| {
                text.strip_prefix('\'')
                    .and_then(|inner| inner.strip_suffix('\''))
            })
            .unwrap_or(text)
    }

    pub(super) fn compile(raw: &str, origin: &SourceOrigin, budget: &WorkBudget) -> Result<Self> {
        let text = numeric::scalar_expression(raw, origin, budget)?;
        let expression = SpiceExpression::parse_with_budget(&text, budget)?;
        Ok(Self { text, expression })
    }
}

pub(super) fn source_error(
    declaration: &BuiltinDeclaration,
    error: &anyhow::Error,
) -> anyhow::Error {
    reject(
        &declaration.origin,
        Feature::ModelLaw,
        &format!("{}: {error:#}", declaration.instance),
    )
}

/// Assignment values are retained as a range over grouped lexical tokens.
/// The selected device family owns arity, default and duplicate precedence.
pub(super) struct Assignment<'a> {
    pub(super) name: &'a str,
    pub(super) values: Range<usize>,
}

pub(super) fn assignments<'a>(
    text: &'a str,
    fields: &'a [Range<usize>],
) -> impl Iterator<Item = Result<Assignment<'a>>> {
    let mut index = 0;
    let field = move |index: usize| fields.get(index).map(|range| &text[range.clone()]);
    std::iter::from_fn(move || {
        let name = field(index)?;
        let result = (|| {
            ensure!(
                field(index + 1) == Some("="),
                "expected attribute assignment: {name}"
            );
            index += 2;
            let start = index;
            while field(index).is_some() && field(index + 1) != Some("=") {
                index += 1;
            }
            Ok(Assignment {
                name,
                values: start..index,
            })
        })();
        if result.is_err() {
            index = fields.len();
        }
        Some(result)
    })
}
