//! Shared lexical attribute binding for specialized source declarations.
use super::BuiltinDeclaration;
use crate::{
    lexical::waveform_tokens,
    linked_source::SourceOrigin,
    param_expression::{SpiceExpression, SpiceExpressionContext},
    qspice::{Feature, numeric, reject},
};
use anyhow::{Context, Result, ensure};
use model_preprocess_command::{Resource, WorkBudget};
use std::{
    collections::BTreeMap,
    fmt::{Debug, Write as _},
    ops::Range,
};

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

/// Bind scalar assignments after resolving spelling aliases and duplicate
/// precedence, so overwritten expressions cannot consume evaluation budget.
pub(super) fn scalar_assignments<'a, K: Ord>(
    text: &'a str,
    budget: &WorkBudget,
    mut key: impl FnMut(&str) -> Result<K>,
) -> Result<BTreeMap<K, &'a str>> {
    budget.charge(Resource::ScannedBytes, text.len())?;
    let fields = waveform_tokens(text.as_bytes())?;
    budget.charge(Resource::GeneratedNodes, fields.len())?;
    let mut selected = BTreeMap::new();
    for assignment in assignments(text, &fields) {
        let assignment = assignment?;
        ensure!(
            assignment.values.len() == 1,
            "attribute {} requires one scalar",
            assignment.name
        );
        selected.insert(
            key(assignment.name)?,
            &text[fields[assignment.values.start].clone()],
        );
    }
    Ok(selected)
}

pub(super) fn compile_scalars<K: Ord + Debug>(
    selected: BTreeMap<K, &str>,
    origin: &SourceOrigin,
    budget: &WorkBudget,
) -> Result<BTreeMap<K, StaticValue>> {
    selected
        .into_iter()
        .map(|(key, text)| {
            let value = StaticValue::compile(text, origin, budget)?;
            if let Some(known) = value.expression.known_value(budget)? {
                ensure!(known.is_finite(), "nonfinite parameter {key:?}");
            }
            Ok((key, value))
        })
        .collect()
}

pub(super) fn resolve_scalars<K: Copy + Ord + Debug>(
    parameters: &BTreeMap<K, StaticValue>,
    context: &mut impl SpiceExpressionContext,
    budget: &WorkBudget,
) -> Result<BTreeMap<K, f64>> {
    budget.charge(Resource::GeneratedNodes, parameters.len())?;
    parameters
        .iter()
        .map(|(&key, value)| {
            let value = value
                .expression
                .evaluate_with_budget(context, budget)
                .with_context(|| format!("parameter {key:?}"))?;
            ensure!(value.is_finite(), "nonfinite parameter {key:?}");
            Ok((key, value))
        })
        .collect()
}

// Preserve explicit canonical setters and lexical expression groups. The
// solver occurrence binder evaluates these before selecting physical material.
pub(super) fn native_parameters<K: Copy + Ord>(
    parameters: &BTreeMap<K, StaticValue>,
    name: impl Fn(K) -> &'static str,
    budget: &WorkBudget,
) -> Result<String> {
    let mut output = String::new();
    for (&key, value) in parameters {
        if !output.is_empty() {
            output.push(' ');
        }
        write!(output, "{}={{{}}}", name(key), value.native())?;
    }
    budget.charge(Resource::EmittedBytes, output.len())?;
    Ok(output)
}
