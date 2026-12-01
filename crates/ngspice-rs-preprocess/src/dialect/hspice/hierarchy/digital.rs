//! Defer numeric digital parameters until the same actual occurrence
//! parameter aliases as the analog model binder have been completed.
use super::{Scope, inner};
use anyhow::{Context, Result};
use model_normalize_ngspice::{
    parameter_scope::ModelLibrary,
    pspice::{
        digital_options::DigitalOptions,
        digital_source::{BoundDigital, DigitalDeclaration, Location},
    },
};
use model_preprocess_command::{Resource, WorkBudget};
use model_preprocess_simplis::{
    lower_spice_expression,
    source_dialect::{DialectContext, SourceDialect},
};
use std::{collections::BTreeSet, sync::Arc};

pub(super) type ScopeFrame = (usize, Arc<Scope>);

pub(super) struct Pending<'a> {
    pub declaration: &'a DigitalDeclaration,
    pub path: Vec<String>,
    pub scopes: Vec<ScopeFrame>,
}

pub(in crate::dialect::hspice) struct Occurrence<'a> {
    pub path: Vec<String>,
    pub device: BoundDigital<'a>,
}

fn matches_scope(source: &ModelLibrary, mut scope: usize, location: &Location) -> bool {
    for component in location.scope.iter().rev() {
        let current = &source.scopes[scope];
        if !current
            .name
            .as_ref()
            .is_some_and(|name| name.eq_ignore_ascii_case(component))
        {
            return false;
        }
        let Some(parent) = current.parent else {
            return false;
        };
        scope = parent;
    }
    scope == 0
}

impl<'a> Pending<'a> {
    pub(super) fn bind(
        self,
        source: &ModelLibrary,
        library: &ModelLibrary,
        options: DigitalOptions,
        swept: &BTreeSet<String>,
        limit: usize,
        budget: &WorkBudget,
    ) -> Result<Occurrence<'a>> {
        let device = self.declaration.bind(
            options,
            |location, field| {
                let (_, scope) = self
                    .scopes
                    .iter()
                    .rev()
                    .find(|(scope, _)| matches_scope(source, *scope, location))
                    .with_context(|| {
                        format!(
                            "missing actual PSpice declaration scope {:?}",
                            location.scope
                        )
                    })?;
                let value = field
                    .expression
                    .as_deref()
                    .context("missing digital numeric value")?;
                budget.charge(Resource::ScannedBytes, value.len())?;
                let value = lower_spice_expression(
                    value,
                    DialectContext {
                        language: SourceDialect::Pspice,
                        separator: None,
                    },
                    limit,
                    budget,
                )?;
                let value = scope.expression(&value)?;
                library.evaluate_fixed_scalar(0, inner(&value), swept)
            },
            |_, field| {
                // Interface references remain names; their actual electrical
                // definition is resolved by the topology/interface binder.
                Ok(field
                    .expression
                    .as_deref()
                    .context("missing digital interface name")?
                    .to_owned())
            },
            budget,
        )?;
        Ok(Occurrence {
            path: self.path,
            device,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dialect::hspice::{hierarchy, lower_expansion, pspice};
    use crate::{ModelTarget, OriginLine};
    use model_normalize_ngspice::pspice::{
        digital_corners::SelectedTiming, digital_timing::TimingPath,
    };
    use model_preprocess_simplis::source_dialect::ScopedStatement;
    use std::path::PathBuf;

    #[test]
    fn actual_occurrences_bind_inherited_timing_in_declaration_scope() -> Result<()> {
        let source = "digital scope witness\n.param global_delay=10n\n.model base UGATE(TPLHTY={global_delay})\n.subckt cell in out PARAMS: local_delay=2n sink=50\n.model timing AKO:base UGATE(TPHLTY={local_delay})\n.model io UIO(DRVL={sink})\nU1 BUF $G_DPWR $G_DGND in out timing io\n.ends\nX1 a b cell PARAMS: local_delay=3n sink=25\nX2 c d cell PARAMS: local_delay=4n sink=100\n.end\n";
        let context = DialectContext {
            language: SourceDialect::Pspice,
            separator: None,
        };
        let statements: Vec<_> = source
            .lines()
            .enumerate()
            .map(|(index, text)| ScopedStatement {
                source: "witness.cir".to_owned(),
                context,
                first_line: index + 1,
                last_line: index + 1,
                text: text.to_owned(),
            })
            .collect();
        let origins = statements
            .iter()
            .map(|statement| OriginLine {
                source: PathBuf::from(&statement.source),
                line: statement.first_line,
                last_line: statement.last_line,
                linked: None,
            })
            .collect();
        let budget = WorkBudget::default();
        let limit = 1 << 20;
        let lowered = lower_expansion(
            &statements,
            origins,
            ModelTarget::PreparedSolverV1,
            Vec::new(),
            limit,
            &budget,
        )?;
        let lowered = pspice::project(lowered, limit, &budget)?;
        let bound = hierarchy::bind(&lowered, None, limit, &budget)?;
        assert_eq!(bound.digital.len(), 2);
        for (occurrence, (name, delay, rank)) in bound
            .digital
            .iter()
            .zip([("X1", 3e-9, 46), ("X2", 4e-9, 36)])
        {
            assert_eq!(occurrence.path, [name, "U1"]);
            let paths = occurrence
                .device
                .selected_timing()
                .collect::<Result<Vec<_>>>()?;
            for (path, value) in paths {
                let expected = match path {
                    TimingPath::Rise => 10e-9,
                    TimingPath::Fall => delay,
                    _ => continue,
                };
                let SelectedTiming::Point { value } = value else {
                    anyhow::bail!("expected a point corner");
                };
                assert!(
                    (value - expected).abs() < 1e-22,
                    "{path:?}: {value} != {expected}"
                );
            }
            assert_eq!(occurrence.device.strength.ranks[0], rank);
        }
        Ok(())
    }
}
