//! QSPICE winding loss selection. The resulting conductance/resistance
//! expressions remain bound to the source occurrence's nominal parameters.
use super::{Feature, inner_scalar, literal, reject};
use crate::{linked_source::SourceOrigin, param_expression::SpiceExpression};
use anyhow::{Context, Result};
use model_preprocess_command::{Resource, WorkBudget};

#[derive(Clone, Copy)]
pub(super) enum QualityMode {
    Parallel,
    Series,
}

#[derive(Default)]
pub(super) struct WindingLoss {
    pub(super) series: Option<String>,
    pub(super) parallel: Option<String>,
    pub(super) quality: Option<String>,
    pub(super) quality_series: Option<String>,
    pub(super) frequency: Option<String>,
    pub(super) mode: Option<QualityMode>,
}

struct ResolvedLoss {
    series: Option<String>,
    parallel: Option<String>,
    conductance: Option<String>,
    // Implicit damping applies only when Q could not be attained.
    fallback: Option<String>,
}

impl WindingLoss {
    fn reactance(&self, nominal: &str, origin: &SourceOrigin) -> Result<String> {
        let frequency = self.frequency.as_deref().ok_or_else(|| {
            reject(
                origin,
                Feature::PassiveParasitics,
                "Q requires a positive Frequency",
            )
        })?;
        let required = [
            Some(frequency),
            self.quality.as_deref(),
            self.quality_series.as_deref(),
        ];
        let mut positive = Vec::new();
        for value in required.into_iter().flatten() {
            if literal(inner_scalar(value).as_bytes()).is_some_and(|v| v <= 0.) {
                return Err(reject(
                    origin,
                    Feature::PassiveParasitics,
                    "Q, Qser and associated Frequency must be positive",
                ));
            }
            positive.push(format!("(({})>0)", inner_scalar(value)));
        }
        // Enforce positivity in the occurrence environment, including
        // parameter candidates. The scalar evaluator diagnoses division by zero.
        Ok(format!(
            "({:e}*({nominal})*({})/({}))",
            std::f64::consts::TAU,
            inner_scalar(frequency),
            positive.join("*")
        ))
    }

    fn quality_loss(&self, nominal: &str, origin: &SourceOrigin) -> Result<ResolvedLoss> {
        let mut loss = ResolvedLoss {
            series: self.series.clone(),
            parallel: self.parallel.clone(),
            conductance: None,
            fallback: None,
        };
        let Some(mode) = self.mode else {
            return Ok(loss);
        };
        let x = self.reactance(nominal, origin)?;
        let q = inner_scalar(
            match mode {
                QualityMode::Parallel => self.quality.as_deref(),
                QualityMode::Series => self.quality_series.as_deref(),
            }
            .context("missing selected quality factor")?,
        );
        match mode {
            QualityMode::Parallel => {
                let r = loss.series.as_deref().map_or("0", inner_scalar);
                let enabled = format!("(({r})==0?1:({x})/({r})>=({q}))");
                // The vendor uses the nominal reactance, not the exact
                // impedance magnitude sqrt(Rser²+X²).
                let g = format!("(({x})==0?0:(1/(({q})*({x}))-({r})/(({x})*({x}))))");
                loss.conductance = Some(format!("{enabled}?{g}:0"));
                if let Some(rpar) = loss.parallel.as_deref() {
                    loss.parallel = Some(format!("{{{enabled}?0:({})}}", inner_scalar(rpar)));
                } else {
                    loss.fallback = Some(format!("({enabled})==0"));
                }
            }
            QualityMode::Series => {
                let r = loss.parallel.as_deref().map_or("0", inner_scalar);
                let old = loss.series.as_deref().map_or("0", inner_scalar);
                let enabled = format!("(({r})==0?1:({x})==0?1:({r})/({x})>=({q}))");
                let derived = format!("(({x})/({q})-(({r})==0?0:({x})*({x})/({r})))");
                loss.series = Some(format!("{{{enabled}?{derived}:({old})}}"));
            }
        }
        Ok(loss)
    }

    pub(super) fn resolve(
        &self,
        nominal: &str,
        lft: Option<f64>,
        explicit_ic: bool,
        origin: &SourceOrigin,
        budget: &WorkBudget,
    ) -> Result<Vec<String>> {
        let loss = self.quality_loss(nominal, origin)?;
        let mut fields = Vec::new();
        for (key, value) in [
            ("pn_rseries", &loss.series),
            ("pn_rparallel", &loss.parallel),
        ] {
            if let Some(value) = value
                .as_ref()
                .filter(|value| literal(value.as_bytes()) != Some(0.))
            {
                fields.push(format!("{key}={value}"));
            }
        }
        if !explicit_ic {
            loss.bias_resistance(&mut fields);
        }
        let implicit = loss.parallel.is_none() && lft != Some(0.);
        if implicit || loss.conductance.is_some() {
            SpiceExpression::parse_with_budget(nominal, budget).map_err(|error| {
                reject(
                    origin,
                    Feature::PassiveParasitics,
                    &format!("invalid nominal inductance for damping: {error:#}"),
                )
            })?;
            loss.damping(nominal, lft, implicit, &mut fields);
        }
        // Bound emission before passing it on to physical source replacement.
        for field in &fields {
            budget.charge(Resource::EmittedBytes, field.len())?;
        }
        Ok(fields)
    }
}

impl ResolvedLoss {
    // QSPICE's exactly lossless winding uses the numerical value of the
    // configured GMIN as an aggregate resistance in the bias equation only.
    // The resolved loss, including Qser, must be tested at occurrence binding.
    fn bias_resistance(&self, fields: &mut Vec<String>) {
        let series = self.series.as_deref().map_or("0", inner_scalar);
        match literal(series.as_bytes()) {
            Some(0.) => fields.push("pn_bias_rseries_gmin=1".to_owned()),
            Some(_) => {}
            None => fields.push(format!("pn_bias_rseries_gmin={{({series})==0}}")),
        }
    }

    fn damping(&self, nominal: &str, lft: Option<f64>, implicit: bool, fields: &mut Vec<String>) {
        let inverse_tau = std::f64::consts::TAU.recip();
        let laws = match lft {
            Some(frequency) if frequency != 0. => [inverse_tau / frequency; 4],
            _ => [
                10. * inverse_tau,
                inverse_tau,
                10. * inverse_tau,
                10. * inverse_tau,
            ],
        };
        for (phase, coefficient) in ["dc", "ac", "tran", "noise"].into_iter().zip(laws) {
            let constant = if phase == "noise" {
                "noise_g".to_owned()
            } else {
                phase.to_owned()
            };
            let mut quality = self.conductance.clone();
            if implicit {
                let value = format!("({nominal})>0?{coefficient:e}/({nominal}):0");
                let value = self.fallback.as_ref().map_or_else(
                    || value.clone(),
                    |condition| format!("{condition}?({value}):0"),
                );
                if lft.is_none() {
                    fields.push(format!("pn_gterminal_{phase}_gmin={{{value}}}"));
                } else {
                    quality =
                        Some(quality.map_or_else(|| value.clone(), |q| format!("({q})+({value})")));
                }
            }
            if let Some(quality) = quality {
                fields.push(format!("pn_gterminal_{constant}={{{quality}}}"));
            }
        }
        fields.push("pn_gterminal_noise=1".to_owned());
    }
}
