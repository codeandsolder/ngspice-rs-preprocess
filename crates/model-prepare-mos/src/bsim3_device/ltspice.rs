//! Bind `LTspice`'s fixed BSIM3 release to the shared Berkeley physical laws.
use super::{
    HspiceBsim3CompileOptions, HspiceMosModel, InstanceProjection, LtspiceBsim3Source,
    MosParameter, SourceBsim3Model, SourcePolarity, instance_parameter,
};
use crate::HspiceBsim3OccurrenceOptions;
use crate::{MosBinAxis, mos_recipe::integer};
use anyhow::{Context, Result, bail, ensure};
use model_compact_intrinsic::{
    BoundParameters, ModelVariant, MosPolarity, ParameterScope, ParameterType, ParameterValue,
    bsim3v33::{
        ExplicitSeriesResistance, ModelDefaults, ModelSetup, NqsDriftGeometry, OccurrenceModifiers,
        SelectedVersion,
    },
};

pub(super) fn occurrence_options(
    mut options: HspiceBsim3CompileOptions,
) -> HspiceBsim3CompileOptions {
    options.default_length_m = 5e-6;
    options.occurrence = HspiceBsim3OccurrenceOptions {
        default_width_m: 5e-6,
        temperature_k: options.occurrence.temperature_k,
        ..HspiceBsim3OccurrenceOptions::default()
    };
    options
}

// These are independently diagnosed as unrecognized and ignored in LTspice
// 24.0.12. In particular, do not feed native SOA limit fields into setup
// merely because their names occur in the shared Berkeley catalog.
fn ignored_model_parameter(name: &str) -> bool {
    matches!(
        name,
        "rdc"
            | "rsc"
            | "wmlt"
            | "lmlt"
            | "vto"
            | "vbd_max"
            | "vbdr_max"
            | "vbs_max"
            | "vbsr_max"
            | "vds_max"
            | "vgb_max"
            | "vgbr_max"
            | "vgd_max"
            | "vgdr_max"
            | "vgs_max"
            | "vgsr_max"
    )
}

pub(super) fn bind_model(
    source: &HspiceMosModel,
    nominal_temperature_k: f64,
    mut evaluate: impl FnMut(&str) -> Result<f64>,
) -> Result<SourceBsim3Model> {
    let selection = model_normalize_ngspice::ltspice::bsim3::select_bsim3_fields(
        source
            .parameters
            .iter()
            .map(|p| (p.name.as_str(), p.expression.as_deref())),
        &mut evaluate,
    )?
    .context("LTspice MOS candidate does not select BSIM3")?;
    let variant = ModelVariant::Bsim3V33;
    let mut polarity = match source.polarity {
        SourcePolarity::Nmos => MosPolarity::Nmos,
        SourcePolarity::Pmos => MosPolarity::Pmos,
    };
    let mut values = Vec::new();
    let mut bounds = [None; 4];
    let mut ignored_model_parameters = Vec::new();
    for field in &source.parameters {
        let name = field.name.to_ascii_lowercase();
        let name = name.as_str();
        if matches!(name, "level" | "vlevel" | "version") {
            continue;
        }
        if matches!(name, "nmos" | "pmos") {
            let flag = field.expression.as_deref().map_or(Ok(1.), &mut evaluate)?;
            ensure!(
                flag.is_finite(),
                "nonfinite LTspice BSIM3 polarity selector"
            );
            if flag != 0. {
                polarity = if name == "nmos" {
                    MosPolarity::Nmos
                } else {
                    MosPolarity::Pmos
                };
            }
            continue;
        }
        if ignored_model_parameter(name) {
            ignored_model_parameters.push(field.name.clone());
            continue;
        }
        let raw = field
            .expression
            .as_deref()
            .with_context(|| format!("LTspice BSIM3 field {name} requires a value"))?;
        let value = evaluate(raw)?;
        ensure!(
            value.is_finite(),
            "nonfinite LTspice BSIM3 coefficient {name}"
        );
        // These accepted source fields do not activate the native geometry or
        // ACM equations. Preserve them in the source recipe, not the kernel.
        if matches!(name, "xl" | "xw" | "acm" | "calcacm" | "hdif" | "ldif") {
            continue;
        }
        let spec = variant
            .parameter(ParameterScope::Model, name)
            .with_context(|| format!("unqualified LTspice BSIM3 model parameter {name}"))?;
        let parameter = match spec.kind {
            ParameterType::Real => ParameterValue::Real(value),
            ParameterType::Integer => ParameterValue::Integer(integer(value.round(), name)?),
            _ => bail!("unqualified LTspice BSIM3 model parameter {name}"),
        };
        if let Some(index) = ["lmin", "lmax", "wmin", "wmax"]
            .iter()
            .position(|bound| *bound == name)
        {
            bounds[index] = Some(value);
        }
        values.push((spec.name, parameter));
    }
    values.push(("version", ParameterValue::Text("3.3.0".into())));
    let parameters = BoundParameters::bind(variant, ParameterScope::Model, values)?;
    let model = ModelDefaults::prepare(
        &parameters,
        polarity,
        nominal_temperature_k,
        SelectedVersion::select(Some("3.3.0"))?,
    )?
    .with_explicit_resistance(ExplicitSeriesResistance::SheetOrTerminal)
    .with_nqs_drift_geometry(NqsDriftGeometry::EffectiveCvLengthSquared);
    Ok(SourceBsim3Model {
        context: ModelSetup::new(model, nominal_temperature_k)?,
        junctions: None,
        ltspice_source: Some(LtspiceBsim3Source {
            selection,
            ignored_model_parameters,
        }),
        lithography: [1., 1.],
        bins: [
            MosBinAxis::ltspice(bounds[0].unwrap_or(0.), bounds[1].unwrap_or(f64::MAX))?,
            MosBinAxis::ltspice(bounds[2].unwrap_or(0.), bounds[3].unwrap_or(f64::MAX))?,
        ],
    })
}

pub(super) fn project_instance(
    fields: &[MosParameter],
    drawn: [f64; 2],
    mut evaluate: impl FnMut(&str) -> Result<f64>,
) -> Result<InstanceProjection> {
    let mut parameters = vec![
        ("nrd", ParameterValue::Real(0.)),
        ("nrs", ParameterValue::Real(0.)),
    ];
    for field in fields {
        let name = field.name.to_ascii_lowercase();
        if matches!(name.as_str(), "l" | "w") {
            continue;
        }
        ensure!(
            !matches!(name.as_str(), "delvto" | "mulu0" | "geo"),
            "unsupported LTspice BSIM3 occurrence field {name}"
        );
        let spec = ModelVariant::Bsim3V33
            .parameter(ParameterScope::Instance, &name)
            .with_context(|| format!("unqualified LTspice BSIM3 occurrence parameter {name}"))?;
        parameters.push((
            spec.name,
            instance_parameter(spec, field.expression.as_deref(), 1., &mut evaluate)?,
        ));
    }
    Ok(InstanceProjection {
        parameters,
        modifiers: OccurrenceModifiers::IDENTITY,
        drawn,
    })
}
