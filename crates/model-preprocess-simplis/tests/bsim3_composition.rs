use std::sync::Arc;

use anyhow::{Context, Result};
use model_compact_intrinsic::{
    BoundParameters, ModelVariant, MosPolarity, ParameterScope,
    ParameterValue::{Integer, Real},
    bsim3v33::{
        Bias, JunctionGeometry, ModelDefaults, ModelSetup, OccurrenceModifiers,
        OccurrencePreparation, SelectedVersion, bind_instance,
    },
};
use model_kernel_api::{Artifact, Capability, PointBuffer, Prepared};
use model_kernel_bsim::bsim3v33::{Bsim3V33Kernel, ChargeRequirement, artifact_with_policy};
use model_normalize_ngspice::model_card::parse_spice_constant;
use model_prepare_mos::{
    HspiceBsim3Junctions, HspiceBsim3OccurrenceOptions, HspiceJunctionSourceOptions,
};
use model_preprocess_command::WorkBudget;
use model_preprocess_simplis::source_dialect::{
    DialectContext, ScopedStatement,
    model_mapping::{DeviceConfiguration, MappingTable},
};

fn junctions(card: &str) -> Result<HspiceBsim3Junctions> {
    let source = [".options HSPICEMODELS=1", card]
        .into_iter()
        .enumerate()
        .map(|(i, line)| ScopedStatement {
            source: "root.net".into(),
            context: DialectContext::default(),
            first_line: i + 1,
            last_line: i + 1,
            text: line.into(),
        })
        .collect::<Vec<_>>();
    let mapping = MappingTable::resolve(
        &DeviceConfiguration::default(),
        &source,
        &WorkBudget::default(),
    )?;
    mapping
        .select_card(&source[1], &[], &WorkBudget::default())?
        .context("selected model")?
        .hspice_mos_model()?
        .bind_hspice_bsim3_junctions(
            HspiceJunctionSourceOptions {
                nominal_temperature_k: 300.15,
                model_scale: 1.,
                aspec: false,
                update: 0,
            },
            parse_spice_constant,
        )
}

fn channel(polarity: MosPolarity, temperature: f64) -> Result<ModelSetup> {
    let coefficients = BoundParameters::bind(
        ModelVariant::Bsim3V33,
        ParameterScope::Model,
        [
            ("capmod", Integer(3)),
            ("wint", Real(0.1e-6)),
            ("xpart", Real(0.)),
            ("tox", Real(8e-9)),
            ("k1", Real(0.5)),
            ("k2", Real(-0.02)),
            (
                "vth0",
                Real(if polarity == MosPolarity::Nmos {
                    0.6
                } else {
                    -0.6
                }),
            ),
        ],
    )?;
    Ok(ModelSetup::new(
        ModelDefaults::prepare(
            &coefficients,
            polarity,
            300.15,
            SelectedVersion::select(None)?,
        )?,
        temperature,
    )?)
}

fn occurrence(width: f64, geo: i32) -> Result<BoundParameters> {
    Ok(bind_instance([
        ("l", Real(1e-6)),
        ("w", Real(width)),
        ("ad", Real(0.)),
        ("ps", Real(7e-6)),
        ("nrd", Real(2.)),
        ("m", Real(2.)),
        ("geo", Integer(geo)),
    ])?)
}

const fn options() -> HspiceBsim3OccurrenceOptions {
    HspiceBsim3OccurrenceOptions {
        element_scale: 1e-6,
        default_width_m: 12e-6,
        default_area_m2: [Some(19e-12), Some(23e-12)],
        default_perimeter_m: [Some(13e-6), Some(17e-6)],
        default_squares: [2., 3.],
        temperature_k: 310.15,
    }
}

fn close(actual: f64, expected: f64, rel: f64, abs: f64) {
    assert!(
        actual.is_finite()
            && expected.is_finite()
            && (actual - expected).abs() <= rel.mul_add(actual.abs().max(expected.abs()), abs),
        "{actual:e} != {expected:e}"
    );
}

#[test]
fn all_hspice_junction_modes_compose_with_one_channel() -> Result<()> {
    for acm in [0, 1, 2, 3, 10, 11, 12, 13] {
        for polarity in [MosPolarity::Nmos, MosPolarity::Pmos] {
            check_mode(acm, polarity)?;
        }
    }
    Ok(())
}

fn check_mode(acm: i32, polarity: MosPolarity) -> Result<()> {
    let family = if polarity == MosPolarity::Nmos {
        "NMOS"
    } else {
        "PMOS"
    };
    // Width-normalized ACM1 densities are per length, not per area.
    let (js, cj) = if acm == 1 {
        (2e-8, 2e-10)
    } else {
        (1e-4, 1e-3)
    };
    let source = junctions(&format!(
        ".model m {family} LEVEL=53 VERSION=3.3 ACM={acm} CALCACM={} WMLT=1.5 HDIF=2u LD=0.2u LDIF=0.5u RD=90 RS=60 RDC=3 RSC=5 RSH=45 TNOM=27 JS={js:e} JSW=2e-8 CJ={cj:e} CJSW=1e-10 TT=4n TRD=0.002 TRS=0.001",
        i32::from(acm == 12),
    ))?;
    let policy = source.candidate_policy(options(), 1.5, OccurrenceModifiers::IDENTITY)?;
    let template = occurrence(15e-6, 1)?;
    let mut model = channel(polarity, 325.15)?;
    let native = model.clone().prepare_instance(&template)?;
    let physical = model.prepare_instance_with_policy(&template, &policy)?;
    let input = source.bind_occurrence_geometry(
        &instance_fields("W=10 AD=0 PS=7 NRD=2 GEO=1 DTEMP=15", 3)?,
        options(),
        physical.setup().weff,
        parse_spice_constant,
    )?;
    let expected = source.prepare(input)?;
    let actual = policy.prepare_junctions(
        &template,
        JunctionGeometry {
            drawn_width_m: 15e-6,
            effective_width_m: physical.setup().weff,
            temperature_k: 325.15,
        },
    )?;
    for (actual, expected) in actual.iter().zip(expected) {
        close(
            actual.resistance_ohm(),
            expected.resistance_ohm(),
            1e-12,
            1e-30,
        );
        for voltage in [-0.8, -0.2, 0., 0.3] {
            let a = actual.evaluate(voltage)?;
            let b = expected.evaluate(voltage)?;
            close(a.current_a, b.current_a, 1e-12, 1e-30);
            close(a.charge_c, b.charge_c, 1e-12, 1e-30);
        }
    }
    for vds in [-0.4f64, 0.4] {
        let bias = Bias {
            vds,
            vgs: 1.4,
            vbs: vds.min(0.) - 0.25,
        };
        let point = physical.evaluate(bias, 0.)?;
        let native_point = native.evaluate(bias, 0.)?;
        let charge_sample = point.charge.context("missing QS charge")?;
        close(point.dc.ids, native_point.dc.ids, 1e-12, 1e-30);
        for (junction, voltage, current, conductance, charge, capacitance) in [
            (
                actual[0],
                bias.vbs - bias.vds,
                point.dc.cbd,
                point.dc.gbd,
                charge_sample.qbd,
                charge_sample.capbd,
            ),
            (
                actual[1],
                bias.vbs,
                point.dc.cbs,
                point.dc.gbs,
                charge_sample.qbs,
                charge_sample.capbs,
            ),
        ] {
            let expected = junction.evaluate(voltage)?;
            close(current, expected.current_a, 1e-12, 1e-30);
            close(conductance, expected.conductance_s, 1e-12, 1e-30);
            close(charge, expected.charge_c, 1e-12, 1e-30);
            close(capacitance, expected.capacitance_f, 1e-12, 1e-30);
        }
    }
    assert!(!physical.noise_available());
    verify_artifact(
        &mut model,
        &template,
        &(Arc::new(policy) as Arc<dyn OccurrencePreparation>),
        polarity,
    )
}

fn sample(
    artifact: &Artifact<Bsim3V33Kernel>,
    prepared: &Prepared<Bsim3V33Kernel>,
    voltage: &[f64],
) -> Result<Vec<f64>> {
    let mut buffer = PointBuffer::new(artifact.descriptor())?;
    let mut point = buffer.point();
    artifact.evaluate(prepared, voltage, &mut point)?;
    for values in [&*point.current, &*point.charge] {
        let scale = values.iter().map(|value| value.abs()).sum::<f64>();
        close(values.iter().sum(), 0., 0., 8. * f64::EPSILON * scale);
    }
    Ok(point
        .current
        .iter()
        .chain(point.charge.iter())
        .copied()
        .collect())
}

fn verify_jacobian(
    artifact: &Artifact<Bsim3V33Kernel>,
    prepared: &Prepared<Bsim3V33Kernel>,
    voltage: [f64; 6],
) -> Result<()> {
    let n = voltage.len();
    let mut buffer = PointBuffer::new(artifact.descriptor())?;
    let mut point = buffer.point();
    artifact.evaluate(prepared, &voltage, &mut point)?;
    for column in 0..n {
        let step = 1e-5;
        let mut hi = voltage;
        let mut lo = voltage;
        hi[column] += step;
        lo[column] -= step;
        let hi = sample(artifact, prepared, &hi)?;
        let lo = sample(artifact, prepared, &lo)?;
        for row in 0..n {
            close(
                artifact.descriptor().residual.conductance().value(
                    point.conductance,
                    row,
                    column,
                )?,
                (hi[row] - lo[row]) / (2. * step),
                4e-5,
                5e-13,
            );
            // The central difference can subtract large junction charges
            // while isolating a small channel derivative. Bound cancellation
            // in the actual samples rather than using a large fixed tolerance.
            let roundoff =
                8. * f64::EPSILON * (hi[row + n].abs() + lo[row + n].abs()) / (2. * step);
            close(
                artifact.descriptor().residual.capacitance().value(
                    point.capacitance,
                    row,
                    column,
                )?,
                (hi[row + n] - lo[row + n]) / (2. * step),
                4e-5,
                1e-22 + roundoff,
            );
        }
    }
    Ok(())
}

fn verify_artifact(
    model: &mut ModelSetup,
    template: &BoundParameters,
    policy: &Arc<dyn OccurrencePreparation>,
    polarity: MosPolarity,
) -> Result<()> {
    let (artifact, _) = artifact_with_policy(
        model,
        template,
        0.,
        [42; 16],
        Arc::clone(policy),
        ChargeRequirement::QuasiStatic,
    )?;
    assert_eq!(artifact.descriptor().noise, Capability::Unavailable);
    assert_eq!(artifact.descriptor().equations.len(), 6);
    let initial: Vec<_> = artifact
        .descriptor()
        .parameters
        .iter()
        .map(|p| p.default)
        .collect();
    let a = artifact.prepare(
        &initial,
        model_kernel_api::TemperatureContext::uniform(325.15),
    )?;
    let sign = if polarity == MosPolarity::Nmos {
        1.
    } else {
        -1.
    };
    let voltage = [0.4, 1.4, 0., -0.25, 0.39, 0.01].map(|v| sign * v);
    let before = sample(&artifact, &a, &voltage)?;
    verify_jacobian(&artifact, &a, voltage)?;
    verify_jacobian(
        &artifact,
        &a,
        [-0.4, 1.4, 0., -0.65, -0.39, -0.01].map(|v| sign * v),
    )?;
    let mut edited = initial.clone();
    let width = artifact
        .descriptor()
        .parameters
        .iter()
        .position(|p| p.name == "w")
        .context("width slot")?;
    edited[width] *= 1.3;
    let b = artifact.prepare(
        &edited,
        model_kernel_api::TemperatureContext::uniform(365.15),
    )?;
    let after = sample(&artifact, &b, &voltage)?;
    assert_ne!(before, after);
    // Compare the edited candidate against a freshly prepared physical
    // occurrence, not merely a changed aggregate device output.
    let mut hot = model.at_temperature(365.15)?;
    let fresh =
        hot.prepare_instance_with_policy(&occurrence(edited[width], 1)?, policy.as_ref())?;
    let setup = fresh.setup();
    let intrinsic = fresh.terminal_point([voltage[4], voltage[1], voltage[5], voltage[3]], 0.)?;
    let drain_resistor_current =
        setup.multiplier * setup.drain_conductance * (voltage[0] - voltage[4]);
    let source_branch_current =
        setup.multiplier * setup.source_conductance * (voltage[2] - voltage[5]);
    for (actual, expected) in after[..6].iter().zip([
        drain_resistor_current,
        intrinsic.current[1],
        source_branch_current,
        intrinsic.current[3],
        intrinsic.current[0] - drain_resistor_current,
        intrinsic.current[2] - source_branch_current,
    ]) {
        close(*actual, expected, 1e-12, 1e-20);
    }
    let storage = intrinsic.storage.context("missing QS storage")?;
    for (actual, expected) in after[6..].iter().zip([
        0.,
        storage.charge[1],
        0.,
        storage.charge[3],
        storage.charge[0],
        storage.charge[2],
    ]) {
        close(*actual, expected, 1e-12, 1e-30);
    }
    assert_eq!(before, sample(&artifact, &a, &voltage)?);
    assert_eq!(
        before,
        sample(
            &artifact,
            &artifact.prepare(
                &initial,
                model_kernel_api::TemperatureContext::uniform(325.15)
            )?,
            &voltage
        )?
    );
    Ok(())
}

#[test]
fn composed_policy_rejects_wrong_revision_and_topology_changes() -> Result<()> {
    let old = junctions(".model m NMOS LEVEL=53 VERSION=3.24 ACM=10")?;
    let old_policy = old.candidate_policy(options(), 1., OccurrenceModifiers::IDENTITY)?;
    let template = occurrence(10e-6, 0)?;
    // A v3.2 junction policy cannot accidentally bind to v3.3 slots.
    assert!(
        channel(MosPolarity::Nmos, 325.15)?
            .prepare_instance_with_policy(&template, &old_policy)
            .is_err()
    );
    let source = junctions(".model m NMOS LEVEL=53 VERSION=3.3 ACM=10 RSH=25")?;
    let policy = source.candidate_policy(options(), 1., OccurrenceModifiers::IDENTITY)?;
    let template = occurrence(10e-6, 0)?;
    let (artifact, _) = artifact_with_policy(
        &mut channel(MosPolarity::Nmos, 325.15)?,
        &template,
        0.,
        [43; 16],
        Arc::new(policy),
        ChargeRequirement::QuasiStatic,
    )?;
    let mut edited: Vec<_> = artifact
        .descriptor()
        .parameters
        .iter()
        .map(|p| p.default)
        .collect();
    let nrd = artifact
        .descriptor()
        .parameters
        .iter()
        .position(|p| p.name == "nrd")
        .context("nrd slot")?;
    edited[nrd] = 0.;
    assert!(matches!(
        artifact.prepare(
            &edited,
            model_kernel_api::TemperatureContext::uniform(325.15)
        ),
        Err(model_kernel_api::Error::Unsupported(_))
    ));
    Ok(())
}

fn instance_fields(
    input: &str,
    vector_width: usize,
) -> Result<Vec<model_prepare_mos::MosParameter>> {
    Ok(
        model_normalize_ngspice::model_card::instance_fields(input, vector_width)?
            .into_iter()
            .map(Into::into)
            .collect(),
    )
}
