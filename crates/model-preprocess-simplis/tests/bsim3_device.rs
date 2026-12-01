use anyhow::{Context, Result};
use model_compact_intrinsic::{ModelVariant, ParameterScope, ParameterValue};
use model_kernel_api::{Capability, PointBuffer};
use model_normalize_ngspice::model_card::parse_spice_constant;
use model_prepare_mos::{
    HspiceBsim3Artifact, HspiceBsim3CompileOptions, HspiceBsim3Model, HspiceBsim3OccurrenceOptions,
    HspiceJunctionSourceOptions,
};
use model_preprocess_command::WorkBudget;
use model_preprocess_simplis::source_dialect::{
    DialectContext, ScopedStatement,
    model_mapping::{DeviceConfiguration, MappingTable, ModelSelection},
};

fn selection(card: &str) -> Result<ModelSelection> {
    let source = [".options HSPICEMODELS=1", card]
        .into_iter()
        .enumerate()
        .map(|(index, line)| ScopedStatement {
            source: "source.net".into(),
            context: DialectContext::default(),
            first_line: index + 1,
            last_line: index + 1,
            text: line.into(),
        })
        .collect::<Vec<_>>();
    MappingTable::resolve(
        &DeviceConfiguration::default(),
        &source,
        &WorkBudget::default(),
    )?
    .select_card(&source[1], &[], &WorkBudget::default())?
    .context("missing model selection")
}

const fn source_options() -> HspiceJunctionSourceOptions {
    HspiceJunctionSourceOptions {
        nominal_temperature_k: 298.15,
        model_scale: 1.,
        aspec: false,
        update: 0,
    }
}

const fn options(scale: f64, temperature: f64) -> HspiceBsim3CompileOptions {
    HspiceBsim3CompileOptions {
        occurrence: HspiceBsim3OccurrenceOptions {
            element_scale: scale,
            default_width_m: 5e-6,
            default_area_m2: [Some(19e-12), Some(23e-12)],
            default_perimeter_m: [Some(13e-6), Some(17e-6)],
            default_squares: [2., 3.],
            temperature_k: temperature,
        },
        default_length_m: 1e-6,
        gmin: 1e-12,
        fingerprint: [21; 16],
    }
}

fn model(card: &str) -> Result<HspiceBsim3Model> {
    selection(card)?
        .hspice_mos_model()?
        .bind_hspice_bsim3_model(source_options(), parse_spice_constant)
}

fn compile(
    model: &mut HspiceBsim3Model,
    fields: &str,
    options: HspiceBsim3CompileOptions,
) -> Result<HspiceBsim3Artifact> {
    model.compile_occurrence(&instance_fields(fields, 3)?, options, parse_spice_constant)
}

fn close(a: f64, b: f64, relative: f64, absolute: f64) {
    assert!(
        a.is_finite()
            && b.is_finite()
            && (a - b).abs() <= relative.mul_add(a.abs().max(b.abs()), absolute),
        "{a:e} != {b:e}"
    );
}

fn values(artifact: &HspiceBsim3Artifact) -> Vec<f64> {
    artifact
        .artifact
        .descriptor()
        .parameters
        .iter()
        .map(|slot| slot.default)
        .collect()
}

fn sample(artifact: &HspiceBsim3Artifact, temperature: f64, voltage: &[f64]) -> Result<Vec<f64>> {
    let candidate = artifact.artifact.prepare(
        &values(artifact),
        model_kernel_api::TemperatureContext::uniform(temperature),
    )?;
    let mut buffer = PointBuffer::new(artifact.artifact.descriptor())?;
    let mut out = buffer.point();
    artifact.artifact.evaluate(&candidate, voltage, &mut out)?;
    let mut values = out
        .current
        .iter()
        .chain(out.charge.iter())
        .copied()
        .collect::<Vec<_>>();
    let residual = &artifact.artifact.descriptor().residual;
    for (pattern, data) in [
        (residual.conductance(), &*out.conductance),
        (residual.capacitance(), &*out.capacitance),
    ] {
        for row in 0..pattern.width() {
            for column in 0..pattern.width() {
                values.push(pattern.value(data, row, column)?);
            }
        }
    }
    Ok(values)
}

fn compare_artifacts(
    a: &HspiceBsim3Artifact,
    b: &HspiceBsim3Artifact,
    ambient_a: f64,
    ambient_b: f64,
    polarity: f64,
) -> Result<()> {
    assert_eq!(
        a.artifact.descriptor().equations,
        b.artifact.descriptor().equations
    );
    for drain in [-0.5f64, -0.05, 0.05, 0.5] {
        let v = [drain, 1.4, 0., drain.min(0.) - 0.25, drain - 0.002, 0.003].map(|x| x * polarity);
        for (left, right) in sample(a, ambient_a, &v)?
            .into_iter()
            .zip(sample(b, ambient_b, &v)?)
        {
            close(left, right, 2e-10, 1e-25);
        }
    }
    Ok(())
}

#[test]
fn explicit_and_default_source_modes_preserve_version_identity() -> Result<()> {
    let level53 = model(".model m NMOS LEVEL=53 VERSION=3.3")?;
    close(
        level53.defaults().get("capmod").context("capmod")?,
        3.,
        0.,
        0.,
    );
    close(
        level53.defaults().get("xpart").context("xpart")?,
        0.,
        0.,
        0.,
    );
    assert_eq!(level53.defaults().version, "3.3.0");
    let level49 = model(".model m PMOS LEVEL=49 VERSION=3.3 CAPMOD=3")?;
    close(
        level49.defaults().get("xpart").context("xpart")?,
        1.,
        0.,
        0.,
    );
    assert_eq!(level49.defaults().polarity, -1);
    for card in [
        ".model m NMOS LEVEL=53 VERSION=3.2.3",
        ".model m NMOS LEVEL=53 VERSION=3.24 ACNQSMOD=1",
        ".model m NMOS LEVEL=53 VERSION=3.3 CAPMOD=4",
        ".model m NMOS LEVEL=53 VERSION=3.3 NQSMOD=2",
        ".model m NMOS LEVEL=53 VERSION=3.3 VTH0=0.5 VTHO=0.6",
        ".model m NMOS LEVEL=53 VERSION=3.3 TNOM=27 TREF=25",
        ".model m NMOS LEVEL=53 VERSION=3.3 UNKNOWN=1",
        ".model m NMOS LEVEL=53 VERSION=3.3 BINFLAG=1",
    ] {
        assert!(model(card).is_err(), "{card}");
    }
    Ok(())
}

#[test]
fn bin_coordinates_use_drawn_si_geometry_before_lithography() -> Result<()> {
    let card = ".model m NMOS LEVEL=53 VERSION=3.3 SCALM=1u LMIN=1 LMAX=2 WMIN=3 WMAX=4 XL=0.1 XLREF=0.1 XW=0.2 XWREF=0.2 LMLT=0.5 WMLT=2";
    let mut model = model(card)?;
    assert!(model.matches_bin([1e-6, 3e-6])?);
    assert!(!model.matches_bin([2e-6, 3e-6])?);
    assert!(!model.matches_bin([1e-6, 4e-6])?);
    let occurrence = compile(&mut model, "L=1 W=3", options(1e-6, 300.15))?;
    assert_eq!(occurrence.drawn_geometry_m, [1e-6, 3e-6]);
    for (name, expected) in [("l", 0.5e-6), ("w", 6e-6)] {
        let parameter = occurrence
            .artifact
            .descriptor()
            .parameters
            .iter()
            .find(|p| p.name == name)
            .context("geometry slot")?;
        close(parameter.default, expected, 1e-14, 0.);
    }
    Ok(())
}

#[test]
fn physical_source_scale_and_local_temperature_are_invariant() -> Result<()> {
    for version in ["3.24", "3.3"] {
        for acm in [0, 1, 2, 3, 10, 11, 12, 13] {
            for family in ["NMOS", "PMOS"] {
                check_scaled(version, acm, family)?;
            }
        }
    }
    Ok(())
}

fn check_scaled(version: &str, acm: i32, family: &str) -> Result<()> {
    let polarity = if family == "NMOS" { 1. } else { -1. };
    let (js, cj) = if acm == 1 {
        (2e-8, 2e-10)
    } else {
        (1e-4, 1e-3)
    };
    let density_scale = if acm == 1 { 1e-6 } else { 1e-12 };
    let prefix = format!(
        ".model m {family} LEVEL=53 VERSION={version} ACM={acm} CALCACM={} TNOM=27 VTH0={} K1=0.5 K2=-0.02 LMLT=0.8 WMLT=1.5 RSH=45 RD=90 RS=60 RDC=3 RSC=5 TRD=0.002 TRS=0.001",
        i32::from(acm == 12),
        0.6 * polarity
    );
    let physical = format!(
        "{prefix} TOX=8n XJ=0.15u XL=0.03u XW=0.04u LINT=0.01u WINT=0.02u CGSO=3e-10 CGDO=2e-10 UA=2e-9 UB=4e-19 UA1=4e-9 UB1=-6e-18 UC=-4e-11 UC1=-5e-11 PSCBE2=1e-5 LL=1e-14 LLN=1 LVTH0=0.03 HDIF=2u LD=0.2u LDIF=0.5u JS={js:e} CJ={cj:e} JSW=2e-8 CJSW=1e-10"
    );
    let scaled = format!(
        "{prefix} SCALM=1u TOX=0.008 XJ=0.15 XL=0.03 XW=0.04 LINT=0.01 WINT=0.02 CGSO=3e-16 CGDO=2e-16 UA=0.002 UB=4e-7 UA1=0.004 UB1=-6e-6 UC=-4e-5 UC1=-5e-5 PSCBE2=10 LL=0.01 LLN=1 LVTH0=0.03 HDIF=2 LD=0.2 LDIF=0.5 JS={:e} CJ={:e} JSW=2e-14 CJSW=1e-16",
        js * density_scale,
        cj * density_scale
    );
    let a = compile(
        &mut model(&physical)?,
        "L=1u W=5u AD=0 PS=7u M=2 NRD=2 GEO=1 DTEMP=15 MULUA=1.3 MULUB=0.8",
        options(1., 310.15),
    )?;
    let b = compile(
        &mut model(&scaled)?,
        "L=1 W=5 AD=0 PS=7 M=2 NRD=2 GEO=1 MULUA=1.3 MULUB=0.8",
        options(1e-6, 325.15),
    )?;
    assert_eq!(a.artifact.descriptor().noise, Capability::Unavailable);
    compare_artifacts(&a, &b, 310.15, 325.15, polarity)?;
    // The local temperature offset is applied anew after a global sweep.
    compare_artifacts(&a, &b, 350.15, 365.15, polarity)
}

#[test]
fn model_and_instance_evaluators_do_not_share_scope_or_repeat_coefficients() -> Result<()> {
    let source = selection(
        ".model m NMOS LEVEL=53 VERSION=3.3 ACM=10 VTH0={same} JS={density} TREF={nominal} RSH=20",
    )?;
    let mut counts = std::collections::BTreeMap::new();
    let mut model =
        source
            .hspice_mos_model()?
            .bind_hspice_bsim3_model(source_options(), |raw| {
                *counts.entry(raw.to_owned()).or_insert(0) += 1;
                match raw {
                    "{same}" => Ok(0.61),
                    "{density}" => Ok(1e-4),
                    "{nominal}" => Ok(27.),
                    _ => parse_spice_constant(raw),
                }
            })?;
    assert!(counts.values().all(|count| *count == 1));
    close(
        model.defaults().get("vth0").context("threshold")?,
        0.61,
        0.,
        0.,
    );
    close(
        model
            .defaults()
            .get("tnom")
            .context("nominal temperature")?,
        300.15,
        1e-14,
        0.,
    );
    let fields = instance_fields("W={same} L=1u M=2 NRD=2 OFF IC=(0.2,0.9,-0.1)", 3)?;
    let occurrence = model.compile_occurrence(&fields, options(1., 300.15), |raw| {
        if raw == "{same}" {
            Ok(5e-6)
        } else {
            parse_spice_constant(raw)
        }
    })?;
    close(occurrence.drawn_geometry_m[1], 5e-6, 0., 0.);
    let slot = |name| -> Result<_> {
        Ok(ModelVariant::Bsim3V33
            .parameter(ParameterScope::Instance, name)
            .context("instance slot")?
            .slot)
    };
    assert_eq!(
        occurrence.instance.get_slot(slot("off")?),
        Some(&ParameterValue::Flag(true))
    );
    assert_eq!(occurrence.instance.get_slot(slot("ad")?), None);
    assert_eq!(
        occurrence.instance.get_slot(slot("icvgs")?),
        Some(&ParameterValue::Real(0.9))
    );
    for bad in [
        "L=1u W=5u NF=2",
        "L=1u W=5u NQSMOD=2",
        "L=1u W=5u DELVTO=0.1 DELVT0=0.2",
        "L=1u W=5u DTEMP=-500",
    ] {
        assert!(
            compile(&mut model, bad, options(1., 300.15)).is_err(),
            "{bad}"
        );
    }
    Ok(())
}

// The explicitly matched Berkeley ACM=10 card has native v3.3 channel and
// junction physics, without native ACM geometry or knee-reference quirks.
// Compare against the independently generated native ngspice 47 witnesses.
fn reference_model(sign: f64) -> Result<HspiceBsim3Model> {
    let family = if sign > 0. { "NMOS" } else { "PMOS" };
    model(&format!(
        ".model m {family} LEVEL=53 VERSION=3.3 ACM=10 TNOM=27 RSH=25 VTH0={} K1=0.5 K2=-0.02 TOX=8n ALPHA0=1e-8 BETA0=0.1 CGSO=3e-10 CGDO=2e-10 JS=1e-4 CJ=5e-4 CJSW=1e-10 CJSWG=2e-10",
        0.6 * sign
    ))
}

fn reference_artifact(
    sign: f64,
    temperature: f64,
    squares: [f64; 2],
) -> Result<HspiceBsim3Artifact> {
    compile(
        &mut reference_model(sign)?,
        &format!(
            "L=1u W=5u M=2 AD=2p AS=3p PD=7u PS=9u NRD={} NRS={}",
            squares[0], squares[1]
        ),
        options(1., temperature),
    )
}

fn fixture_rows<const N: usize>(source: &str) -> Result<Vec<[f64; N]>> {
    source
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| {
            let fields = line
                .split_whitespace()
                .map(str::parse)
                .collect::<std::result::Result<Vec<f64>, _>>()?;
            fields
                .try_into()
                .map_err(|_| anyhow::anyhow!("invalid reference fixture width"))
        })
        .collect()
}

#[test]
fn source_berkeley_matches_independent_native_dc_ac_and_charge_derivatives() -> Result<()> {
    let ac = fixture_rows::<22>(include_str!(
        "../../model-kernel-bsim/tests/fixtures/bsim3v33-dcac-ngspice47.txt"
    ))?;
    let cv = fixture_rows::<40>(include_str!(
        "../../model-kernel-bsim/tests/fixtures/bsim3v33-cv-ngspice47.txt"
    ))?;
    assert_eq!(ac.len(), 256);
    assert_eq!(cv.len(), 64);
    for (group, cv) in ac.as_chunks::<4>().0.iter().zip(cv) {
        let [sign, celsius, nrd, nrs, vd, vg, vs, vb, ..] = group[0];
        let temperature = celsius + 273.15;
        let artifact = reference_artifact(sign, temperature, [nrd, nrs])?;
        let mut voltage = vec![vd, vg, vs, vb];
        let mut rows = [0, 1, 2, 3];
        for (row, squares) in [(0, nrd), (2, nrs)] {
            if squares > 0. {
                rows[row] = voltage.len();
                voltage.push(group[0][10 + row].mul_add(25. * squares / 2., voltage[row]));
            }
        }
        let n = voltage.len();
        let point = sample(&artifact, temperature, &voltage)?;
        for row in 0..n {
            close(
                point[row],
                if row < 4 { -group[0][10 + row] } else { 0. },
                1e-7,
                1e-12,
            );
        }
        let conductance = &point[2 * n..2 * n + n * n];
        let capacitance = &point[2 * n + n * n..];
        for (r, row) in rows.into_iter().enumerate() {
            for (c, column) in rows.into_iter().enumerate() {
                close(
                    capacitance[row * n + column],
                    cv[24 + 4 * r + c],
                    3e-6,
                    1e-22,
                );
            }
        }
        for (excitation, witness) in group.iter().enumerate() {
            let mut ac = vec![[0.; 2]; n];
            ac[excitation][0] = 1.;
            for (row, squares) in [(0, nrd), (2, nrs)] {
                if squares > 0. {
                    let resistance = 25. * squares / 2.;
                    ac[rows[row]] = [
                        witness[14 + 2 * row].mul_add(resistance, ac[row][0]),
                        witness[15 + 2 * row] * resistance,
                    ];
                }
            }
            let omega = std::f64::consts::TAU * witness[9];
            let mut expected = vec![[0.; 2]; n];
            for (row, target) in expected.iter_mut().take(4).enumerate() {
                *target = [-witness[14 + 2 * row], -witness[15 + 2 * row]];
            }
            // Correct the raw native AC stamp with independently measured dQ/dV,
            // as in the native kernel witness. The source artifact uses dQ/dV.
            for (r, row) in rows.into_iter().enumerate() {
                for (c, column) in rows.into_iter().enumerate() {
                    let delta = omega * (cv[24 + 4 * r + c] - cv[8 + 4 * r + c]);
                    expected[row][0] = (-delta).mul_add(ac[column][1], expected[row][0]);
                    expected[row][1] = delta.mul_add(ac[column][0], expected[row][1]);
                }
            }
            for (row, target) in expected.into_iter().enumerate() {
                let mut observed = [0.; 2];
                for (column, [re, im]) in ac.iter().copied().enumerate() {
                    let g = conductance[row * n + column];
                    let wc = omega * capacitance[row * n + column];
                    observed[0] += g.mul_add(re, -wc * im);
                    observed[1] += g.mul_add(im, wc * re);
                }
                close(observed[0], target[0], 1e-7, 1e-12);
                close(observed[1], target[1], 1e-7, 1e-12);
            }
        }
    }
    Ok(())
}

#[test]
fn source_berkeley_matches_independent_native_transient_currents() -> Result<()> {
    let rows = fixture_rows::<15>(include_str!(
        "../../model-kernel-bsim/tests/fixtures/bsim3v33-transient-ngspice47.txt"
    ))?;
    assert_eq!(rows.len(), 56);
    for [
        sign,
        celsius,
        _,
        vd,
        vg,
        vs,
        vb,
        dd,
        dg,
        ds,
        db,
        id,
        ig,
        is,
        ib,
    ] in rows
    {
        let temperature = celsius + 273.15;
        let artifact = reference_artifact(sign, temperature, [0., 0.])?;
        let point = sample(&artifact, temperature, &[vd, vg, vs, vb])?;
        let capacitance = &point[24..];
        for (row, reference) in [id, ig, is, ib].into_iter().enumerate() {
            let current = capacitance[row * 4..row * 4 + 4]
                .iter()
                .zip([dd, dg, ds, db])
                .fold(point[row], |sum, (cap, dvdt)| cap.mul_add(dvdt, sum));
            close(current, -reference, 1e-4, 1e-10);
        }
    }
    Ok(())
}

#[test]
fn source_v33_earlier_charge_modes_match_independent_transient() -> Result<()> {
    let rows = fixture_rows::<22>(include_str!(
        "../../model-kernel-bsim/tests/fixtures/bsim3v33-earlier-transient-ngspice47.txt"
    ))?;
    assert_eq!(rows.len(), 504);
    for [
        capmod,
        xpart,
        length,
        width,
        cgdl,
        cgsl,
        ngate,
        sign,
        celsius,
        _,
        vd,
        vg,
        vs,
        vb,
        dd,
        dg,
        ds,
        db,
        id,
        ig,
        is,
        ib,
    ] in rows
    {
        let polarity = if sign > 0. { "NMOS" } else { "PMOS" };
        let mut card = model(&format!(
            ".model m {polarity} LEVEL=53 VERSION=3.3 ACM=10 TNOM=27 RSH=25 VTH0={} K1=0.5 K2=-0.02 TOX=8n ALPHA0=1e-8 BETA0=0.1 CGSO=3e-10 CGDO=2e-10 JS=1e-4 CJ=5e-4 CJSW=1e-10 CJSWG=2e-10 CAPMOD={capmod} XPART={xpart} CGDL={cgdl:e} CGSL={cgsl:e} NGATE={ngate:e}",
            sign * 0.6
        ))?;
        let temperature = celsius + 273.15;
        let artifact = compile(
            &mut card,
            &format!("L={length:e} W={width:e} M=2 AD=2p AS=3p PD=7u PS=9u NRD=0 NRS=0"),
            options(1., temperature),
        )?;
        let point = sample(&artifact, temperature, &[vd, vg, vs, vb])?;
        let capacitance = &point[24..];
        for (row, reference) in [id, ig, is, ib].into_iter().enumerate() {
            let current = capacitance[row * 4..row * 4 + 4]
                .iter()
                .zip([dd, dg, ds, db])
                .fold(point[row], |sum, (cap, dvdt)| cap.mul_add(dvdt, sum));
            close(current, -reference, 1e-4, 1e-10);
        }
    }
    Ok(())
}

#[test]
fn source_overlap_defaults_and_aliases_preserve_explicit_coefficients() -> Result<()> {
    // HSPICE MOSFET Models Manual X-2005.09, pp. 419, 426: the default
    // bulk overlap is zero; inferred D/S overlap cannot be negative.
    // The light-diffusion overlap names alias the physical BSIM3 slots.
    let card = ".model m NMOS LEVEL=53 VERSION=3.3 TOX=10n DLC=10n DWC=20n CGS1=8e-10 CGD1=1e-10 LCGS1=2e-10 WCGD1=3e-10";
    let resolved = model(card)?;
    let defaults = resolved.defaults();
    close(defaults.get("cgso").context("source overlap")?, 0., 0., 0.);
    close(defaults.get("cgdo").context("drain overlap")?, 0., 0., 0.);
    close(defaults.get("cgbo").context("bulk overlap")?, 0., 0., 0.);
    close(
        defaults.get("cgsl").context("source light overlap")?,
        8e-10,
        0.,
        0.,
    );
    close(
        defaults.get("lcgsl").context("length light overlap")?,
        2e-10,
        0.,
        0.,
    );
    close(
        defaults.get("wcgdl").context("width light overlap")?,
        3e-10,
        0.,
        0.,
    );
    for name in ["cgso", "cgdo", "cgbo"] {
        assert!(!defaults.is_given(name));
    }
    let explicit = model(&format!("{card} CGSO=5e-10 CGDO=2e-10 CGBO=3e-10"))?;
    for (name, value) in [("cgso", 5e-10), ("cgdo", 2e-10), ("cgbo", 3e-10)] {
        close(
            explicit.defaults().get(name).context("explicit overlap")?,
            value,
            0.,
            0.,
        );
        assert!(explicit.defaults().is_given(name));
    }
    assert!(model(&format!("{card} CGSL=2e-10")).is_err());
    Ok(())
}

#[test]
fn binunit_zero_scales_threshold_aliases_before_binding() -> Result<()> {
    let literal = model(
        ".model m NMOS LEVEL=53 VERSION=3.3 BINUNIT=0 VTH0=0.6 LVTH0=1e-8 WVTH0=2e-8 PVTH0=3e-14",
    )?;
    let aliases = model(
        ".model m NMOS LEVEL=53 VERSION=3.3 BINUNIT=0 SCALM=1u VTHO=0.6 LVTHO=0.01 WVTHO=0.02 PVTHO=0.03",
    )?;
    for name in ["vth0", "lvth0", "wvth0", "pvth0"] {
        close(
            literal
                .defaults()
                .get(name)
                .context("literal bin coefficient")?,
            aliases
                .defaults()
                .get(name)
                .context("aliased bin coefficient")?,
            1e-15,
            0.,
        );
    }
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

#[test]
fn exact_releases_source_defaults_and_charge_modes() -> Result<()> {
    for (version, family_name, variant) in [
        ("3.2.4", "bsim3v324", ModelVariant::Bsim3V32),
        ("3.3", "bsim3v33", ModelVariant::Bsim3V33),
    ] {
        for (level, default_capmod, default_xpart) in [(49, 0., 1.), (53, 3., 0.)] {
            let prefix = format!(".model m NMOS LEVEL={level} VERSION={version}");
            let defaults = model(&prefix)?;
            assert_eq!(defaults.defaults().get("capmod"), Some(default_capmod));
            assert_eq!(defaults.defaults().get("xpart"), Some(default_xpart));
            for capmod in 0..4 {
                for nqs in 0..2 {
                    let mut source = model(&format!("{prefix} CAPMOD={capmod} NQSMOD={nqs}"))?;
                    let compiled = compile(
                        &mut source,
                        "L=1u W=5u NRD=0 NRS=0 IC=(0.2,0.9,-0.1)",
                        options(1., 300.15),
                    )?;
                    let descriptor = compiled.artifact.descriptor();
                    assert_eq!(descriptor.family, family_name);
                    assert_eq!(compiled.instance.variant(), variant);
                    assert_eq!(descriptor.charge, Capability::Computed);
                    assert_eq!(descriptor.noise, Capability::Unavailable);
                    let metadata = compiled.artifact.metadata(&compiled.prepared)?;
                    assert_eq!(metadata.deficit_row, (nqs == 1).then_some(4));
                    assert!(!metadata.charge_mode.ac_nqs());
                    let mut voltage = vec![0.4, 1.4, 0., -0.25];
                    if nqs == 1 {
                        voltage.push(0.);
                    }
                    assert!(
                        sample(&compiled, 300.15, &voltage)?
                            .iter()
                            .all(|v| v.is_finite())
                    );
                    // An occurrence override can disable the selected model NQS law.
                    let override_qs = compile(
                        &mut source,
                        "L=1u W=5u NRD=0 NRS=0 NQSMOD=0",
                        options(1., 300.15),
                    )?;
                    assert!(
                        override_qs
                            .artifact
                            .metadata(&override_qs.prepared)?
                            .charge_mode
                            .available()
                    );
                }
            }
        }
    }
    let mut invalid = model(".model m NMOS LEVEL=53 VERSION=3.24 XPART=-1")?;
    assert!(compile(&mut invalid, "L=1u W=5u", options(1., 300.15)).is_err());
    let mut old = model(".model m NMOS LEVEL=53 VERSION=3.24")?;
    assert!(compile(&mut old, "L=1u W=5u ACNQSMOD=0", options(1., 300.15)).is_err());
    Ok(())
}

#[path = "bsim3_device/v324.rs"]
mod v324;
