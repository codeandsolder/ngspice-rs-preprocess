use anyhow::{Context, Result};
use model_normalize_ngspice::model_card::parse_spice_constant;
use model_prepare_mos::{
    Bsim3JunctionKind, Bsim3Release, HspiceMosCandidateContext, HspiceMosDeck, HspiceMosKind,
    HspiceMosModel, SourcePolarity,
};

#[test]
fn typed_recipe_prepares_without_lexical_translation() -> Result<()> {
    let input = r#"{
        "options": {},
        "models": {
            "channel": {
                "kind": {"family":"bsim3","junction":"berkeley","release":"3.3"},
                "polarity":"pmos",
                "parameters":[{"name":"vth0","expression":"{threshold}"}]
            }
        },
        "occurrences": {
            "anchor": {"anchor":"anchor","instance_name":"m1",
                "candidates":[{"model":"channel","exact":true}],
                "fields":[{"name":"L","expression":"1u"},{"name":"W","expression":"{width}"}]}
        },
        "occurrence_order":["anchor"]
    }"#;
    let deck: HspiceMosDeck = serde_json::from_str(input)?;
    let model = deck.models.get("channel").context("missing model")?;
    assert_eq!(
        model.kind,
        HspiceMosKind::Bsim3 {
            junction: Bsim3JunctionKind::Berkeley,
            release: Bsim3Release::V33
        }
    );
    assert_eq!(model.polarity, SourcePolarity::Pmos);
    let json = serde_json::to_value(&deck)?;
    assert_eq!(json, serde_json::from_str::<serde_json::Value>(input)?);
    let roundtrip: HspiceMosDeck = serde_json::from_value(json)?;
    assert_eq!(deck, roundtrip);
    for width in [2e-6, 8e-6] {
        let context = HspiceMosCandidateContext {
            temperature_k: 300.15,
            nominal_temperature_k: 300.15,
            gmin: 1e-12,
            fingerprint: [7; 16],
        };
        let compiled = roundtrip.compile_bsim3_candidate(context, |raw| match raw {
            "{width}" => Ok(width),
            "{threshold}" => Ok(-0.7),
            _ => parse_spice_constant(raw),
        })?;
        let (name, artifact) = compiled.get("anchor").context("missing artifact")?;
        assert_eq!(name, "channel");
        assert!((artifact.drawn_geometry_m[1] - width).abs() < 1e-18);
    }
    Ok(())
}

#[test]
fn transport_rejects_unqualified_or_lexical_identity() -> Result<()> {
    let valid = serde_json::json!({"kind":{"family":"bsim4","release":"4.70"},"polarity":"nmos","parameters":[]});
    let model: HspiceMosModel = serde_json::from_value(valid.clone())?;
    assert!(matches!(model.kind, HspiceMosKind::Bsim4 { .. }));
    let mut invalid = valid.clone();
    invalid["kind"]["release"] = serde_json::json!("3.3");
    assert!(serde_json::from_value::<HspiceMosModel>(invalid).is_err());
    let mut lexical = valid;
    lexical["source"] = serde_json::json!("source.cir");
    assert!(serde_json::from_value::<HspiceMosModel>(lexical).is_err());
    Ok(())
}

#[test]
fn bsim4_candidate_rebinds_bins_and_preserves_geometry() -> Result<()> {
    use model_compact_intrinsic::Bsim4PrimaryCoefficients;
    let input = r#"{
        "options": {"SCALE":"1u","SCALM":"1u","DEFAD":"2p","DEFAS":"3p","DEFNRD":"2"},
        "models":{
            "low":{"kind":{"family":"bsim4","release":"4.5"},"polarity":"nmos","parameters":[
                {"name":"ACM","expression":"10"},{"name":"LMIN","expression":"0.5"},{"name":"LMAX","expression":"1"},
                {"name":"WMIN","expression":"1"},{"name":"WMAX","expression":"3"},
                {"name":"LMLT","expression":"0.5"},{"name":"RSH","expression":"10"}]},
            "high":{"kind":{"family":"bsim4","release":"4.70"},"polarity":"pmos","parameters":[
                {"name":"ACM","expression":"10"},{"name":"LMIN","expression":"1"},{"name":"LMAX","expression":"2"},
                {"name":"WMIN","expression":"1"},{"name":"WMAX","expression":"3"},
                {"name":"WMLT","expression":"2"},{"name":"RSH","expression":"20"}]}
        },
        "occurrences":{"anchor":{"anchor":"anchor","instance_name":"m1","candidates":[
            {"model":"low","exact":false},{"model":"high","exact":false}],"fields":[
                {"name":"L","expression":"length"},{"name":"W","expression":"4"},{"name":"NF","expression":"2"},
                {"name":"M","expression":"3"},{"name":"AD","expression":"0"},{"name":"NRD","expression":"0"},
                {"name":"DTEMP","expression":"10"},{"name":"RDC","expression":"4"},{"name":"DELVTO","expression":"0.1"}]}},
        "occurrence_order":["anchor"]
    }"#;
    let deck: HspiceMosDeck = serde_json::from_str(input)?;
    let roundtrip: HspiceMosDeck = serde_json::from_slice(&serde_json::to_vec(&deck)?)?;
    assert_eq!(roundtrip, deck);
    let context = HspiceMosCandidateContext {
        temperature_k: 300.15,
        nominal_temperature_k: 300.15,
        gmin: 1e-12,
        fingerprint: [7; 16],
    };
    let close = |actual: f64, expected: f64| {
        assert!(
            (actual - expected).abs() <= 1e-12 * expected.abs().max(1e-24),
            "{actual} != {expected}"
        );
    };
    for (length, expected, width, length_after) in [
        (0.9, "low", 4e-6, 0.45e-6),
        (1., "high", 8e-6, 1e-6),
        (0.9, "low", 4e-6, 0.45e-6),
    ] {
        let bound = roundtrip.bind_bsim4_candidate(context, |raw| {
            if raw == "length" {
                Ok(length)
            } else {
                parse_spice_constant(raw)
            }
        })?;
        let (alias, occurrence) = bound.get("anchor").context("missing bound occurrence")?;
        assert_eq!(alias, expected);
        close(occurrence.channel_geometry_m[0], length_after);
        close(occurrence.channel_geometry_m[1], width);
        close(occurrence.multiplier, 3.);
        close(occurrence.operating_temperature_k, 310.15);
        assert_eq!(occurrence.diffusion()[0].area_m2, Some(0.));
        close(
            occurrence.diffusion()[1]
                .area_m2
                .context("default source area missing")?,
            3e-12,
        );
        assert_eq!(occurrence.diffusion()[0].squares, Some(0.));
        let physical = occurrence.prepare_physical(
            width / 2.,
            width,
            Bsim4PrimaryCoefficients {
                threshold_voltage_v: 0.5,
                mobility_m2_per_vs: 0.04,
                body_effect_sqrt_v: 0.5,
                subthreshold_factor: 1.2,
            },
        )?;
        close(physical.channel.coefficients.threshold_voltage_v, 0.6);
    }
    let missing = roundtrip.bind_bsim4_candidate(context, |raw| {
        if raw == "length" {
            Ok(3.)
        } else {
            parse_spice_constant(raw)
        }
    });
    assert!(missing.is_err());
    let mut invalid = roundtrip;
    invalid.occurrence_order.push("anchor".to_owned());
    assert!(invalid.bind_bsim4_candidate(context, |_| Ok(1.)).is_err());
    Ok(())
}
