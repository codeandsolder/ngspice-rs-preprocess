use anyhow::{Context, Result};
use model_normalize_ngspice::model_card::parse_spice_constant;
use model_prepare_mos::{
    Bsim3JunctionKind, Bsim3Release, HspiceBsim3CandidateContext, HspiceBsim3Deck, HspiceMosKind,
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
    let deck: HspiceBsim3Deck = serde_json::from_str(input)?;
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
    let roundtrip: HspiceBsim3Deck = serde_json::from_value(json)?;
    assert_eq!(deck, roundtrip);
    for width in [2e-6, 8e-6] {
        let context = HspiceBsim3CandidateContext {
            temperature_k: 300.15,
            nominal_temperature_k: 300.15,
            gmin: 1e-12,
            fingerprint: [7; 16],
        };
        let compiled = roundtrip.compile_candidate(context, |raw| match raw {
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
