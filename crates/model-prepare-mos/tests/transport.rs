use std::collections::BTreeMap;

use anyhow::{Context, Result};
use model_normalize_ngspice::model_card::{
    instance_fields, parse_model_card, parse_spice_constant,
};
use model_prepare_mos::{
    HspiceBsim3BinCandidate, HspiceBsim3CandidateContext, HspiceBsim3Deck,
    HspiceBsim3OccurrenceRecipe, MosModelRecipe, MosSourceKind,
};

#[test]
fn consumer_compiles_serialized_recipe_without_dialect_translation() -> Result<()> {
    let model = MosModelRecipe {
        kind: MosSourceKind::Bsim3HspiceBerkeleyJunction,
        card: parse_model_card(".model n nmos level=53 version=3.3 vth0=.6 rsh=100", 1, &[])?,
        declared_version: Some("3.3".into()),
        effective_version: Some("3.3".into()),
    };
    let occurrence = HspiceBsim3OccurrenceRecipe {
        anchor: "anchor".into(),
        instance_name: "M1".into(),
        candidates: vec![HspiceBsim3BinCandidate {
            model: "n".into(),
            exact: true,
        }],
        fields: instance_fields("L=1u W=3u NRD=1 NRS=2 DTEMP=15", 3)?,
    };
    let recipe = HspiceBsim3Deck {
        models: BTreeMap::from([("n".into(), model)]),
        occurrences: BTreeMap::from([("anchor".into(), occurrence)]),
        occurrence_order: vec!["anchor".into()],
        ..HspiceBsim3Deck::default()
    };
    let encoded = serde_json::to_value(&recipe)?;
    let fields = encoded["models"]["n"].as_object().context("model fields")?;
    assert_eq!(fields.len(), 4);
    for key in ["kind", "card", "declared_version", "effective_version"] {
        assert!(fields.contains_key(key), "{key}");
    }
    let decoded: HspiceBsim3Deck = serde_json::from_value(encoded.clone())?;
    assert_eq!(recipe, decoded);
    let context = HspiceBsim3CandidateContext {
        temperature_k: 300.15,
        nominal_temperature_k: 300.15,
        gmin: 1e-12,
        fingerprint: [2; 16],
    };
    let result = decoded.compile_candidate(context, parse_spice_constant)?;
    let (selected, artifact) = result.get("anchor").context("compiled occurrence")?;
    assert_eq!(selected, "n");
    assert_eq!(artifact.artifact.descriptor().equations.len(), 6);
    assert!((artifact.drawn_geometry_m[1] - 3e-6).abs() < 1e-18);

    let mut invalid = encoded;
    invalid["models"]["n"]["mapping"] = serde_json::json!({});
    assert!(serde_json::from_value::<HspiceBsim3Deck>(invalid).is_err());
    let mut invalid = decoded;
    invalid.models.get_mut("n").context("model")?.kind = MosSourceKind::Bsim4;
    assert!(
        invalid
            .compile_candidate(context, parse_spice_constant)
            .is_err()
    );
    Ok(())
}
