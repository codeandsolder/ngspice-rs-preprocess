//! Synthetic graph/measurement association witnesses, independent of retention.
use anyhow::{Context, Result};
use ngspice_rs_preprocess::{
    Cancellation, InputFormat, Options, PreparedBundle, Request, SourceInput, WorkBudget,
    analysis_plan::{
        AnalysisPlan, Directive, DirectiveOrigin, Disposition,
        graph::{GraphAnalysis, GraphSetting, PostProcessIntent, bind_probe_measurements},
    },
    bundle::{read_bundle, validate, write_manifest},
    prepare,
};
use std::fs;

const SPEC: &str = r"Gain\sMargin\s(dB\sPlot)|0|0|0|0";
const GRAPH: &str = r#".GRAPH "db(:out/:in)" Curvelabel="Gain" analysis="ac" userid=Probe1$GAIN. MeasureSpec="Gain\sMargin\s(dB\sPlot)|0|0|0|0""#;
const POST: &str = r".post_process probe_measure Probe1$GAIN. Gain\sMargin\s(dB\sPlot)|0|0|0|0";

fn prepared(body: &str) -> Result<PreparedBundle> {
    let directory = tempfile::tempdir()?;
    let source = directory.path().join("graph.net");
    fs::write(
        &source,
        format!(
            "synthetic graph witness\nV1 in 0 DC 2 AC 1\nR1 in out 1k\nR2 out 0 1k\n{body}\n.end\n"
        ),
    )?;
    let bundle = prepare(
        &Request {
            format: InputFormat::SimetrixDeck,
            input: SourceInput::File(source),
            libraries: Vec::new(),
            search_paths: Vec::new(),
        },
        &Options::default(),
        &Cancellation::default(),
    )?;
    let electrical = std::str::from_utf8(&bundle.primary.bytes)?;
    assert!(!electrical.to_ascii_lowercase().contains(".graph "));
    assert!(!electrical.to_ascii_lowercase().contains(".post_process "));
    Ok(bundle)
}

fn plan(body: &str) -> Result<AnalysisPlan> {
    prepared(body)?
        .analysis_plan
        .context("missing typed graph plan")
}

#[test]
fn op_only_does_not_execute_ac_probe() -> Result<()> {
    let plan = plan(&format!("{GRAPH}\n{POST}\n.op"))?;
    plan.validate_unbound_execution()?;
    assert_eq!(plan.entries[0].disposition, Disposition::Inactive);
    assert_eq!(plan.entries[1].disposition, Disposition::Inactive);
    assert!(matches!(
        plan.entries[0].origin,
        DirectiveOrigin::Source {
            first_line: 5,
            last_line: 5,
            ..
        }
    ));
    let Directive::Graph { intent } = &plan.entries[0].directive else {
        anyhow::bail!("missing graph intent")
    };
    assert_eq!(intent.expression, r#""db(:out/:in)""#);
    assert_eq!(intent.user_id(), Some("Probe1$GAIN."));
    assert_eq!(
        intent.settings[1],
        GraphSetting::Analysis {
            analyses: vec![GraphAnalysis::Ac]
        }
    );
    assert_eq!(
        intent.settings[3],
        GraphSetting::MeasureSpec {
            specification: SPEC.into()
        }
    );
    assert_eq!(
        plan.entries[1].directive,
        Directive::PostProcess {
            intent: PostProcessIntent::ProbeMeasure {
                user_id: "Probe1$GAIN.".into(),
                specification: SPEC.into()
            }
        }
    );
    assert!(bind_probe_measurements(&plan, 2, &WorkBudget::default())?.is_empty());
    assert!(bind_probe_measurements(&plan, 3, &WorkBudget::default()).is_err());
    Ok(())
}

#[test]
fn active_post_process_preserves_graph_and_source_order() -> Result<()> {
    let plan = plan(&format!("{POST}\n{GRAPH}\n.ac lin 3 100 300\n.op"))?;
    plan.validate_supported()?;
    assert!(plan.validate_unbound_execution().is_err());
    assert_eq!(plan.entries[0].disposition, Disposition::RequiresBinding);
    assert_eq!(plan.entries[1].disposition, Disposition::Metadata);
    let bound = bind_probe_measurements(&plan, 2, &WorkBudget::default())?;
    assert_eq!(bound.len(), 1);
    assert_eq!(bound[0].graph, &plan.entries[1]);
    assert_eq!(bound[0].measurement, &plan.entries[0]);
    assert!(bind_probe_measurements(&plan, 3, &WorkBudget::default())?.is_empty());
    let serialized = serde_json::to_string(&plan)?;
    let restored: AnalysisPlan = serde_json::from_str(&serialized)?;
    assert_eq!(restored, plan);
    restored.validate_supported()?;
    let mut invalid = restored;
    invalid.entries[0].disposition = Disposition::Inactive;
    assert!(invalid.validate_supported().is_err());
    Ok(())
}

#[test]
fn separate_ids_and_disjoint_analysis_selectors() -> Result<()> {
    let body = format!(
        "{GRAPH}\n.GRAPH :out analysis=TRAN userid=Probe1$GAIN.\n.GRAPH :out analysis=AC userid=Other.\n{POST}\n.post_process probe_measure Other. Mean|1|2\n.tran 1u 1m\n.ac lin 3 100 300"
    );
    let plan = plan(&body)?;
    plan.validate_supported()?;
    let ac = bind_probe_measurements(&plan, 6, &WorkBudget::default())?;
    assert_eq!(ac.len(), 2);
    assert_eq!(ac[0].graph, &plan.entries[0]);
    assert_eq!(ac[0].measurement, &plan.entries[3]);
    assert_eq!(ac[1].graph, &plan.entries[2]);
    assert_eq!(ac[1].measurement, &plan.entries[4]);
    let transient = bind_probe_measurements(&plan, 5, &WorkBudget::default())?;
    assert_eq!(transient.len(), 1);
    assert_eq!(transient[0].graph, &plan.entries[1]);
    assert_eq!(transient[0].measurement, &plan.entries[3]);
    Ok(())
}

#[test]
fn ambiguous_missing_and_arbitrary_scripts_remain_unsupported() -> Result<()> {
    for body in [
        format!("{GRAPH}\n.GRAPH :out analysis=AC userid=Probe1$GAIN.\n{POST}\n.op"),
        format!("{GRAPH}\n.post_process probe_measure Missing. {SPEC}\n.op"),
        format!("{GRAPH}\n.post_process external_script.sxscr \"argument one\" two\n.op"),
    ] {
        let plan = plan(&body)?;
        let post = plan
            .entries
            .iter()
            .find(|entry| entry.command == ".POST_PROCESS")
            .context("missing post-process")?;
        assert_eq!(post.disposition, Disposition::Unsupported);
        assert!(plan.validate_supported().is_err());
    }
    let plan = plan(".post_process external_script.sxscr \"argument one\" two\n.op")?;
    assert_eq!(
        plan.entries[0].directive,
        Directive::PostProcess {
            intent: PostProcessIntent::Script {
                script: "external_script.sxscr".into(),
                arguments: vec![r#""argument one""#.into(), "two".into()]
            }
        }
    );
    Ok(())
}

#[test]
fn graph_measurement_and_retention_are_independent() -> Result<()> {
    let graph_only = plan(&format!("{GRAPH}\n.ac lin 3 100 300"))?;
    graph_only.validate_unbound_execution()?;
    let inline = plan(
        r#".GRAPH :out analysis="ac|tran" measureLabel[0]="Mean" measure[0]="Mean1(cv(%curve%))"
.ac lin 3 100 300"#,
    )?;
    inline.validate_supported()?;
    assert_eq!(inline.entries[0].disposition, Disposition::RequiresBinding);
    let disabled = plan(&format!("{GRAPH} disabled=true\n{POST}\n.ac lin 3 100 300"))?;
    disabled.validate_unbound_execution()?;
    let keep = plan(&format!("{GRAPH}\n{POST}\n.keep V(out)\n.op"))?;
    assert!(matches!(
        keep.entries[2].directive,
        Directive::Observation { .. }
    ));
    assert_eq!(keep.entries[2].disposition, Disposition::RequiresBinding);
    Ok(())
}

#[test]
fn malformed_graph_or_probe_command_is_not_an_inactive_operation() {
    for body in [
        ".GRAPH :out analysis=ac|\n.op",
        ".GRAPH :out analysis=op\n.op",
        ".GRAPH :out analysis=ac analysis=tran\n.op",
        ".GRAPH :out measure[1]=x\n.op",
        ".GRAPH :out measure[0]=x measure[00]=y\n.op",
        ".GRAPH :out measureLabel[0]=x\n.op",
        ".post_process probe_measure Probe1$GAIN.\n.op",
        ".post_process probe_measure Probe1$GAIN. |0\n.op",
    ] {
        assert!(plan(body).is_err(), "accepted malformed source: {body}");
    }
}

#[test]
fn mixed_dialect_graph_identifiers_are_not_interchangeable() -> Result<()> {
    use ngspice_rs_preprocess::analysis_plan::{AnalysisDialect, graph::resolve};
    let mut plan = plan(&format!("{GRAPH}\n{POST}\n.ac lin 3 100 300"))?;
    let mut other_graph = plan.entries[0].clone();
    other_graph.dialect = AnalysisDialect::Simplis;
    plan.entries.insert(1, other_graph);
    resolve(&mut plan, &WorkBudget::default())?;
    let bound = bind_probe_measurements(&plan, 3, &WorkBudget::default())?;
    assert_eq!(bound.len(), 1);
    assert_eq!(bound[0].graph, &plan.entries[0]);
    plan.entries.remove(0);
    resolve(&mut plan, &WorkBudget::default())?;
    assert!(plan.validate_supported().is_err());
    Ok(())
}

#[test]
fn graph_wire_roundtrip_and_activity_validation() -> Result<()> {
    for (body, expected) in [
        (format!("{GRAPH}\n{POST}\n.op"), Disposition::Inactive),
        (
            format!("{GRAPH}\n{POST}\n.ac lin 3 100 300"),
            Disposition::RequiresBinding,
        ),
        (
            ".post_process external_script.sxscr argument\n.op".into(),
            Disposition::Unsupported,
        ),
    ] {
        let bundle = prepared(&body)?;
        let directory = tempfile::tempdir()?;
        let path = directory.path();
        for artifact in bundle.artifacts() {
            fs::write(path.join(&artifact.filename), &artifact.bytes)?;
        }
        let manifest = path.join("manifest.json");
        validate(&bundle)?;
        write_manifest(&bundle, fs::File::create(&manifest)?)?;
        let mut restored = read_bundle(path, &WorkBudget::default())?;
        assert_eq!(restored.analysis_plan, bundle.analysis_plan);
        let plan = restored
            .analysis_plan
            .as_mut()
            .context("missing wire graph plan")?;
        let post = plan
            .entries
            .iter_mut()
            .find(|entry| entry.command == ".POST_PROCESS")
            .context("missing wire post-process")?;
        assert_eq!(post.disposition, expected);
        post.disposition = if expected == Disposition::Inactive {
            Disposition::Metadata
        } else {
            Disposition::Inactive
        };
        assert!(validate(&restored).is_err());
        write_manifest(&restored, fs::File::create(&manifest)?)?;
        assert!(read_bundle(path, &WorkBudget::default()).is_err());
    }
    Ok(())
}
