//! Ordered validation-only voltage controls and independently qualified trigger phases.

use super::{InputFormat, Result, bind_trigger_scalar, fs, near, prepared};
use anyhow::Context;

#[test]
fn constant_voltage_triggers_are_validation_only_and_preserve_bias() -> Result<()> {
    use model_normalize_ngspice::{linked_source::RootKind, parameter_scope::ModelLibrary};
    use ngspice_rs_preprocess::waveform::{PreparedSource, PreparedSourceKind};
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("constant-trigger.cir");
    fs::write(&root, b"title\n.subckt cell p n params: gate=1\nV1 p n 2 TRIGGER 0 TRIGGER {gate}\nV2 q n TRIGGER 1 DC 2 TRIGGER 0 AC 3\nV3 r n DC 2 TRIGGER {gate} AC 3 TRIGGER 1\nV4 s n DC 2 TRIGGER 0 TRIGGER 1 Rser=4\nI1 t n DC 2 TRIGGER missing TRIGGER 1\n.ends cell\nX1 a 0 cell gate=1\nX2 b 0 cell gate=0\n.end\n")?;
    let bundle = prepared(&root, InputFormat::LtspiceDeck)?;
    let native = std::str::from_utf8(&bundle.primary.bytes)?;
    let library = ModelLibrary::parse_source(&bundle.primary.bytes, RootKind::Deck)?;
    let scope = library
        .scopes
        .iter()
        .position(|scope| scope.name.as_deref() == Some("cell"))
        .context("missing cell scope")?;
    assert_eq!(bundle.independent_sources.len(), 4);
    for (index, declaration) in bundle.independent_sources.iter().enumerate() {
        assert_eq!(declaration.source, format!("V{}", index + 1));
        assert_eq!(declaration.scope, ["cell"]);
        assert!(declaration.waveform().is_err());
        let PreparedSourceKind::ValidateVoltageControls(control) = &declaration.kind else {
            anyhow::bail!("constant voltage has a fabricated forcing law");
        };
        assert_eq!(control.expressions().count(), 2);
        for gate in [0., 1.] {
            let overrides = [(scope, "gate", gate)];
            let resolve = |expr: &str| library.evaluate_scalar(scope, expr, &overrides);
            near(
                bind_trigger_scalar(control, resolve)?,
                [gate, 0., 1., 1.][index],
            )?;
        }
        let decoded: PreparedSource = serde_json::from_slice(&serde_json::to_vec(declaration)?)?;
        assert_eq!(&decoded, declaration);
        let line = native
            .lines()
            .find(|line| line.starts_with(&format!("V{} ", index + 1)))
            .context("missing original voltage source")?;
        assert!(!line.to_ascii_lowercase().contains(" trigger "), "{line}");
        assert!(
            line.split_ascii_whitespace().any(|field| field == "2"),
            "{line}"
        );
        if matches!(index, 1 | 2) {
            assert!(line.contains("AC 3"), "{line}");
        }
    }
    let current = native
        .lines()
        .find(|line| line.starts_with("I1 "))
        .context("missing current")?;
    assert_eq!(
        current.split_ascii_whitespace().collect::<Vec<_>>(),
        ["I1", "t", "n", "DC", "2"]
    );
    assert!(!native.to_ascii_lowercase().contains("rser="));
    for malformed in ["2 TRIGGER 0 TRIGGER", "TRIGGER 1 + TRIGGER 0 DC 2"] {
        fs::write(&root, format!("title\nV1 a 0 {malformed}\n.end\n"))?;
        assert!(
            prepared(&root, InputFormat::LtspiceDeck).is_err(),
            "{malformed}"
        );
    }
    Ok(())
}

#[test]
fn trigger_runtime_rejects_names_outside_its_own_namespace() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("trigger-phase.cir");
    // Native LTspice 24.0.12: a bare scalar parameter or a user function
    // remains unknown even when the ordinary behavioral namespace defines it.
    for expression in [
        "gate",
        "gate+0.1",
        "exp(gate)",
        "threshold(1)",
        "threshold(V(ctl))",
        "gate+V(ctl)",
        "pi",
        "e",
        "true",
        "false",
        "temper",
        "temperature",
        "frequency",
        "hertz",
        "sign(1)",
        "sqr(1)",
        "trunc(1)",
        "mod(1,2)",
        "gauss(1)",
        "mc(1,2)",
        "flat(1)",
        "abs(1,2)",
        "max(1)",
        "ddt(1,2)",
        "I(V1,0)",
        "V(a,b,c)",
    ] {
        for clauses in [
            format!("TRIGGER {expression} TRIGGER 1"),
            format!("TRIGGER 1 TRIGGER {expression}"),
        ] {
            fs::write(
                &root,
                format!(
                    "title\n.param gate=1\n.func threshold(x) {{x}}\nV1 a 0 2 {clauses}\n.end\n"
                ),
            )?;
            assert!(
                prepared(&root, InputFormat::LtspiceDeck).is_err(),
                "{clauses}"
            );
        }
    }

    Ok(())
}

#[test]
fn trigger_runtime_admits_reference_qualified_intrinsics_without_evaluation() -> Result<()> {
    use model_preprocess_command::WorkBudget;
    use ngspice_rs_preprocess::waveform::PreparedSourceKind;
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("trigger-runtime.cir");
    // Admit the measured runtime vocabulary without evaluating stateful laws.
    for expression in [
        "time",
        "temp",
        "abs(V(ctl))",
        "sgn(1)",
        "sin(1)",
        "cos(1)",
        "tan(1)",
        "asin(1)",
        "acos(1)",
        "atan(1)",
        "arctan(1)",
        "sinh(1)",
        "cosh(1)",
        "tanh(1)",
        "asinh(1)",
        "acosh(1)",
        "atanh(0)",
        "exp(1)",
        "ln(1)",
        "log(1)",
        "log10(1)",
        "sqrt(1)",
        "u(1)",
        "uramp(1)",
        "buf(1)",
        "inv(1)",
        "floor(1)",
        "ceil(1)",
        "round(1)",
        "int(1)",
        "rand(1)",
        "random(1)",
        "white(1)",
        "ddt(V(ctl))",
        "atan2(1,2)",
        "pow(1,2)",
        "pwr(1,2)",
        "pwrs(1,2)",
        "hypot(1,2)",
        "min(1,2)",
        "max(1,2)",
        "delay(V(ctl),1)",
        "if(1,2,3)",
        "limit(1,2,3)",
        "table(1,0,0,2,2)",
        "idt(V(ctl))",
        "V(ctl,0)",
        "I(V1)",
        "1/0",
    ] {
        fs::write(
            &root,
            format!("title\nV1 a 0 2 TRIGGER {expression} TRIGGER 1\n.end\n"),
        )?;
        let bundle = prepared(&root, InputFormat::LtspiceDeck)
            .with_context(|| format!("admitting native runtime syntax {expression}"))?;
        let [source] = bundle.independent_sources.as_slice() else {
            anyhow::bail!("missing validation-only source");
        };
        let PreparedSourceKind::ValidateVoltageControls(control) = &source.kind else {
            anyhow::bail!("constant voltage must not create a clock");
        };
        let mut admitted = Vec::new();
        let final_law = control.bind(
            &WorkBudget::default(),
            |_| anyhow::bail!("unexpected static resolution"),
            |law| {
                admitted.push(law.to_owned());
                Ok(law.to_owned())
            },
        )?;
        assert_eq!(admitted.len(), 2);
        assert!(
            final_law.contains("ltspice_runtime_value(1)"),
            "{final_law}"
        );
    }

    Ok(())
}

#[test]
fn trigger_static_groups_resolve_in_source_scope() -> Result<()> {
    use model_normalize_ngspice::{linked_source::RootKind, parameter_scope::ModelLibrary};
    use ngspice_rs_preprocess::waveform::PreparedSourceKind;
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("trigger-static.cir");
    for expression in ["{gate}", "{threshold(gate)}", "{1/4}", "{0.3}"] {
        fs::write(
            &root,
            format!(
                "title\n.param gate=0.25\n.func threshold(x) {{x}}\nV1 a 0 2 TRIGGER {expression}\n.end\n"
            ),
        )?;
        let bundle = prepared(&root, InputFormat::LtspiceDeck)?;
        let library = ModelLibrary::parse_source(&bundle.primary.bytes, RootKind::Deck)?;
        let PreparedSourceKind::ValidateVoltageControls(control) =
            &bundle.independent_sources[0].kind
        else {
            anyhow::bail!("missing validation-only source");
        };
        let expected =
            model_normalize_ngspice::ltspice::substitute_parameter(if expression == "{0.3}" {
                0.3
            } else {
                0.25
            })?;
        let actual = bind_trigger_scalar(control, |text| library.evaluate_scalar(0, text, &[]))?;
        assert_eq!(actual.to_bits(), expected.to_bits(), "{expression}");
    }
    Ok(())
}

#[test]
fn trigger_static_groups_fall_back_to_restricted_runtime_in_the_actual_occurrence() -> Result<()> {
    use model_normalize_ngspice::{linked_source::RootKind, parameter_scope::ModelLibrary};
    use model_preprocess_command::WorkBudget;
    use ngspice_rs_preprocess::waveform::PreparedSourceKind;
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("trigger-fallback.cir");
    for (expression, accepted) in [
        ("{gate}+V(ctl)", true),
        ("{threshold(gate)}+V(ctl)", true),
        ("{{gate}+V(ctl)}", true),
        ("{abs(V(ctl))}", true),
        ("{time>0.1}", true),
        ("{gate+V(ctl)}", false),
        ("{threshold(V(ctl))}", false),
        ("{missing}", false),
    ] {
        fs::write(
            &root,
            format!(
                "title\n.param gate=0.25\n.func threshold(x) {{x}}\nVctl ctl 0 1\nV1 a 0 2 TRIGGER {expression}\n.end\n"
            ),
        )?;
        let bundle = prepared(&root, InputFormat::LtspiceDeck)?;
        let library = ModelLibrary::parse_source(&bundle.primary.bytes, RootKind::Deck)?;
        let [source] = bundle.independent_sources.as_slice() else {
            anyhow::bail!("missing validation-only source");
        };
        let PreparedSourceKind::ValidateVoltageControls(control) = &source.kind else {
            anyhow::bail!("missing validation-only law");
        };
        let law = control.bind(
            &WorkBudget::default(),
            |text| Ok(library.evaluate_scalar(0, text, &[]).ok()),
            |text| Ok(text.to_owned()),
        );
        assert_eq!(law.is_ok(), accepted, "{expression}: {law:?}");
        if let Ok(law) = law {
            assert!(
                law.to_ascii_lowercase().contains("v(ctl)") || law.contains("time"),
                "{law}"
            );
            assert!(!law.contains("threshold"), "{law}");
            if expression.contains("gate") {
                assert!(law.contains("ltspice_runtime_value(2.5e-1)"), "{law}");
            }
        }
    }
    Ok(())
}

#[test]
fn runtime_intrinsic_and_static_macro_have_independent_namespaces() -> Result<()> {
    use model_normalize_ngspice::{linked_source::RootKind, parameter_scope::ModelLibrary};
    use model_preprocess_command::WorkBudget;
    use ngspice_rs_preprocess::waveform::PreparedSourceKind;
    let directory = tempfile::tempdir()?;
    let root = directory.path().join("trigger-shadow.cir");
    fs::write(&root, b"title\n.func sin(x) {2+x}\n.subckt cell p n\n.func sin(x) {3+x}\nV1 p n 2 TRIGGER {sin(0)} TRIGGER sin(0)\n.ends cell\nV2 a 0 2 TRIGGER {sin(0)} TRIGGER sin(0)\nX1 b 0 cell\n.end\n")?;
    let bundle = prepared(&root, InputFormat::LtspiceDeck)?;
    let library = ModelLibrary::parse_source(&bundle.primary.bytes, RootKind::Deck)?;
    assert_eq!(bundle.independent_sources.len(), 2);
    for declaration in &bundle.independent_sources {
        let scope = if declaration.scope.is_empty() {
            0
        } else {
            library
                .scopes
                .iter()
                .position(|scope| scope.name.as_deref() == Some("cell"))
                .context("missing trigger declaration scope")?
        };
        let PreparedSourceKind::ValidateVoltageControls(control) = &declaration.kind else {
            anyhow::bail!("missing validation-only trigger");
        };
        let mut clauses = Vec::new();
        let runtime = control.bind(
            &WorkBudget::default(),
            |text| library.evaluate_scalar(scope, text, &[]).map(Some),
            |text| {
                clauses.push(text.to_owned());
                Ok(text.to_owned())
            },
        )?;
        let [static_law, runtime_law] = clauses.as_slice() else {
            anyhow::bail!("missing ordered controls");
        };
        near(
            library.evaluate_scalar(scope, static_law, &[])?,
            if scope == 0 { 2. } else { 3. },
        )?;
        // Do not evaluate this law using the source macro resolver:
        // sin belongs to the consumer's intrinsic-only runtime namespace.
        assert_eq!(runtime_law, "sin(ltspice_runtime_value(0))");
        assert_eq!(&runtime, runtime_law);
    }
    Ok(())
}
