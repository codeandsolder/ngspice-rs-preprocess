//! Source DAC occurrence binding; numerical reduction belongs to the material kernel.
use super::{linker, near, prepare_library};
use anyhow::{Result, bail};
use model_normalize_ngspice::{
    linked_source::RootKind,
    qspice::builtin_device::{BuiltinPort, builtin_devices},
};
use model_preprocess_command::WorkBudget;
use std::{fmt::Write as _, fs};

#[test]
fn dac_measured_roles_and_lexical_occurrences() -> Result<()> {
    use model_normalize_ngspice::qspice::builtin_device::DacParameter;
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("dac.lib");
    let mut line = String::from(
        "\u{feff}.subckt dac p n out reference r=1k threshold=0 twos=0\n€D p n out reference ¥",
    );
    for bit in 1..12 {
        write!(line, " b{bit}")?;
    }
    for _ in 0..16 {
        line.push_str(" ¥");
    }
    line.push_str(" DAC RDAC=123 RDAC={r} REF={threshold} TWOS={twos} LSB=1 BUFFER=10 CAPVDD=2n CAPVSS=3n M=2 IC=1 TTOL=1n\n.ends dac\n");
    fs::write(&root, line)?;
    let linked = linker().link(&root)?;
    let budget = WorkBudget::default();
    let devices = builtin_devices(&linked, RootKind::Include, &budget)?;
    let [device] = devices.as_slice() else {
        bail!("expected a DAC");
    };
    let recipe = device.dac_recipe(&budget)?;
    for (r, threshold, twos, expected) in [
        (1000., 0., 0., 1_u16),
        (2000., 2., 0., 0),
        (1000., 0., 1., 2049),
    ] {
        let bound = recipe.resolve(
            &mut |name: &str| match name {
                "r" => Ok(r),
                "threshold" => Ok(threshold),
                "twos" => Ok(twos),
                _ => bail!("unexpected parameter {name}"),
            },
            &budget,
        )?;
        assert_eq!(
            bound.layout.reference,
            &BuiltinPort::Node("reference".into())
        );
        assert_eq!(bound.layout.bits[0], BuiltinPort::Unassigned);
        assert!(
            bound
                .layout
                .reserved
                .iter()
                .all(|port| matches!(port, BuiltinPort::Unassigned))
        );
        assert_eq!(bound.parameters[&DacParameter::Resistance], r);
        assert_eq!(bound.parameters[&DacParameter::Multiplicity], 2.);
        assert_eq!(bound.parameters[&DacParameter::Buffer], 10.);
        let word = bound.decode(7., -2., [-2.; 12])?;
        assert_eq!(word, expected);
        let ladder = bound.ladder(word)?;
        near(
            ladder.reference_output,
            (f64::from(word) + 1.) / (4096. * r),
        );
        near(ladder.reference_output + ladder.return_output, 1. / r);
    }
    // Metadata alone is not electrical admission.
    assert!(prepare_library(&root).is_err());
    Ok(())
}
