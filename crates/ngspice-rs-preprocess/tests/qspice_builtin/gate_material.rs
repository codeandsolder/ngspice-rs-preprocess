//! Independent electrical material witnesses, without an event solver.
use super::linker;
use anyhow::{Context, Result, bail, ensure};
use model_normalize_ngspice::{
    linked_source::RootKind,
    qspice::builtin_device::{BoundGate, GateOutput, builtin_devices},
};
use model_preprocess_command::WorkBudget;
use std::fs;

fn with_gate<T>(attributes: &str, check: impl FnOnce(BoundGate<'_>) -> Result<T>) -> Result<T> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("gate.lib");
    fs::write(
        &root,
        format!("\u{feff}* source\n¥G dd ss q bar in ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ AND {attributes}\n"),
    )?;
    let linked = linker().link(&root)?;
    let budget = WorkBudget::default();
    let devices = builtin_devices(&linked, RootKind::Include, &budget)?;
    let [device] = devices.as_slice() else {
        bail!("expected a gate");
    };
    let recipe = device.gate_recipe(&budget)?;
    check(recipe.resolve(
        &mut |name: &str| bail!("unexpected parameter {name}"),
        &budget,
    )?)
}

fn number(value: &str) -> Result<f64> {
    Ok(value.parse()?)
}

fn compare(actual: f64, expected: f64, relative: f64, absolute: f64, row: &str) {
    assert!(
        actual.is_finite()
            && expected.is_finite()
            && (actual - expected).abs() <= relative.mul_add(expected.abs(), absolute),
        "{row}: {actual:.17e} != {expected:.17e}"
    );
}

#[test]
fn transition_material_matches_all_measured_interior_points() -> Result<()> {
    let mut count = 0;
    for line in include_str!("../fixtures/qspice_logic/gate_transition.psv")
        .lines()
        .skip(1)
    {
        let row = line.split('|').collect::<Vec<_>>();
        let [
            _,
            _,
            source,
            sink,
            z,
            _,
            _,
            _,
            _,
            _,
            dd,
            ss,
            output,
            idd,
            iss,
        ] = row.as_slice()
        else {
            bail!("invalid transition witness");
        };
        let voltage = number(output)?;
        // Both independently forced rail currents provide the measured
        // conductance ratio. The resulting fraction is the material input,
        // not an assumed or reconstructed solver event time.
        let upper = -number(idd)? / (number(dd)? - voltage);
        let lower = number(iss)? / (voltage - number(ss)?);
        let fraction = upper / (upper + lower);
        ensure!(upper > 0. && lower > 0. && (0. ..1.).contains(&fraction));
        let material = GateOutput {
            source_resistance: number(source)?,
            sink_resistance: number(sink)?,
            cap_positive: 0.,
            cap_negative: 0.,
            impedance_multiplier: number(z)?,
        }
        .material()?;
        let actual = material.at(fraction)?;
        compare(actual.upper, upper, 0., 1e-15, line);
        compare(actual.lower, lower, 0., 1e-15, line);
        count += 1;
    }
    assert_eq!(count, 2373);
    Ok(())
}

#[derive(Clone, Copy)]
struct Bias {
    positive: f64,
    negative: f64,
    input: f64,
    gmin: f64,
}

impl Bias {
    fn state(
        self,
        gate: &BoundGate<'_>,
    ) -> Result<model_normalize_ngspice::qspice::builtin_device::GateState> {
        gate.settled_state(
            self.positive,
            self.negative,
            [self.input, f64::NAN, f64::NAN, f64::NAN, f64::NAN],
            false,
        )
    }
}

fn ac_currents(
    gate: &BoundGate<'_>,
    bias: Bias,
    frequency: f64,
    column: usize,
) -> Result<[[f64; 2]; 4]> {
    let state = bias.state(gate)?;
    let omega = std::f64::consts::TAU * frequency;
    let mut currents = [[0.; 2]; 4];
    for (output, state) in [(2, state), (3, state.complement())] {
        let network = gate.output.settled(state, bias.gmin)?;
        for (rail, conductance, capacitance) in [
            (0, network.upper, gate.output.cap_positive),
            (1, network.lower, gate.output.cap_negative),
        ] {
            let drop = f64::from(rail == column) - f64::from(output == column);
            let branch = [
                capacitance.mul_add(bias.gmin, conductance) * drop,
                omega * capacitance * drop,
            ];
            for (component, value) in branch.into_iter().enumerate() {
                currents[rail][component] -= value;
                currents[output][component] += value;
            }
        }
    }
    Ok(currents)
}

#[test]
fn independent_ac_basis_observes_each_rail_and_complement() -> Result<()> {
    let mut count = 0;
    for line in include_str!("../fixtures/qspice_logic/gate_ac.psv")
        .lines()
        .skip(1)
    {
        let row = line.split('|').collect::<Vec<_>>();
        let [
            _,
            attributes,
            dd,
            ss,
            gmin,
            column,
            frequency,
            expected @ ..,
        ] = row.as_slice()
        else {
            bail!("invalid AC witness");
        };
        assert_eq!(expected.len(), 8);
        let dd = number(dd)?;
        let bias = Bias {
            positive: dd,
            negative: number(ss)?,
            input: dd,
            gmin: number(gmin)?,
        };
        let column = ["dd", "ss", "out", "bar"]
            .iter()
            .position(|value| value == column)
            .context("AC excitation column")?;
        with_gate(attributes, |gate| {
            let actual = ac_currents(&gate, bias, number(frequency)?, column)?;
            for (actual, expected) in actual.into_iter().flatten().zip(expected) {
                compare(actual, number(expected)?, 2e-14, 1e-18, line);
            }
            Ok(())
        })?;
        count += 1;
    }
    assert_eq!(count, 64);
    Ok(())
}

#[test]
fn rail_thermal_noise_matches_loaded_native_spectra() -> Result<()> {
    let mut count = 0;
    let mut input_referred = 0;
    for line in include_str!("../fixtures/qspice_logic/gate_noise.psv")
        .lines()
        .skip(1)
    {
        let row = line.split('|').collect::<Vec<_>>();
        let [
            _,
            attributes,
            dd,
            ss,
            input,
            load,
            temp,
            gmin,
            frequency,
            output_psd,
            input_psd,
        ] = row.as_slice()
        else {
            bail!("invalid noise witness");
        };
        let bias = Bias {
            positive: number(dd)?,
            negative: number(ss)?,
            input: number(input)?,
            gmin: number(gmin)?,
        };
        with_gate(attributes, |gate| {
            let network = gate.output.settled(bias.state(&gate)?, bias.gmin)?;
            let [upper, lower] = network.thermal_noise()?;
            let load = number(load)?.recip();
            let cp = gate.output.cap_positive;
            let cn = gate.output.cap_negative;
            let omega = std::f64::consts::TAU * number(frequency)?;
            let real = (cp + cn).mul_add(bias.gmin, upper + lower + load);
            let total = real.mul_add(real, (omega * (cp + cn)).powi(2));
            let kelvin = number(temp)? + 273.15;
            let current_psd = 4. * 1.380_649e-23 * kelvin * (upper + lower + load);
            compare(current_psd / total, number(output_psd)?, 2e-14, 0., line);
            let upper_real = cp.mul_add(bias.gmin, upper);
            let excitation = upper_real.mul_add(upper_real, (omega * cp).powi(2));
            // Input-referred noise has no finite physical value at exactly
            // zero transfer. The reference reports a finite sentinel there;
            // the actual output PSD remains independently qualified.
            if excitation != 0. {
                compare(
                    current_psd / excitation,
                    number(input_psd)?,
                    2e-14,
                    0.,
                    line,
                );
                input_referred += 1;
            }
            Ok(())
        })?;
        count += 1;
    }
    assert_eq!(count, 84);
    assert_eq!(input_referred, 70);
    Ok(())
}
