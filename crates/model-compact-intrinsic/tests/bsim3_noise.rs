use model_compact_intrinsic::{
    Bsim3Revision,
    bsim3_noise::{NoiseParameters, NoisePoint},
    bsim3v32::Revision,
};

type TestResult = Result<(), Box<dyn std::error::Error>>;

const PARAMETERS: NoiseParameters = NoiseParameters {
    revision: Bsim3Revision::V32(Revision::V320),
    mode: 1,
    multiplier: 2.,
    oxide_capacitance: 0.004,
    effective_length: 0.9e-6,
    effective_width: 5e-6,
    noise_length_offset: 0.,
    trap_density: [1e20, 5e4, -1.4e-12],
    flicker_coefficient: 2e-25,
    current_exponent: 1.2,
    frequency_exponent: 0.9,
    field_em: 4.1e7,
    characteristic_length: 1e-7,
    saturation_velocity: 8e4,
    temperature_k: 330.,
    drain_conductance: 0.02,
    source_conductance: 0.03,
};
const POINT: NoisePoint = NoisePoint {
    drain_current: 3e-5,
    transconductances: [1e-4, 2e-6, 1e-5],
    mobility: 0.05,
    inversion_charge: -2e-15,
    channel_resistance: 2000.,
    gate_voltage: 0.5,
    threshold: 0.6,
    drain_voltage: 0.03,
    signed_drain_voltage: 0.03,
    saturation_voltage: 0.25,
    effective_overdrive: 0.01,
    effective_drain_voltage: 0.03,
    noise_bulk_factor: 1.15,
    bulk_overdrive_ratio: 1.1,
};

fn close(actual: f64, expected: f64, row: &str) {
    assert!(
        (actual - expected).abs() <= 2e-12 * expected.abs(),
        "{row}: {actual:.17e} != {expected:.17e}"
    );
}

#[test]
fn native_v32_source_laws() -> TestResult {
    let mut count = 0;
    for row in include_str!("fixtures/bsim3v32-noise.tsv")
        .lines()
        .filter(|row| !row.starts_with('#'))
    {
        let fields: Vec<&str> = row.split_whitespace().collect();
        let [
            revision,
            mode,
            gate,
            drain,
            field,
            direction,
            drain_g,
            source_g,
            channel,
            flicker,
            total,
        ] = fields.as_slice()
        else {
            return Err(format!("malformed native noise row: {row}").into());
        };
        let revision = [
            Revision::V320,
            Revision::V322,
            Revision::V323,
            Revision::V324,
        ]
        .get(revision.parse::<usize>()?)
        .copied()
        .ok_or("revision index")?;
        let gate_index = gate.parse::<usize>()?;
        let drain_voltage = *[0.03_f64, 0.3, 1.]
            .get(drain.parse::<usize>()?)
            .ok_or("drain index")?;
        let gate_voltage = *[0.5_f64, 0.7, 1.1].get(gate_index).ok_or("gate index")?;
        let reversed = match *direction {
            "0" => false,
            "1" => true,
            _ => return Err("direction index".into()),
        };
        // Recreate the native direction-selection arithmetic, including rounding at the threshold.
        let gate_voltage = if reversed {
            (gate_voltage - drain_voltage) + drain_voltage
        } else {
            gate_voltage
        };
        let parameters = NoiseParameters {
            revision: Bsim3Revision::V32(revision),
            mode: mode.parse()?,
            field_em: *[-1e6, 1e5, 4.1e7]
                .get(field.parse::<usize>()?)
                .ok_or("field index")?,
            ..PARAMETERS
        };
        let point = NoisePoint {
            gate_voltage,
            drain_voltage,
            signed_drain_voltage: if reversed {
                -drain_voltage
            } else {
                drain_voltage
            },
            effective_overdrive: *[0.01, 0.12, 0.5].get(gate_index).ok_or("overdrive index")?,
            effective_drain_voltage: drain_voltage.min(0.2),
            ..POINT
        };
        let noise = parameters.densities(point)?;
        let flicker_density = noise.flicker_numerator
            / (1234_f64.powf(noise.flicker_exponent)
                * noise.flicker_factors.into_iter().product::<f64>());
        close(noise.drain_conductance, drain_g.parse()?, row);
        close(noise.source_conductance, source_g.parse()?, row);
        close(noise.channel, channel.parse()?, row);
        close(flicker_density, flicker.parse()?, row);
        close(
            noise.drain_conductance + noise.source_conductance + noise.channel + flicker_density,
            total.parse()?,
            row,
        );
        count += 1;
    }
    assert_eq!(count, 864);
    Ok(())
}

#[test]
fn v32_rejects_v33_only_modes() {
    for revision in [
        Revision::V320,
        Revision::V322,
        Revision::V323,
        Revision::V324,
    ] {
        for mode in [0, 5, 6, 7] {
            assert!(
                NoiseParameters {
                    revision: Bsim3Revision::V32(revision),
                    mode,
                    ..PARAMETERS
                }
                .densities(POINT)
                .is_err()
            );
        }
    }
}
