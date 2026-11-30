use model_compact_intrinsic::{
    BoundParameters, ModelVariant, MosPolarity, ParameterScope,
    ParameterValue::{Integer, Real, Text},
    bsim3v32::OccurrenceState,
    bsim3v33::{ModelDefaults, ModelSetup, PreparedInstance},
};

type TestResult = Result<(), Box<dyn std::error::Error>>;

fn prepare(
    version: &str,
    sign: f64,
    temp: f64,
    capmod: i32,
    xpart: f64,
    noimod: i32,
) -> Result<PreparedInstance, Box<dyn std::error::Error>> {
    let model = BoundParameters::bind(
        ModelVariant::Bsim3V32,
        ParameterScope::Model,
        [
            ("version", Text(version.to_owned())),
            ("vth0", Real(sign * 0.6)),
            ("k1", Real(0.5)),
            ("k2", Real(-0.02)),
            ("tox", Real(8e-9)),
            ("capmod", Integer(capmod)),
            ("xpart", Real(xpart)),
            ("noimod", Integer(noimod)),
            ("kf", Real(1e-25)),
            ("af", Real(1.)),
            ("ef", Real(1.)),
            ("alpha0", Real(1e-8)),
            ("beta0", Real(0.1)),
            ("rsh", Real(25.)),
            ("cgso", Real(3e-10)),
            ("cgdo", Real(2e-10)),
            ("cgsl", Real(1e-10)),
            ("cgdl", Real(2e-10)),
            ("cjsw", Real(1e-10)),
            ("cjswg", Real(2e-10)),
        ],
    )?;
    let polarity = if sign > 0. {
        MosPolarity::Nmos
    } else {
        MosPolarity::Pmos
    };
    let defaults = ModelDefaults::prepare_v32(&model, polarity, 300.15)?;
    let mut setup = ModelSetup::new(defaults, temp + 273.15)?;
    let instance = BoundParameters::bind(
        ModelVariant::Bsim3V32,
        ParameterScope::Instance,
        [
            ("l", Real(1e-6)),
            ("w", Real(5e-6)),
            ("ad", Real(2e-12)),
            ("as", Real(3e-12)),
            ("pd", Real(7e-6)),
            ("ps", Real(9e-6)),
            ("nrd", Real(0.)),
            ("nrs", Real(0.)),
            ("m", Real(2.)),
        ],
    )?;
    let state = OccurrenceState::from_bound(instance)?.next_setup(setup.defaults())?;
    Ok(setup.prepare_v32_instance(&state)?)
}

#[test]
fn native_quasi_static_charge_and_ac() -> TestResult {
    let mut count = 0;
    let mut failures = [[0_usize; 2]; 4];
    for row in include_str!("fixtures/bsim3v32-cv.tsv")
        .lines()
        .filter(|row| !row.starts_with('#'))
    {
        let mut fields = row.split_whitespace();
        let version = fields.next().ok_or("version")?;
        let sign: f64 = fields.next().ok_or("sign")?.parse()?;
        let temp: f64 = fields.next().ok_or("temp")?.parse()?;
        let capmod: i32 = fields.next().ok_or("capmod")?.parse()?;
        let xpart: f64 = fields.next().ok_or("xpart")?.parse()?;
        let numbers = fields
            .map(str::parse::<f64>)
            .collect::<Result<Vec<_>, _>>()?;
        let [vds, vgs, vbs, expected @ ..] = numbers.as_slice() else {
            return Err("short CV row".into());
        };
        assert_eq!(expected.len(), 36);
        let prepared = prepare(version, sign, temp, capmod, xpart, 1)?;
        let voltage = [sign * vds, sign * vgs, 0., sign * vbs];
        let point = prepared.terminal_point(voltage, 1e-12)?;
        let storage = point.storage.ok_or("unavailable QS")?;
        for (index, actual) in storage
            .charge
            .into_iter()
            .chain(storage.capacitance.into_iter().flatten())
            .enumerate()
        {
            // CAPMOD=1 has an unsmoothed VdsatCV boundary. In weak inversion
            // at VDS=0 its linear-region width can be only nanovolts; even
            // second-order one-sided differences become roundoff limited.
            // The native analytic drain/source columns are exact on this
            // branch (unlike the omitted body chain rule in other modes).
            let native_linear_column =
                index >= 4 && capmod == 1 && *vds == 0. && index.is_multiple_of(2);
            let reference = if index < 4 || native_linear_column {
                expected[index]
            } else {
                expected[index + 16]
            };
            let relative = if index < 4 || native_linear_column {
                2e-8_f64
            } else {
                3e-6_f64
            };
            let tolerance = relative.mul_add(actual.abs().max(reference.abs()), 1e-22);
            if !actual.is_finite()
                || !reference.is_finite()
                || (actual - reference).abs() > tolerance
            {
                let counter = &mut failures[usize::try_from(capmod)?][usize::from(*vds == 0.)];
                if *counter == 0 {
                    eprintln!(
                        "{version} sign={sign} temp={temp} capmod={capmod} xpart={xpart} vds={vds} vgs={vgs} vbs={vbs} index={index}: {actual:.17e} != {reference:.17e}"
                    );
                }
                *counter += 1;
            }
        }
        count += 1;
    }
    assert_eq!(count, 2304);
    assert_eq!(
        failures, [[0; 2]; 4],
        "CAPMOD rows, nonzero/zero VDS columns"
    );
    Ok(())
}

#[test]
fn native_device_noise() -> TestResult {
    let mut count = 0;
    for row in include_str!("fixtures/bsim3v32-device-noise.tsv")
        .lines()
        .filter(|row| !row.starts_with('#'))
    {
        let mut fields = row.split_whitespace();
        let version = fields.next().ok_or("version")?;
        let sign: f64 = fields.next().ok_or("sign")?.parse()?;
        let temp: f64 = fields.next().ok_or("temp")?.parse()?;
        let capmod: i32 = fields.next().ok_or("capmod")?.parse()?;
        let noimod: i32 = fields.next().ok_or("noimod")?.parse()?;
        let numbers = fields
            .map(str::parse::<f64>)
            .collect::<Result<Vec<_>, _>>()?;
        let [frequency, vds, vgs, vbs, channel, flicker] = numbers.as_slice() else {
            return Err("invalid noise witness".into());
        };
        let prepared = prepare(version, sign, temp, capmod, 0., noimod)?;
        let densities = prepared.noise(
            model_compact_intrinsic::bsim3v33::Bias {
                vds: *vds,
                vgs: *vgs,
                vbs: *vbs,
            },
            1e-12,
        )?;
        let thermal = 4. * 1.380_648_52e-23 * prepared.temperature_k();
        let actual = [
            thermal * densities.channel,
            densities.flicker_numerator
                / (frequency.powf(densities.flicker_exponent)
                    * densities.flicker_factors.into_iter().product::<f64>()),
        ];
        for (index, (actual, expected)) in actual.into_iter().zip([*channel, *flicker]).enumerate()
        {
            let tolerance = 2e-6_f64.mul_add(actual.abs().max(expected.abs()), 1e-35);
            assert!(
                (actual - expected).abs() <= tolerance,
                "{row} noise {index}: {actual:.17e} != {expected:.17e}"
            );
        }
        count += 1;
    }
    assert_eq!(count, 2048);
    Ok(())
}

#[test]
fn physical_taylor_matches_directional_charge_and_current() -> TestResult {
    use model_kernel_api::taylor::{GuardRecorder, arithmetic::Series};
    let rates = [0.2, -0.3, 0.1, 0.15];
    let step = 1e-5;
    for version in ["3.2", "3.2.2", "3.2.3", "3.2.4"] {
        for capmod in 0..=3 {
            for sign in [1., -1.] {
                let prepared = prepare(version, sign, 85., capmod, 0., 1)?;
                for drain in [0.03_f64, 0.8, -0.03, -0.8] {
                    let voltage = [drain, 1.5, 0., drain.min(0.) - 0.3].map(|v| sign * v);
                    let germs = voltage
                        .into_iter()
                        .zip(rates)
                        .map(|(v, rate)| Series::from_coefficients([v, rate, 0.]))
                        .collect::<Result<Vec<_>, _>>()?;
                    let germs: [Series; 4] = germs.try_into().map_err(|_| "terminal germ shape")?;
                    let sample =
                        prepared.terminal_taylor(&germs, 1e-12, &mut GuardRecorder::disabled())?;
                    let storage = sample.storage.ok_or("unavailable Taylor storage")?;
                    let shifted =
                        |offset: f64| std::array::from_fn(|i| rates[i].mul_add(offset, voltage[i]));
                    let low = prepared.terminal_point(shifted(-step), 1e-12)?;
                    let high = prepared.terminal_point(shifted(step), 1e-12)?;
                    let low_storage = low.storage.ok_or("unavailable lower charge")?;
                    let high_storage = high.storage.ok_or("unavailable upper charge")?;
                    for row in 0..4 {
                        for (germ, lower, upper, absolute) in [
                            (
                                sample.current[row],
                                low.current[row],
                                high.current[row],
                                1e-13,
                            ),
                            (
                                storage.charge[row],
                                low_storage.charge[row],
                                high_storage.charge[row],
                                1e-22,
                            ),
                        ] {
                            let expected = (upper - lower) / (2. * step);
                            let actual = germ.coefficient(1);
                            let tolerance =
                                3e-6_f64.mul_add(actual.abs().max(expected.abs()), absolute);
                            assert!(
                                (actual - expected).abs() <= tolerance,
                                "{version} capmod={capmod} sign={sign} drain={drain} row={row}: {actual:.17e} != {expected:.17e}"
                            );
                        }
                    }
                }
            }
        }
    }
    Ok(())
}
