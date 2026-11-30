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
    nqsmod: i32,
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
            ("nqsmod", Integer(nqsmod)),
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
        let prepared = prepare(version, sign, temp, capmod, xpart, 1, 0)?;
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
    check_native_noise(0)?;
    check_native_noise(1)
}

fn check_native_noise(nqs: i32) -> TestResult {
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
        let prepared = prepare(version, sign, temp, capmod, 0., noimod, nqs)?;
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
                let prepared = prepare(version, sign, 85., capmod, 0., 1, 0)?;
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

fn assert_close(actual: f64, expected: f64, relative: f64, absolute: f64, context: &str) {
    let tolerance = relative.mul_add(actual.abs().max(expected.abs()), absolute);
    assert!(
        (actual - expected).abs() <= tolerance,
        "{context}: {actual:.17e} != {expected:.17e}"
    );
}

#[derive(Clone, Copy)]
struct NqsCase<'a> {
    version: &'a str,
    sign: f64,
    temp: f64,
    capmod: i32,
    xpart: f64,
}

impl<'a> NqsCase<'a> {
    fn parse(
        fields: &mut std::str::SplitWhitespace<'a>,
    ) -> Result<Self, Box<dyn std::error::Error>> {
        Ok(Self {
            version: fields.next().ok_or("version")?,
            sign: fields.next().ok_or("sign")?.parse()?,
            temp: fields.next().ok_or("temp")?.parse()?,
            capmod: fields.next().ok_or("capmod")?.parse()?,
            xpart: fields.next().ok_or("xpart")?.parse()?,
        })
    }

    fn prepare(self) -> Result<PreparedInstance, Box<dyn std::error::Error>> {
        prepare(
            self.version,
            self.sign,
            self.temp,
            self.capmod,
            self.xpart,
            1,
            1,
        )
    }
}

#[derive(Clone, Copy)]
struct NativeRelaxation {
    rate: f64,
    partition: f64,
    signal: f64,
}

fn fixture_rows(fixture: &str) -> impl Iterator<Item = &str> {
    fixture.lines().filter(|row| !row.starts_with('#'))
}

fn native_relaxation_reference<'a>(
    rows: impl Iterator<Item = &'a str>,
) -> Result<std::collections::BTreeMap<Vec<&'a str>, NativeRelaxation>, Box<dyn std::error::Error>>
{
    let mut reference = std::collections::BTreeMap::<Vec<&str>, NativeRelaxation>::new();
    for row in rows {
        let mut fields = row.split_whitespace();
        let key = fields.by_ref().take(8).collect::<Vec<_>>();
        let _column = fields.next().ok_or("column")?;
        let frequency: f64 = fields.next().ok_or("frequency")?.parse()?;
        let values = fields
            .map(str::parse::<f64>)
            .collect::<Result<Vec<_>, _>>()?;
        let signal = values[8].abs();
        // Prefer high-frequency, well-conditioned native charge-node
        // response; real gate relaxation has no conductive baseline.
        if signal > 1e-20 && reference.get(&key).is_none_or(|old| signal > old.signal) {
            let omega = std::f64::consts::TAU * frequency;
            let rate = omega * values[9] / values[8];
            let gate_relaxation = values[12] - values[2];
            if gate_relaxation.abs() > 1e-18 {
                reference.insert(
                    key,
                    NativeRelaxation {
                        rate,
                        partition: (values[0] - values[10]) / gate_relaxation,
                        signal,
                    },
                );
            }
        }
    }
    Ok(reference)
}

type NativeDerivatives = std::collections::BTreeMap<Vec<&'static str>, [f64; 5]>;

fn native_charge_derivatives() -> Result<NativeDerivatives, Box<dyn std::error::Error>> {
    let derivatives = fixture_rows(include_str!("fixtures/bsim3v32-nqs-derivatives.tsv"))
        .map(|row| {
            let mut fields = row.split_whitespace();
            let key = fields.by_ref().take(9).collect::<Vec<_>>();
            let data = fields
                .map(str::parse::<f64>)
                .collect::<Result<Vec<_>, _>>()?;
            Ok((
                key,
                <[f64; 5]>::try_from(data).map_err(|_| "derivative shape")?,
            ))
        })
        .collect::<Result<std::collections::BTreeMap<_, _>, Box<dyn std::error::Error>>>()?;
    assert_eq!(derivatives.len(), 3072);
    Ok(derivatives)
}

fn check_nqs_derivatives(
    point: &model_compact_intrinsic::bsim3v33::NqsPoint,
    reference: &[f64; 5],
    column: usize,
    row: &str,
) {
    assert_close(
        -point.capacitance[4][column],
        reference[0],
        3e-6,
        1e-22,
        row,
    );
    for (terminal, expected) in reference[1..].iter().enumerate() {
        assert_close(
            point.capacitance[terminal][column],
            *expected,
            3e-6,
            1e-22,
            row,
        );
    }
}

#[test]
fn native_nqs_ac() -> TestResult {
    use model_compact_intrinsic::bsim3v33::NQS_STATE_SCALE;
    let rows = include_str!("fixtures/bsim3v32-nqs-ac.tsv");
    let relaxation = native_relaxation_reference(fixture_rows(rows))?;
    let derivatives = native_charge_derivatives()?;
    let mut count = 0;
    for row in fixture_rows(rows) {
        let mut fields = row.split_whitespace();
        let case = NqsCase::parse(&mut fields)?;
        let vds: f64 = fields.next().ok_or("vds")?.parse()?;
        let vgs: f64 = fields.next().ok_or("vgs")?.parse()?;
        let vbs: f64 = fields.next().ok_or("vbs")?.parse()?;
        let column: usize = fields.next().ok_or("column")?.parse()?;
        let frequency: f64 = fields.next().ok_or("frequency")?.parse()?;
        let numbers = fields
            .map(str::parse::<f64>)
            .collect::<Result<Vec<_>, _>>()?;
        assert_eq!(numbers.len(), 18);
        let prepared = case.prepare()?;
        let voltage = [vds, vgs, 0., vbs].map(|v| case.sign * v);
        let omega = std::f64::consts::TAU * frequency;
        let point = prepared.nqs_point(voltage, 0., 1e-12)?;
        let rate = point.conductance[4][4] / point.capacitance[4][4];
        let key = row.split_whitespace().take(9).collect::<Vec<_>>();
        let reference = derivatives
            .get(&key)
            .ok_or("missing independent charge derivative")?;
        check_nqs_derivatives(&point, reference, column, row);
        let response = prepared.ac_admittance(voltage, omega, 1e-12)?;
        if let Some(native) = relaxation.get(&key[..8]) {
            assert_close(rate, native.rate, 1e-6, 1e-6, row);
            let actual_partition = point.conductance[0][4] / point.conductance[4][4];
            assert_close(actual_partition, native.partition, 1e-6, 1e-7, row);
            // Reconstruct the physical charge-node response from the
            // independently differentiated native charge, not the native
            // historical analytic gradient (which can omit chain rules).
            let x = omega / native.rate;
            let gradient = reference[0] / (prepared.setup().multiplier * NQS_STATE_SCALE);
            let denom = x.mul_add(x, 1.);
            let state = [gradient * x * x / denom, gradient * x / denom];
            let factors = [native.partition, -1., 1. - native.partition, 0.];
            let conductance = prepared.setup().multiplier * NQS_STATE_SCALE * native.rate;
            for (terminal, factor) in factors.into_iter().enumerate() {
                let gain = factor * conductance;
                let real = gain.mul_add(state[0], numbers[10 + 2 * terminal]);
                let imaginary = gain.mul_add(state[1], omega * reference[1 + terminal]);
                assert_close(response.real[terminal][column], real, 3e-6, 1e-11, row);
                assert_close(
                    response.imaginary[terminal][column],
                    imaginary,
                    3e-6,
                    1e-11,
                    row,
                );
                // Also verify that the native raw stamp is the measured
                // charge-node response plus the native extrinsic matrix.
                assert_close(
                    gain.mul_add(numbers[8], numbers[10 + 2 * terminal]),
                    numbers[2 * terminal],
                    3e-6,
                    1e-11,
                    row,
                );
                assert_close(
                    gain.mul_add(numbers[9], omega * reference[1 + terminal]),
                    numbers[2 * terminal + 1],
                    3e-6,
                    1e-11,
                    row,
                );
            }
        } else {
            // No measurable native mobile-charge response: the device is
            // purely instantaneous on this bias branch.
            assert_close(reference[0], 0., 0., 1e-22, row);
            for terminal in 0..4 {
                assert_close(
                    response.real[terminal][column],
                    numbers[2 * terminal],
                    1e-6,
                    1e-11,
                    row,
                );
                assert_close(
                    response.imaginary[terminal][column],
                    numbers[2 * terminal + 1],
                    1e-6,
                    1e-11,
                    row,
                );
            }
        }
        count += 1;
    }
    assert_eq!(count, 9216);
    Ok(())
}

#[derive(Clone, Copy)]
struct NqsRampPoint<'a> {
    case: NqsCase<'a>,
    time: f64,
    voltage: [f64; 4],
    rates: [f64; 4],
    deficit: f64,
    supply: [f64; 4],
}

impl<'a> NqsRampPoint<'a> {
    fn parse(row: &'a str) -> Result<Self, Box<dyn std::error::Error>> {
        let mut fields = row.split_whitespace();
        let case = NqsCase::parse(&mut fields)?;
        let _direction = fields.next().ok_or("direction")?;
        let values = fields
            .map(str::parse::<f64>)
            .collect::<Result<Vec<_>, _>>()?;
        let [time, d, g, s, b, dd, dg, ds, db, deficit, id, ig, is, ib] = values.as_slice() else {
            return Err("invalid NQS ramp row".into());
        };
        Ok(Self {
            case,
            time: *time,
            voltage: [*d, *g, *s, *b],
            rates: [*dd, *dg, *ds, *db],
            deficit: *deficit,
            supply: [*id, *ig, *is, *ib],
        })
    }

    fn voltage_at(self, time: f64) -> [f64; 4] {
        std::array::from_fn(|i| self.rates[i].mul_add(time - self.time, self.voltage[i]))
    }

    fn check(self, prepared: &PreparedInstance, state: f64, context: &str) -> TestResult {
        assert_close(state, self.deficit, 4e-4, 2e-10, context);
        let point = prepared.nqs_point(self.voltage, state, 1e-12)?;
        for (row, reference) in self.supply.into_iter().enumerate() {
            let current = point.capacitance[row][..4]
                .iter()
                .zip(self.rates)
                .fold(point.current[row], |sum, (cap, rate)| {
                    cap.mul_add(rate, sum)
                });
            assert_close(current, -reference, 4e-4, 2e-9, context);
        }
        Ok(())
    }
}

#[test]
fn native_nqs_transient() -> TestResult {
    let rows = include_str!("fixtures/bsim3v32-nqs-transient.tsv")
        .lines()
        .filter(|row| !row.starts_with('#'))
        .collect::<Vec<_>>();
    assert_eq!(rows.len(), 2688);
    for ramp in rows.as_chunks::<7>().0 {
        let initial = NqsRampPoint::parse(ramp[0])?;
        let physical = initial.case.prepare()?;
        let mut time = 0.;
        let mut state = 0.;
        let first = physical.nqs_point(initial.voltage_at(0.), 0., 1e-12)?;
        let mut previous_q = first.charge[4];
        let mut previous_f = first.current[4];
        for row in ramp {
            let witness = NqsRampPoint::parse(row)?;
            loop {
                if time >= witness.time {
                    break;
                }
                let next = (time + 0.25e-12_f64).min(witness.time);
                if next <= time {
                    return Err("unrepresentable transient reference step".into());
                }
                let half_step = (next - time) * 0.5;
                let point = physical.nqs_point(initial.voltage_at(next), 0., 1e-12)?;
                let conductance = point.conductance[4][4];
                let capacitance = point.capacitance[4][4];
                state = half_step.mul_add(-previous_f, previous_q - point.charge[4])
                    / half_step.mul_add(conductance, capacitance);
                previous_q = capacitance.mul_add(state, point.charge[4]);
                previous_f = conductance * state;
                time = next;
            }
            witness.check(&physical, state, row)?;
        }
    }
    Ok(())
}
