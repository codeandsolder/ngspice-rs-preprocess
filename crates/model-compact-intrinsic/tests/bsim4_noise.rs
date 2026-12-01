use model_compact_intrinsic::{
    Bsim4Bias, Bsim4InstanceDefaults, Bsim4ModelDefaults, Bsim4NoisePartials, Bsim4NoiseSpectrum,
    ParameterValue, PreparedBsim4Intrinsic,
};
use model_kernel_api::taylor::{GuardRecorder, arithmetic::Series};

mod bsim4_fixture;
use bsim4_fixture::{Case, TestResult};

fn field(case: &Case<'_>, name: &str) -> TestResult<f64> {
    case.expected
        .iter()
        .find(|(key, _)| *key == name)
        .map(|(_, value)| *value)
        .ok_or_else(|| format!("missing {name}").into())
}

fn partials(
    prepared: &PreparedBsim4Intrinsic,
    bias: Bsim4Bias<f64>,
) -> TestResult<Bsim4NoisePartials> {
    let reverse = bias.drain < 0.;
    let rates = if reverse {
        [[1., 0., 0.], [-1., -1., -1.], [0., 0., 1.]]
    } else {
        [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]]
    };
    let mut slopes = [0.; 3];
    for (slope, [gate, drain, bulk]) in slopes.iter_mut().zip(rates) {
        let germ = Bsim4Bias {
            gate: Series::from_coefficients([bias.gate, gate])?,
            drain: Series::from_coefficients([bias.drain, drain])?,
            bulk: Series::from_coefficients([bias.bulk, bulk])?,
        };
        *slope = prepared
            .evaluate(germ, &mut GuardRecorder::disabled())?
            .channel
            .drain_current_a
            .coefficient(1);
    }
    Ok(Bsim4NoisePartials {
        gate: slopes[0],
        drain: slopes[1],
        body: slopes[2],
    })
}

#[derive(Clone, Copy)]
struct Transfer {
    real: f64,
    imaginary: f64,
}

impl Transfer {
    fn difference(self, other: Self) -> Self {
        Self {
            real: self.real - other.real,
            imaginary: self.imaginary - other.imaginary,
        }
    }

    fn power(self) -> f64 {
        self.real
            .mul_add(self.real, self.imaginary * self.imaginary)
    }
}

fn transfer(case: &Case<'_>, terminal: char, index: usize) -> TestResult<Transfer> {
    Ok(Transfer {
        real: field(case, &format!("h{terminal}r{index}"))?,
        imaginary: field(case, &format!("h{terminal}i{index}"))?,
    })
}

fn project(spectrum: Bsim4NoiseSpectrum, [gate, drain, source, bulk]: [Transfer; 4]) -> [f64; 6] {
    let ds = drain.difference(source);
    let gd = gate.difference(drain);
    let gs = gate.difference(source);
    let gb = gate.difference(bulk);
    let (active_drain, active_gate) = if spectrum.reverse {
        (source.difference(drain), gd)
    } else {
        (ds, gs)
    };
    let a = spectrum.correlated_drain.sqrt();
    let b = spectrum.correlated_gate.sqrt();
    // Native NevalSrc2: quadrature phase of the gate source relative to drain.
    let coherent = Transfer {
        real: a.mul_add(active_drain.real, -b * active_gate.imaginary),
        imaginary: a.mul_add(active_drain.imaginary, b * active_gate.real),
    };
    [
        ds.power() * spectrum.drain_thermal,
        ds.power() * spectrum.drain_flicker,
        gd.power() * spectrum.gate_drain_shot,
        gs.power() * spectrum.gate_source_shot,
        gb.power() * spectrum.gate_bulk_shot,
        coherent.power(),
    ]
}

fn noise_states(
    case: &Case<'_>,
    prepared: &PreparedBsim4Intrinsic,
    bias: Bsim4Bias<f64>,
    point: &model_compact_intrinsic::Bsim4IntrinsicPoint<f64>,
) -> TestResult<(
    model_compact_intrinsic::Bsim4NoiseState,
    Option<model_compact_intrinsic::Bsim4NoiseState>,
)> {
    let physical = partials(prepared, bias)?;
    let state = prepared.noise().at_bias(point, physical)?;
    let native_state = if case.expected.iter().any(|(name, _)| *name == "native_gm") {
        for (name, actual) in [
            ("dc_gm", physical.gate),
            ("dc_gds", physical.drain),
            ("dc_gmbs", physical.body),
        ] {
            let expected = field(case, name)?;
            let tolerance = 2e-6 * expected.abs().max(actual.abs()).max(1e-20);
            assert!(
                (actual - expected).abs() <= tolerance,
                "{} {name}: {actual:.17e} != {expected:.17e}",
                case.label
            );
        }
        // Native 4.5.0 uses its stored AC derivatives in this
        // empirical noise formula. Compare the formula against
        // those inputs, independently of the physical Jacobian.
        Some(prepared.noise().at_bias(
            point,
            Bsim4NoisePartials {
                gate: field(case, "native_gm")?,
                drain: field(case, "native_gds")?,
                body: field(case, "native_gmbs")?,
            },
        )?)
    } else {
        None
    };
    Ok((state, native_state))
}

fn compare_spectra(
    case: &Case<'_>,
    state: &model_compact_intrinsic::Bsim4NoiseState,
    native_state: Option<&model_compact_intrinsic::Bsim4NoiseState>,
    failures: &mut Vec<String>,
) -> TestResult<usize> {
    let mut comparisons = 0;
    for index in 0..4 {
        let frequency = field(case, &format!("freq{index}"))?;
        let physical_spectrum = state.spectrum(frequency)?;
        let spectrum = native_state
            .as_ref()
            .map_or(Ok(physical_spectrum), |native| native.spectrum(frequency))?;
        if native_state.is_some() {
            // All other powers, including the series correction, are
            // independent of the empirical channel partials.
            assert_eq!(
                physical_spectrum.drain_flicker.to_bits(),
                spectrum.drain_flicker.to_bits()
            );
            assert_eq!(
                physical_spectrum.gate_bulk_shot.to_bits(),
                spectrum.gate_bulk_shot.to_bits()
            );
        }
        let actual = project(
            spectrum,
            [
                transfer(case, 'g', index)?,
                transfer(case, 'd', index)?,
                transfer(case, 's', index)?,
                transfer(case, 'b', index)?,
            ],
        );
        let mut values: Vec<_> = ["id", "1overf", "igd", "igs", "igb", "corl"]
            .into_iter()
            .zip(actual)
            .collect();
        if case.expected.iter().any(|(name, _)| *name == "rd0") {
            let [drain, source] = state.series_conductances([1000., 1000.])?;
            let factor = 4. * 1.380_648_52e-23 * case.temperature;
            values.extend([
                (
                    "rd",
                    drain * factor * field(case, &format!("hdseries{index}"))?,
                ),
                (
                    "rs",
                    source * factor * field(case, &format!("hsseries{index}"))?,
                ),
            ]);
        }
        for (name, value) in values {
            if name == "corl" && case.revision.version() != "4.7.0" {
                assert_eq!(value.to_bits(), 0_f64.to_bits());
                continue;
            }
            let expected = field(case, &format!("{name}{index}"))?;
            let value = value * 2.;
            let tolerance = 2e-6 * expected.abs().max(value.abs()).max(1e-40);
            if (expected - value).abs() > tolerance {
                failures.push(format!("{}/{}/{name}/{index}: {value:.17e} != {expected:.17e}, tolerance {tolerance:.3e}",case.revision.version(),case.label));
            }
            comparisons += 1;
        }
    }
    assert!(state.spectrum(0.).is_err());
    Ok(comparisons)
}

#[test]
fn native_spectral_sources_match_independent_noise_and_ac_transfers() -> TestResult {
    let mut failures = Vec::new();
    let mut comparisons = 0;
    for case in bsim4_fixture::cases(include_str!("fixtures/bsim4/noise.tsv")) {
        let case = case?;
        let [length, width, fingers] = case.geometry.ok_or("missing geometry")?;
        let model = Bsim4ModelDefaults::prepare(case.revision, case.model_inputs.clone(), 300.15)?;
        let occurrence = Bsim4InstanceDefaults::prepare(
            &model,
            [
                ("l", ParameterValue::Real(length)),
                ("w", ParameterValue::Real(width)),
                ("nf", ParameterValue::Real(fingers)),
            ]
            .into_iter()
            .chain(case.instance_inputs.iter().cloned()),
            1.,
        )?;
        let prepared = model.prepare_native_intrinsic(&[occurrence], case.temperature)?;
        let prepared = prepared.first().ok_or("missing prepared device")?;
        let bias = Bsim4Bias {
            gate: field(&case, "vgs")?,
            drain: field(&case, "vds")?,
            bulk: field(&case, "vbs")?,
        };
        let point = prepared.evaluate(bias, &mut GuardRecorder::disabled())?;
        let (state, native_state) = noise_states(&case, prepared, bias, &point)?;
        comparisons += compare_spectra(&case, &state, native_state.as_ref(), &mut failures)?;
    }
    assert!(
        failures.is_empty(),
        "{} noise differences:\n{}",
        failures.len(),
        failures.join("\n")
    );
    assert_eq!(comparisons, 4224);
    Ok(())
}
