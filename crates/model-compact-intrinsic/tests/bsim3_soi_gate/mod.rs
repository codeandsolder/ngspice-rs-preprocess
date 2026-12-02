//! Native physical gate-depletion and GIDL witnesses.
use super::bsim3_soi_charge_common::{close, fixture};
use model_compact_intrinsic::{
    Bsim3SoiGatePoint, Bsim3SoiPreparedOccurrence, Bsim3SoiSurfaceState, ModelError, ModelVariant,
    MosPolarity,
};
use model_kernel_api::taylor::{
    GuardRecorder, GuardTrace,
    arithmetic::{Scalar, Series},
};

type TestResult = Result<(), Box<dyn std::error::Error>>;

const fn polarity(prepared: &Bsim3SoiPreparedOccurrence) -> f64 {
    match prepared.polarity() {
        MosPolarity::Nmos => 1.0,
        MosPolarity::Pmos => -1.0,
    }
}

// Compare dF/dt to the convolution of the two physical voltage partials
// with their input time derivatives; coefficients are normalized by factorial.
fn check_chain(
    output: &Series,
    partials: [&Series; 2],
    inputs: &[Series; 2],
    scale: f64,
    label: &str,
) {
    for degree in 1..=6_u32 {
        let derivative = (1..=degree)
            .map(|k| {
                f64::from(k)
                    * inputs[1].coefficient(k as usize).mul_add(
                        partials[1].coefficient((degree - k) as usize),
                        inputs[0].coefficient(k as usize)
                            * partials[0].coefficient((degree - k) as usize),
                    )
            })
            .sum::<f64>();
        close(
            output.coefficient(degree as usize) * f64::from(degree),
            derivative,
            scale,
            label,
        );
    }
}

fn check_germ(
    prepared: &Bsim3SoiPreparedOccurrence,
    voltage: [f64; 2],
    direction: f64,
    point: &Bsim3SoiGatePoint,
    surface: Bsim3SoiSurfaceState,
) -> TestResult {
    let inputs = [
        Series::from_coefficients([voltage[0], 0.13, -0.01, 0.02, 0.0, 0.0, 0.0])?,
        Series::from_coefficients([voltage[1], direction, 0.01, 0.02, 0.0, 0.0, 0.0])?,
    ];
    let mut trace = GuardTrace::default();
    let germ = prepared.evaluate_gate(
        inputs[0],
        inputs[1],
        surface,
        &mut GuardRecorder::new(&mut trace),
    )?;
    let mut sites = std::collections::BTreeSet::new();
    assert!(
        trace
            .records()
            .iter()
            .all(|guard| (17..=22).contains(&guard.site) && sites.insert(guard.site))
    );
    let mode = trace.records().first().ok_or("mode guard")?;
    assert_eq!(mode.site, 17);
    let inverse = polarity(prepared)
        * if voltage[1] == 0.0 {
            direction
        } else {
            voltage[1]
        }
        < 0.0;
    assert_eq!(mode.selected, inverse);
    if inverse {
        assert!((germ.drain_slope + germ.gate_slope).is_zero());
    } else {
        assert!(germ.drain_slope.is_zero());
    }
    close(
        germ.effective_gate.coefficient(0),
        point.effective_gate,
        1.0,
        "Taylor gate value",
    );
    check_chain(
        &germ.effective_gate,
        [&germ.gate_slope, &germ.drain_slope],
        &inputs,
        1.0,
        "gate Taylor chain rule",
    );
    for (index, series) in germ.leakage.iter().enumerate() {
        let actual = &point.leakage[index];
        // At an exact onset the one-sided germ has nonzero slope although
        // the scalar disabled branch has zero slope. Use that local physical
        // derivative as the roundoff scale, not a global current floor.
        let scale = actual
            .current
            .abs()
            .max(actual.gate_slope.abs())
            .max(actual.drain_slope.abs())
            .max(series.gate_slope.coefficient(0).abs())
            .max(series.drain_slope.coefficient(0).abs());
        close(
            series.current.coefficient(0),
            actual.current,
            scale,
            "Taylor GIDL value",
        );
        check_chain(
            &series.current,
            [&series.gate_slope, &series.drain_slope],
            &inputs,
            scale,
            "GIDL Taylor chain rule",
        );
    }
    Ok(())
}

// The native poly voltage is formed by subtracting nearly equal quantities.
// Our shared rationalized law can differ by a few binary64 ulps in that voltage.
// Propagate the observed voltage difference through GIDL, rather than imposing
// a relative error floor on tiny leakage. For the exponential region,
// d(log G)/dV <= d(log I)/dV = G/I; the tail has constant G.
fn compare_leakage(
    point: &Bsim3SoiGatePoint,
    expected: &[(f64, f64, f64); 2],
    native_gate: [f64; 2],
    line: &str,
) {
    let voltage_delta = (point.effective_gate - native_gate[0]).abs();
    let slope_delta = (point.gate_slope - native_gate[1]).abs();
    for (index, &(current, gate_slope, drain_slope)) in expected.iter().enumerate() {
        let actual = &point.leakage[index];
        let field_slope = (gate_slope / native_gate[1])
            .abs()
            .max((actual.gate_slope / point.gate_slope).abs());
        let current_scale = current.abs().max(actual.current.abs());
        let voltage_error = field_slope * voltage_delta;
        let relative_shift = if current_scale == 0.0 {
            0.0
        } else {
            voltage_error / current_scale
        };
        let derivative_error = field_slope * (2.0_f64.mul_add(relative_shift, slope_delta));
        assert!(
            actual.current.is_finite()
                && (actual.current - current).abs()
                    <= 2e-13_f64.mul_add(current_scale, voltage_error),
            "{line}: current {} vs {current}",
            actual.current
        );
        for (observed, reference) in [
            (actual.gate_slope, gate_slope),
            (actual.drain_slope, drain_slope),
        ] {
            assert!(
                observed.is_finite()
                    && (observed - reference).abs()
                        <= 2e-13_f64.mul_add(field_slope, derivative_error),
                "{line}: slope {observed:.17e} vs {reference:.17e}"
            );
        }
    }
}

fn compare(variant: ModelVariant, text: &str) -> TestResult {
    let (prepared, rise, records) = fixture(variant, text)?;
    let surface = if text.contains("# temperature rise Kelvin ") {
        prepared.surface_state_at_temperature(prepared.material.ambient_kelvin + rise)?
    } else {
        prepared.initial_surface_state()
    };
    assert_eq!(records.lines().count(), 51);
    let polarity = polarity(&prepared);
    for line in records.lines() {
        let values: Vec<f64> = line.split('\t').map(str::parse).collect::<Result<_, _>>()?;
        let [
            vgs,
            vds,
            effective,
            gate_slope,
            drain,
            source,
            dg,
            sg,
            local_dd,
            native_phi,
        ]: [f64; 10] = values.try_into().map_err(|_| "gate witness columns")?;
        close(
            surface.potential(),
            native_phi,
            1.0,
            "native frozen surface potential",
        );
        let inverse = polarity * vds < 0.0;
        let drain_slopes = if inverse {
            [-dg, -sg - local_dd]
        } else {
            [local_dd, 0.0]
        };
        let expected = [(drain, dg, drain_slopes[0]), (source, sg, drain_slopes[1])];
        let mut trace = GuardTrace::default();
        let point =
            prepared.evaluate_gate(vgs, vds, surface, &mut GuardRecorder::new(&mut trace))?;
        close(
            point.effective_gate,
            effective,
            vgs.abs().max(vds.abs()).max(1.0),
            line,
        );
        close(point.gate_slope, gate_slope, 1.0, line);
        close(
            point.drain_slope,
            if inverse { -gate_slope } else { 0.0 },
            1.0,
            line,
        );
        if variant == ModelVariant::Bsim3SoiFd {
            assert!(trace.records().iter().all(|guard| guard.site < 19));
        }
        compare_leakage(&point, &expected, [effective, gate_slope], line);
        check_germ(&prepared, [vgs, vds], -0.07, &point, surface)?;
        if vds == 0.0 {
            check_germ(&prepared, [vgs, vds], 0.07, &point, surface)?;
        }
    }
    assert_eq!(
        prepared.evaluate_gate(f64::NAN, 0.0, surface, &mut GuardRecorder::disabled()),
        Err(ModelError::InvalidPhysicalParameter("SOI gate voltage"))
    );
    Ok(())
}

#[test]
fn native_gate_depletion_and_gidl() -> TestResult {
    macro_rules! cases {
        ($($case:literal),+ $(,)?) => {{
            $(
                compare(ModelVariant::Bsim3SoiFd,include_str!(concat!("../fixtures/bsim3-soi-gate/55-",$case,".txt")))?;
                compare(ModelVariant::Bsim3SoiDd,include_str!(concat!("../fixtures/bsim3-soi-gate/56-",$case,".txt")))?;
                compare(ModelVariant::Bsim3SoiPd,include_str!(concat!("../fixtures/bsim3-soi-gate/57-",$case,".txt")))?;
            )+
        }};
    }
    cases!(
        "default",
        "active",
        "cold-p",
        "tail",
        "upper",
        "heated",
        "heated-p",
        "inactive-rise"
    );
    Ok(())
}
