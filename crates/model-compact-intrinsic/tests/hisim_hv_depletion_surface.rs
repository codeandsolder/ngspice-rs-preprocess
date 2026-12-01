use model_compact_intrinsic::{
    HiSimHvDepletionEndpointPoint, HiSimHvDepletionSurfaceInputs, HiSimHvDepletionSurfacePoint,
    HiSimHvIntrinsicScalar, ModelError, evaluate_hisim_hv_depletion_endpoint,
    evaluate_hisim_hv_depletion_surface,
};
type TestResult = Result<(), Box<dyn std::error::Error>>;
type Jet = HiSimHvIntrinsicScalar;
fn inputs(row: &[f64; 8], offset: [f64; 4], fermi: f64) -> HiSimHvDepletionSurfaceInputs {
    let state = |value: f64, gradient: [f64; 4]| Jet {
        value: value + gradient.iter().zip(offset).map(|(g, x)| g * x).sum::<f64>(),
        gradient,
    };
    HiSimHvDepletionSurfaceInputs {
        effective_gate: state(row[0], [1., 0.07, -0.05, 0.0002]),
        confined_body: state(row[1], [0., 0.01, 0.94, -0.0001]),
        quasi_fermi: state(
            fermi,
            if fermi == 0. {
                [0.; 4]
            } else {
                [0.03, 0.8, -0.01, 0.0001]
            },
        ),
        inverse_thermal_voltage: state(row[2], [0., 0., 0., -0.1]),
        oxide_capacitance: state(row[3], [0.00001, 0.00002, 0.00003, -0.000_001]),
        intrinsic_carrier_density: state(row[6], [0., 0., 0., row[6] * 0.03]),
        depletion_doping: row[4],
        substrate_doping: row[5],
        layer_thickness_m: row[7],
    }
}
fn evaluate(row: &[f64; 8], offset: [f64; 4]) -> Result<HiSimHvDepletionSurfacePoint, ModelError> {
    evaluate_hisim_hv_depletion_surface(&inputs(row, offset, 0.))
}
const fn outputs(p: &HiSimHvDepletionSurfacePoint) -> [Jet; 6] {
    [
        p.surface,
        p.buried,
        p.junction,
        p.surface_charge_density,
        p.buried_charge_density,
        p.substrate_charge_density,
    ]
}
#[test]
fn native_depletion_surface() -> TestResult {
    let mut failures = [0; 6];
    let mut errors = 0;
    let mut count = 0;
    for (index, line) in include_str!("fixtures/hisim-hv-depletion-surface-ngspice47.txt")
        .lines()
        .enumerate()
    {
        if line.starts_with('#') {
            continue;
        }
        let row: Vec<f64> = line
            .split_whitespace()
            .map(str::parse)
            .collect::<Result<_, _>>()?;
        let inputs: [f64; 8] = row[..8].try_into()?;
        count += 1;
        let p = match evaluate(&inputs, [0.; 4]) {
            Ok(p) => p,
            Err(e) => {
                errors += 1;
                if errors <= 20 {
                    eprintln!("row {index}: {e}: {inputs:?}");
                }
                continue;
            }
        };
        for (i, p) in outputs(&p).into_iter().enumerate() {
            let expected = row[9 + i];
            let tol = 2e-8f64.mul_add(
                expected.abs().max(p.value.abs()),
                if i < 3 { 2e-10 } else { 2e-12 },
            );
            if (p.value - expected).abs() > tol {
                failures[i] += 1;
                if failures[i] <= 15 {
                    eprintln!(
                        "row {index} field {i} native {expected:e} Rust {:e} inputs {inputs:?}",
                        p.value
                    );
                }
            }
        }
    }
    assert_eq!(count, 3238);
    assert_eq!(errors, 0);
    assert_eq!(failures, [0; 6]);
    Ok(())
}
#[test]
fn independent_depletion_surface_jacobian() -> TestResult {
    for gate in [-6., -2., -0.4, 0.3, 1.5, 5.] {
        for thickness in [1e-7, 2e-7, 5e-7] {
            for body in [-0.2, -1.2] {
                let row = [gate, body, 38., 0.003, 1e23, 5e22, 1e16, thickness];
                let p = outputs(&evaluate(&row, [0.; 4])?);
                for axis in 0..4 {
                    let step = if axis == 3 { 1e-3 } else { 1e-5 };
                    let ev = |n: f64| {
                        let mut offset = [0.; 4];
                        offset[axis] = n * step;
                        evaluate(&row, offset).map(|p| outputs(&p))
                    };
                    let minus_two = ev(-2.)?;
                    let minus_one = ev(-1.)?;
                    let plus_one = ev(1.)?;
                    let plus_two = ev(2.)?;
                    for i in 0..6 {
                        let fd = 8.0f64.mul_add(
                            plus_one[i].value - minus_one[i].value,
                            minus_two[i].value - plus_two[i].value,
                        ) / (12. * step);
                        let exact = p[i].gradient[axis];
                        let budget = 2e-5f64.mul_add(
                            fd.abs().max(exact.abs()),
                            64. * f64::EPSILON * p[i].value.abs() / step,
                        ) + if i < 3 { 1e-8 } else { 1e-10 };
                        assert!(
                            (fd - exact).abs() <= budget,
                            "gate {gate} body {body} thickness {thickness:e} axis {axis} output {i}: FD {fd:e}, AD {exact:e}"
                        );
                    }
                }
            }
        }
    }
    Ok(())
}

const fn endpoint_outputs(p: &HiSimHvDepletionEndpointPoint) -> [Jet; 13] {
    let [
        surface_potential,
        buried_potential,
        junction_potential,
        surface_charge_density,
        buried_charge_density,
        substrate_charge_density,
    ] = outputs(&p.surface);
    [
        surface_potential,
        buried_potential,
        junction_potential,
        surface_charge_density,
        buried_charge_density,
        substrate_charge_density,
        p.accumulation_charge,
        p.substrate_inversion,
        p.surface_depletion,
        p.residual_carrier,
        p.back_carrier,
        p.transport_carrier,
        p.smoothing_charge,
    ]
}
fn transport_tolerance(
    index: usize,
    actual: f64,
    expected: f64,
    precise: f64,
    parameters: &[f64; 8],
    mut tolerance: f64,
) -> f64 {
    let precise_tolerance = 2e-8f64.mul_add(precise.abs().max(actual.abs()), 2e-12);
    assert!(
        (actual - precise).abs() <= precise_tolerance,
        "row {index}: extended precision transport {precise:e}, Rust {actual:e}"
    );
    // Native computes exp(chi)-1-chi directly. Near zero, cancellation
    // loses the quadratic remainder. Bound the error in the squared sheet
    // charge and convert it to charge error by the difference of squares.
    let poisson_squared = 2. * 1.034_943e-10 * 1.602_191_8e-19 * parameters[4] / parameters[2];
    let squared_roundoff = 2. * f64::EPSILON * poisson_squared;
    if expected.is_nan() {
        assert!(
            precise * precise <= squared_roundoff,
            "row {index}: native nonfinite transport outside roundoff regime"
        );
    } else if precise.abs() < 1e-3 * poisson_squared.sqrt() {
        let sum = expected.abs() + precise.abs();
        tolerance += if sum > squared_roundoff.sqrt() {
            squared_roundoff / sum
        } else {
            squared_roundoff.sqrt()
        };
    }
    tolerance
}

#[test]
fn native_depletion_endpoint() -> TestResult {
    let mut failures = [0; 13];
    let mut errors = 0;
    let mut count = 0;
    let mut max_error = [0_f64; 13];
    for (index, line) in include_str!("fixtures/hisim-hv-depletion-endpoint-ngspice47.txt")
        .lines()
        .enumerate()
    {
        if line.starts_with('#') {
            continue;
        }
        let row: Vec<f64> = line
            .split_whitespace()
            .map(str::parse)
            .collect::<Result<_, _>>()?;
        let parameters: [f64; 8] = row[..8].try_into()?;
        count += 1;
        let p = match evaluate_hisim_hv_depletion_endpoint(&inputs(&parameters, [0.; 4], 0.)) {
            Ok(p) => p,
            Err(e) => {
                errors += 1;
                if errors <= 20 {
                    eprintln!("row {index}: {e}: {parameters:?}");
                }
                continue;
            }
        };
        for (i, p) in endpoint_outputs(&p).into_iter().enumerate() {
            let expected = row[9 + i];
            let mut tol = 2e-8f64.mul_add(
                expected.abs().max(p.value.abs()),
                if i < 3 { 2e-10 } else { 2e-12 },
            );
            if i == 11 {
                let precise = row[22];
                tol = transport_tolerance(index, p.value, expected, precise, &parameters, tol);
            }
            let error = (p.value - expected).abs();
            if error > tol {
                failures[i] += 1;
                if failures[i] <= 5 || error > max_error[i] {
                    eprintln!(
                        "row {index} field {i} native {expected:e} Rust {:e} error {error:e} inputs {parameters:?}",
                        p.value
                    );
                }
                max_error[i] = max_error[i].max(error);
            }
        }
    }
    assert_eq!(count, 3234);
    assert_eq!(errors, 0);
    assert_eq!(failures, [0; 13], "maximum errors {max_error:?}");
    Ok(())
}
#[test]
fn independent_depletion_endpoint_jacobian() -> TestResult {
    for gate in [-6., -2., -0.4, 0.3, 1.5, 5.] {
        for thickness in [1e-7, 2e-7, 5e-7] {
            for body in [-0.2, -1.2] {
                for fermi in [0., 0.4, 2.] {
                    let row = [gate, body, 38., 0.003, 1e23, 5e22, 1e16, thickness];
                    let eval = |offset| {
                        evaluate_hisim_hv_depletion_endpoint(&inputs(&row, offset, fermi))
                            .map(|p| endpoint_outputs(&p))
                    };
                    let p = eval([0.; 4])?;
                    for axis in 0..4 {
                        let step = if axis == 3 { 1e-3 } else { 1e-5 };
                        let ev = |n: f64| {
                            let mut offset = [0.; 4];
                            offset[axis] = n * step;
                            eval(offset)
                        };
                        let minus_two = ev(-2.)?;
                        let minus_one = ev(-1.)?;
                        let plus_one = ev(1.)?;
                        let plus_two = ev(2.)?;
                        for i in 0..13 {
                            let fd = 8.0f64.mul_add(
                                plus_one[i].value - minus_one[i].value,
                                minus_two[i].value - plus_two[i].value,
                            ) / (12. * step);
                            let exact = p[i].gradient[axis];
                            let budget = 2e-5f64.mul_add(
                                fd.abs().max(exact.abs()),
                                64. * f64::EPSILON * p[i].value.abs() / step,
                            ) + if i < 3 { 1e-8 } else { 1e-10 };
                            assert!(
                                (fd - exact).abs() <= budget,
                                "gate {gate} body {body} thickness {thickness:e} fermi {fermi} axis {axis} output {i}: FD {fd:e}, AD {exact:e}"
                            );
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn native_depletion_drain_surface() -> TestResult {
    let mut count = 0;
    let mut errors = 0;
    let mut failures = [0; 6];
    for (index, line) in include_str!("fixtures/hisim-hv-depletion-drain-surface-ngspice47.txt")
        .lines()
        .enumerate()
    {
        if line.starts_with('#') {
            continue;
        }
        let row: Vec<f64> = line
            .split_whitespace()
            .map(str::parse)
            .collect::<Result<_, _>>()?;
        let parameters: [f64; 8] = row[..8].try_into()?;
        count += 1;
        let p = match evaluate_hisim_hv_depletion_surface(&inputs(&parameters, [0.; 4], row[8])) {
            Ok(p) => p,
            Err(e) => {
                errors += 1;
                if errors <= 20 {
                    eprintln!("row {index}: {e}: {:?}", &row[..9]);
                }
                continue;
            }
        };
        for (i, p) in outputs(&p).into_iter().enumerate() {
            let expected = row[10 + i];
            let tol = 2e-8f64.mul_add(
                expected.abs().max(p.value.abs()),
                if i < 3 { 2e-10 } else { 2e-12 },
            );
            if (p.value - expected).abs() > tol {
                failures[i] += 1;
                if failures[i] <= 15 {
                    eprintln!(
                        "row {index} field {i} native {expected:e} Rust {:e} inputs {:?}",
                        p.value,
                        &row[..9]
                    );
                }
            }
        }
    }
    assert_eq!(count, 6895);
    assert_eq!(errors, 0);
    assert_eq!(failures, [0; 6]);
    Ok(())
}

#[test]
fn native_depletion_drain_endpoint() -> TestResult {
    let mut count = 0;
    let mut errors = 0;
    let mut failures = [0; 10];
    let mut maximum = [0_f64; 10];
    for (index, line) in include_str!("fixtures/hisim-hv-depletion-drain-endpoint-ngspice47.txt")
        .lines()
        .enumerate()
    {
        if line.starts_with('#') {
            continue;
        }
        let row: Vec<f64> = line
            .split_whitespace()
            .map(str::parse)
            .collect::<Result<_, _>>()?;
        let parameters: [f64; 8] = row[..8].try_into()?;
        count += 1;
        let endpoint =
            match evaluate_hisim_hv_depletion_endpoint(&inputs(&parameters, [0.; 4], row[8])) {
                Ok(point) => point,
                Err(error) => {
                    errors += 1;
                    if errors <= 15 {
                        eprintln!("row {index}: {error}: {:?}", &row[..9]);
                    }
                    continue;
                }
            };
        let [surface, buried, junction, charge, buried_charge, substrate] =
            outputs(&endpoint.surface);
        let actual = [
            surface,
            buried,
            junction,
            charge,
            buried_charge,
            substrate,
            endpoint.accumulation_charge,
            endpoint.substrate_inversion,
            endpoint.surface_depletion,
            endpoint.transport_carrier,
        ];
        for (i, p) in actual.into_iter().enumerate() {
            let expected = row[10 + i];
            let mut tolerance = 2e-8f64.mul_add(
                expected.abs().max(p.value.abs()),
                if i < 3 { 2e-10 } else { 2e-12 },
            );
            if i == 9 {
                tolerance =
                    transport_tolerance(index, p.value, expected, row[20], &parameters, tolerance);
                if expected.is_nan() {
                    continue;
                }
            }
            let error = (p.value - expected).abs();
            if error > tolerance {
                failures[i] += 1;
                if failures[i] <= 5 || error > maximum[i] {
                    eprintln!(
                        "row {index}, field {i}: native={expected:e}, Rust={:e}, inputs {:?}",
                        p.value,
                        &row[..9]
                    );
                }
                maximum[i] = maximum[i].max(error);
            }
        }
    }
    assert_eq!(count, 6895);
    assert_eq!(errors, 0);
    assert_eq!(failures, [0; 10], "maximum errors {maximum:?}");
    Ok(())
}
