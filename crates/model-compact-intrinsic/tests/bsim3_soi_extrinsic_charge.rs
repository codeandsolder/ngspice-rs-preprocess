//! Native extrinsic bottom-charge values and normalized Taylor derivatives.
use model_compact_intrinsic::{
    Bsim3SoiChargePoint, Bsim3SoiPreparedOccurrence, ModelError, ModelVariant,
    prepare_bsim3_soi_model, prepare_bsim3_soi_occurrence,
};
use model_kernel_api::taylor::{GuardRecorder, GuardTrace, arithmetic::Series};

mod bsim3_soi_common;
use bsim3_soi_common::from_fixture;
type TestResult = Result<(), Box<dyn std::error::Error>>;

fn fixture(
    variant: ModelVariant,
    text: &str,
) -> Result<(Bsim3SoiPreparedOccurrence, &str), Box<dyn std::error::Error>> {
    let (card, records) = text.split_once("---\n").ok_or("separator")?;
    let (header, card) = card.split_once('\n').ok_or("ambient header")?;
    let ambient = header
        .strip_prefix("# ambient Kelvin ")
        .ok_or("ambient")?
        .parse()?;
    let (model, instance) = from_fixture(variant, card)?;
    let source = prepare_bsim3_soi_model(&model, 300.15)?;
    Ok((
        prepare_bsim3_soi_occurrence(&source, &instance, ambient, 4)?,
        records,
    ))
}

fn close(actual: f64, expected: f64, scale: f64, label: &str) {
    assert!(
        actual.is_finite()
            && (actual - expected).abs() <= 2e-13 * scale.max(actual.abs()).max(expected.abs()),
        "{label}: {actual:.17e} vs {expected:.17e} (scale {scale:.17e})"
    );
}

// dQ/dt = C(V) dV/dt, checked coefficientwise through order six.
fn check_chain_rule(point: &Bsim3SoiChargePoint<Series>, voltage: &Series, scale: f64) {
    for degree in 1..=6_u32 {
        let derivative = (1..=degree)
            .map(|k| {
                f64::from(k)
                    * voltage.coefficient(k as usize)
                    * point.capacitance.coefficient((degree - k) as usize)
            })
            .sum::<f64>();
        close(
            point.charge.coefficient(degree as usize) * f64::from(degree),
            derivative,
            scale,
            "Taylor chain rule",
        );
    }
}

fn check_germ(
    prepared: &Bsim3SoiPreparedOccurrence,
    voltage: [f64; 2],
    direction: f64,
    charge_scale: [f64; 2],
    capacitance_scale: [f64; 2],
) -> TestResult {
    let input = [
        Series::from_coefficients([voltage[0], direction, 0.02, -0.01, 0., 0., 0.])?,
        Series::from_coefficients([voltage[1], -direction, -0.03, 0.02, 0., 0., 0.])?,
    ];
    let mut trace = GuardTrace::default();
    let series = prepared
        .junction
        .evaluate_bottom_charge(input, &mut GuardRecorder::new(&mut trace))?;
    let point = prepared
        .junction
        .evaluate_bottom_charge(voltage, &mut GuardRecorder::disabled())?;
    let mut sites = std::collections::BTreeSet::new();
    for guard in trace.records() {
        assert!(guard.site < 6 && sites.insert(guard.site));
        let terminal = usize::from(guard.site / 3);
        assert_eq!(
            guard.surface.coefficient(1).to_bits(),
            input[terminal].coefficient(1).to_bits()
        );
    }
    for index in 0..2 {
        close(
            series[index].charge.coefficient(0),
            point[index].charge,
            charge_scale[index],
            "Taylor charge value",
        );
        close(
            series[index].capacitance.coefficient(0),
            point[index].capacitance,
            capacitance_scale[index],
            "Taylor capacitance value",
        );
        check_chain_rule(&series[index], &input[index], capacitance_scale[index]);
    }
    Ok(())
}

fn compare(variant: ModelVariant, text: &str) -> TestResult {
    let (prepared, records) = fixture(variant, text)?;
    assert_eq!(records.lines().count(), 28);
    let cap_scale = prepared.junction.diffusion_charge.map(|c| {
        c.box_capacitance.abs().max(c.minimum_capacitance.abs()) + c.edge_capacitance.abs()
    });
    for line in records.lines() {
        let columns: Vec<f64> = line.split('\t').map(str::parse).collect::<Result<_, _>>()?;
        let [drain_v, source_v, drain_q, drain_c, source_q, source_c]: [f64; 6] =
            columns.try_into().map_err(|_| "reference columns")?;
        let voltage = [drain_v, source_v];
        let actual = prepared
            .junction
            .evaluate_bottom_charge(voltage, &mut GuardRecorder::disabled())?;
        // Cancellation at a charge zero or a zero minimum capacitance is bounded
        // relative to the physical capacitance and potential scale, not a fixed floor.
        let charge_scale =
            std::array::from_fn(|index| cap_scale[index] * voltage[index].abs().max(1.0));
        for (index, (charge, capacitance)) in [(drain_q, drain_c), (source_q, source_c)]
            .into_iter()
            .enumerate()
        {
            close(actual[index].charge, charge, charge_scale[index], line);
            close(
                actual[index].capacitance,
                capacitance,
                cap_scale[index],
                line,
            );
        }
        for direction in [-0.2, 0.2] {
            check_germ(&prepared, voltage, direction, charge_scale, cap_scale)?;
        }
    }
    Ok(())
}

#[test]
fn native_bottom_charge_and_taylor_germs() -> TestResult {
    let cases = [
        (
            include_str!("fixtures/bsim3-soi-bottom-charge/fd-dd-binned.txt"),
            include_str!("fixtures/bsim3-soi-bottom-charge/57-binned.txt"),
        ),
        (
            include_str!("fixtures/bsim3-soi-bottom-charge/fd-dd-cold_p.txt"),
            include_str!("fixtures/bsim3-soi-bottom-charge/57-cold_p.txt"),
        ),
        (
            include_str!("fixtures/bsim3-soi-bottom-charge/fd-dd-default.txt"),
            include_str!("fixtures/bsim3-soi-bottom-charge/57-default.txt"),
        ),
        (
            include_str!("fixtures/bsim3-soi-bottom-charge/fd-dd-edge-only.txt"),
            include_str!("fixtures/bsim3-soi-bottom-charge/57-edge-only.txt"),
        ),
        (
            include_str!("fixtures/bsim3-soi-bottom-charge/fd-dd-opposite.txt"),
            include_str!("fixtures/bsim3-soi-bottom-charge/57-opposite.txt"),
        ),
        (
            include_str!("fixtures/bsim3-soi-bottom-charge/fd-dd-zero-min.txt"),
            include_str!("fixtures/bsim3-soi-bottom-charge/57-zero-min.txt"),
        ),
    ];
    for (fd_dd, pd) in cases {
        compare(ModelVariant::Bsim3SoiFd, fd_dd)?;
        compare(ModelVariant::Bsim3SoiDd, fd_dd)?;
        compare(ModelVariant::Bsim3SoiPd, pd)?;
    }
    Ok(())
}

#[test]
fn inactive_interpolation_has_no_guards() -> TestResult {
    for (variant, text) in [
        (
            ModelVariant::Bsim3SoiFd,
            include_str!("fixtures/bsim3-soi-bottom-charge/fd-dd-edge-only.txt"),
        ),
        (
            ModelVariant::Bsim3SoiPd,
            include_str!("fixtures/bsim3-soi-bottom-charge/57-zero-min.txt"),
        ),
    ] {
        let (prepared, _) = fixture(variant, text)?;
        let mut trace = GuardTrace::default();
        prepared.junction.evaluate_bottom_charge(
            [Series::from_coefficients([0., 0.2])?; 2],
            &mut GuardRecorder::new(&mut trace),
        )?;
        assert!(trace.records().is_empty());
        assert_eq!(
            prepared
                .junction
                .evaluate_bottom_charge([f64::NAN, 0.], &mut GuardRecorder::disabled()),
            Err(ModelError::InvalidPhysicalParameter(
                "SOI bottom charge voltage"
            ))
        );
    }
    Ok(())
}

fn compare_overlap(variant: ModelVariant, text: &str) -> TestResult {
    let (prepared, records) = fixture(variant, text)?;
    assert_eq!(records.lines().count(), 11);
    for line in records.lines() {
        let values: Vec<f64> = line.split('\t').map(str::parse).collect::<Result<_, _>>()?;
        let [
            drain_v,
            source_v,
            backgate_v,
            drain_q,
            drain_c,
            source_q,
            source_c,
            backgate_q,
            backgate_c,
        ]: [f64; 9] = values.try_into().map_err(|_| "overlap columns")?;
        let voltage = [drain_v, source_v, backgate_v];
        let expected = [
            (drain_q, drain_c),
            (source_q, source_c),
            (backgate_q, backgate_c),
        ];
        let point = prepared.evaluate_overlap_charge(voltage)?;
        let input = [
            Series::from_coefficients([drain_v, 0.2, 0.01, -0.02, 0., 0., 0.])?,
            Series::from_coefficients([source_v, -0.3, -0.02, 0.01, 0., 0., 0.])?,
            Series::from_coefficients([backgate_v, 0.1, 0.02, 0.01, 0., 0., 0.])?,
        ];
        let germ = prepared.evaluate_overlap_charge(input)?;
        for (index, (charge, capacitance)) in expected.into_iter().enumerate() {
            let scale = prepared.transport.overlap_capacitance[index]
                .abs()
                .max(capacitance.abs());
            let charge_scale = scale * voltage[index].abs().max(1.0);
            close(point[index].charge, charge, charge_scale, line);
            close(point[index].capacitance, capacitance, scale, line);
            close(
                germ[index].charge.coefficient(0),
                charge,
                charge_scale,
                "overlap Taylor charge",
            );
            close(
                germ[index].capacitance.coefficient(0),
                capacitance,
                scale,
                "overlap Taylor capacitance",
            );
            check_chain_rule(&germ[index], &input[index], scale);
        }
    }
    assert_eq!(
        prepared.evaluate_overlap_charge([0., f64::INFINITY, 0.]),
        Err(ModelError::InvalidPhysicalParameter("SOI overlap voltage"))
    );
    Ok(())
}

#[test]
fn native_overlap_charge_and_taylor_germs() -> TestResult {
    for (fd_dd, pd) in [
        (
            include_str!("fixtures/bsim3-soi-overlap/fd-dd-binned.txt"),
            include_str!("fixtures/bsim3-soi-overlap/57-binned.txt"),
        ),
        (
            include_str!("fixtures/bsim3-soi-overlap/fd-dd-cold_p.txt"),
            include_str!("fixtures/bsim3-soi-overlap/57-cold_p.txt"),
        ),
        (
            include_str!("fixtures/bsim3-soi-overlap/fd-dd-default.txt"),
            include_str!("fixtures/bsim3-soi-overlap/57-default.txt"),
        ),
    ] {
        compare_overlap(ModelVariant::Bsim3SoiFd, fd_dd)?;
        compare_overlap(ModelVariant::Bsim3SoiDd, fd_dd)?;
        compare_overlap(ModelVariant::Bsim3SoiPd, pd)?;
    }
    Ok(())
}
