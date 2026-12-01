//! Conservative intrinsic terminal equations in physical D/G/S/B order.

use super::{
    Bias, ChargeEvaluation, DcEvaluation, ParameterInstance, Point, PreparedInstance, Result,
};
use model_kernel_api::taylor::{
    GuardRecorder,
    arithmetic::{Lift, Scalar, Series, Tangent},
};

use crate::bsim3_common::terminal::branch;
pub(super) use crate::bsim3_common::terminal::oriented_gradient;
pub use crate::bsim3_common::terminal::{TerminalPoint, TerminalStorage};

pub(super) fn terminal_bias<S: Scalar>([drain, gate, source, bulk]: [S; 4], sign: f64) -> Bias<S> {
    Bias {
        vds: (drain - source).scale(sign),
        vgs: (gate - source).scale(sign),
        vbs: (bulk - source).scale(sign),
    }
}

/// Redistribute channel, substrate and junction currents conservatively in
/// physical terminal order. Both scalar and Taylor evaluation use this map.
pub(super) fn assemble_current<S: Scalar + Lift<P>, P: Scalar>(
    d: &DcEvaluation<S>,
    sign: f64,
    m: P,
    channel_scale: f64,
) -> TerminalPoint<S> {
    let [high, low] = if d.mode >= 0 { [0, 2] } else { [2, 0] };
    let mut result = TerminalPoint {
        current: [S::constant(0.); 4],
        conductance: [[S::constant(0.); 4]; 4],
        storage: None,
    };
    for (end, current, derivative) in [
        (
            low,
            d.ids.scale(channel_scale),
            [d.gds, d.gm, d.gmbs].map(|v| v.scale(channel_scale)),
        ),
        (3, d.isub, [d.gbds, d.gbgs, d.gbbs]),
    ] {
        branch(
            &mut result.current,
            &mut result.conductance,
            high,
            end,
            current.scale_by(m.scale(sign)),
            oriented_gradient([high, low], derivative[0], derivative[1], derivative[2])
                .map(|v| v.scale_by(m)),
        );
    }
    for (terminal, current, conductance) in [(0, d.cbd, d.gbd), (2, d.cbs, d.gbs)] {
        let mut gradient = [S::constant(0.); 4];
        gradient[3] = conductance.scale_by(m);
        gradient[terminal] = -gradient[3];
        branch(
            &mut result.current,
            &mut result.conductance,
            3,
            terminal,
            current.scale_by(m.scale(sign)),
            gradient,
        );
    }
    result
}

impl<P: Scalar, J> PreparedInstance<P, J> {
    /// The five static branch currents from the already evaluated native
    /// DC sample: D->S transport, D->B and S->B substrate, B->D and B->S
    /// junctions. No physics is reevaluated and no Taylor storage is added.
    #[must_use = "these components provide the physical residual incidence"]
    pub fn static_terminal_components<S: Scalar + Lift<P>>(&self, dc: &DcEvaluation<S>) -> [S; 5] {
        let scale = self
            .setup()
            .multiplier
            .scale(f64::from(self.setup().polarity));
        let transport = dc.ids.scale_by(scale);
        let substrate = dc.isub.scale_by(scale);
        [
            if dc.mode >= 0 { transport } else { -transport },
            if dc.mode >= 0 {
                substrate
            } else {
                S::constant(0.)
            },
            if dc.mode < 0 {
                substrate
            } else {
                S::constant(0.)
            },
            dc.cbd.scale_by(scale),
            dc.cbs.scale_by(scale),
        ]
    }
}

impl PreparedInstance {
    /// Assemble the complete intrinsic terminal residual and charge.
    ///
    /// Coordinates are physical volts, not polarity-normalized. Series
    /// resistance branches are external to these four intrinsic terminals.
    ///
    /// # Errors
    /// Nonphysical inputs, unsupported constitutive mode or nonfinite result.
    pub fn terminal_point(&self, voltage: [f64; 4], gmin: f64) -> Result<TerminalPoint> {
        self.terminal_point_observed(voltage, gmin)
            .map(|(terminal, _)| terminal)
    }

    /// Assemble the terminal residual and return the very same native DC and
    /// charge sample (before multiplicity and terminal redistribution).
    ///
    /// # Errors
    /// Nonphysical inputs, unsupported constitutive mode or nonfinite result.
    pub fn terminal_point_observed(
        &self,
        voltage: [f64; 4],
        gmin: f64,
    ) -> Result<(TerminalPoint, Point)> {
        let bias = self.normalized_bias(voltage);
        let point = self.evaluate(bias, gmin)?;
        let result = self.terminal_from_sample(bias, &point)?;
        Ok((result, point))
    }

    pub(super) fn normalized_bias(&self, voltage: [f64; 4]) -> Bias {
        terminal_bias(voltage, f64::from(self.setup().polarity))
    }

    pub(super) fn terminal_from_sample(&self, bias: Bias, point: &Point) -> Result<TerminalPoint> {
        let sign = f64::from(self.setup().polarity);
        let m = self.setup().multiplier;
        let orientation = if point.dc.mode >= 0 { [0, 2] } else { [2, 0] };
        let mut result = self.conductive_terminal(&point.dc, 1.);
        result.storage = point
            .charge
            .as_ref()
            .map(|charge| terminal_storage(charge, bias.vgs - bias.vbs, sign, m, orientation));
        validate_terminal(&result)?;
        Ok(result)
    }

    // ACNQS scales only channel transport, never junction/substrate branches.
    pub(super) fn conductive_terminal(
        &self,
        dc: &DcEvaluation,
        channel_scale: f64,
    ) -> TerminalPoint {
        assemble_current(
            dc,
            f64::from(self.setup().polarity),
            self.setup().multiplier,
            channel_scale,
        )
    }

    /// Evaluate the exact one-sided quasi-static physical terminal germ.
    /// Coefficients are normalized time derivatives. Local Jacobians are
    /// physical voltage derivatives, not the reference Newton stamps.
    /// # Errors
    /// Unavailable storage, nonphysical coordinates or nonfinite result.
    pub fn terminal_taylor(
        &self,
        voltage: &[Series; 4],
        gmin: f64,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<TerminalPoint<Series>> {
        self.charge_mode().require_dynamic()?;
        if self.charge_mode().transient_nqs() {
            return Err(super::Error::Domain(
                "BSIM3 transient NQS requires a deficit coordinate".into(),
            ));
        }
        let sign = f64::from(self.setup().polarity);
        let m = self.setup().multiplier;
        let bias = terminal_bias(*voltage, sign);
        let (dc, junctions) = self.evaluate_dc::<Series, true>(bias, gmin, guards)?;
        let charge = super::charges::ChargeModel {
            model: &self.model,
            setup: &self.setup,
        }
        .evaluate_law::<Series, true>(&dc, bias, junctions, guards)?;
        let orientation = if dc.mode >= 0 { [0, 2] } else { [2, 0] };
        let mut result = assemble_current(&dc, sign, m, 1.);
        result.storage = Some(terminal_storage(
            &charge,
            bias.vgs - bias.vbs,
            sign,
            m,
            orientation,
        ));
        validate_terminal(&result)?;
        Ok(result)
    }
}

fn validate_terminal<S: Scalar>(result: &TerminalPoint<S>) -> Result<()> {
    if result
        .current
        .iter()
        .chain(result.conductance.iter().flatten())
        .any(|x| !x.is_finite())
        || result.storage.as_ref().is_some_and(|storage| {
            storage
                .charge
                .iter()
                .chain(storage.capacitance.iter().flatten())
                .any(|x| !x.is_finite())
        })
    {
        return Err(super::Error::Domain(
            "nonfinite physical terminal residual or Jacobian".into(),
        ));
    }
    Ok(())
}

fn terminal_storage<S: Scalar + Lift<P>, P: Scalar>(
    c: &ChargeEvaluation<S>,
    vgb: S,
    sign: f64,
    m: P,
    [high, low]: [usize; 2],
) -> TerminalStorage<S> {
    let mut result = extrinsic_storage(c, vgb, sign, m);
    for (row, charge) in [(high, c.qdrn), (low, c.qsrc), (3, c.qbulk)] {
        result.charge[row] = charge.mul_add(S::lift(m.scale(sign)), result.charge[row]);
    }
    // The gate is the dependent charge. Keep the two small mobile charges
    // and the independent bulk charge, without subtracting large gate/bulk
    // values to obtain mobile storage.
    result.charge[1] = -(result.charge[0] + result.charge[2] + result.charge[3]);
    let intrinsic = intrinsic_capacitance(c, m, [high, low]);
    for (row, intrinsic_row) in result.capacitance.iter_mut().zip(intrinsic) {
        for (value, derivative) in row.iter_mut().zip(intrinsic_row) {
            *value = *value + derivative;
        }
    }
    result
}

/// Mode-oriented intrinsic derivatives, retaining independent mobile partials.
pub(super) fn intrinsic_capacitance<S: Scalar + Lift<P>, P: Scalar>(
    c: &ChargeEvaluation<S>,
    m: P,
    [high, low]: [usize; 2],
) -> [[S; 4]; 4] {
    let mut matrix = [[S::constant(0.); 4]; 4];
    for (row, gate, drain, bulk) in [
        (high, c.cdgb, c.cddb, c.body_partials[1]),
        (3, c.cbgb, c.cbdb, c.body_partials[2]),
    ] {
        matrix[row] = oriented_gradient(
            [high, low],
            drain.scale_by(m),
            gate.scale_by(m),
            bulk.scale_by(m),
        );
    }
    let [gate, drain, bulk] = c.qsrc_gradient;
    matrix[low] = oriented_gradient(
        [high, low],
        drain.scale_by(m),
        gate.scale_by(m),
        bulk.scale_by(m),
    );
    // Form the dependent gate column entries only after the independent
    // rows have been reference-completed. Separate source-column sums of
    // algebraically equivalent gate and bulk laws lose high-order KCL.
    matrix[1] = std::array::from_fn(|col| -(matrix[0][col] + matrix[2][col] + matrix[3][col]));
    matrix
}

/// Storage of the instantaneous overlap and junction branches alone.
pub(super) fn extrinsic_storage<S: Scalar + Lift<P>, P: Scalar>(
    c: &ChargeEvaluation<S>,
    vgb: S,
    sign: f64,
    m: P,
) -> TerminalStorage<S> {
    let qgb = c.cgbo * vgb;
    let qg = c.qgdo + c.qgso + qgb;
    let qd = -c.qgdo - c.qbd;
    let qb = -qgb + c.qbd + c.qbs;
    let qs = -c.qgso - c.qbs;
    let mut capacitance = [[S::constant(0.); 4]; 4];
    for (a, b, cap) in [
        (1, 0, c.cgdo),
        (1, 2, c.cgso),
        (1, 3, c.cgbo),
        (3, 0, c.capbd),
        (3, 2, c.capbs),
    ] {
        let derivative = cap.scale_by(m);
        capacitance[a][a] = capacitance[a][a] + derivative;
        capacitance[b][b] = capacitance[b][b] + derivative;
        capacitance[a][b] = capacitance[a][b] - derivative;
        capacitance[b][a] = capacitance[b][a] - derivative;
    }
    TerminalStorage {
        charge: [qd, qg, qs, qb].map(|q| q.scale_by(m.scale(sign))),
        capacitance,
    }
}

impl ParameterInstance {
    /// Evaluate a fixed physical D/G/S/B bias with one seeded parameter.
    /// Includes quasi-static storage and ACNQS-only time-domain storage when
    /// requested; transient NQS has a separate independent state coordinate.
    ///
    /// # Errors
    /// Invalid physical germ or unavailable requested storage.
    pub fn terminal_parameter(
        &self,
        voltage: [f64; 4],
        gmin: f64,
        include_charge: bool,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<(TerminalPoint<Tangent>, Point<Tangent>)> {
        if include_charge && self.charge_mode().transient_nqs() {
            return Err(super::Error::Domain(
                "BSIM3 transient NQS requires a deficit coordinate".into(),
            ));
        }
        let sign = f64::from(self.setup().polarity);
        let m = self.setup().multiplier;
        let bias = terminal_bias(voltage.map(Tangent::constant), sign);
        let point = self.parameter_sample(bias, gmin, include_charge, guards)?;
        let orientation = if point.dc.mode >= 0 { [0, 2] } else { [2, 0] };
        let mut result = assemble_current(&point.dc, sign, m, 1.);
        result.storage = point
            .charge
            .as_ref()
            .map(|charge| terminal_storage(charge, bias.vgs - bias.vbs, sign, m, orientation));
        validate_terminal(&result)?;
        Ok((result, point))
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        BoundParameters, ModelVariant, MosPolarity, ParameterScope,
        ParameterValue::{Integer, Real},
        bsim3v33::{ModelDefaults, ModelSetup, SelectedVersion, bind_instance},
    };
    use model_kernel_api::taylor::{GuardRecorder, GuardTrace, arithmetic::Series};

    const ORDER: usize = 12;
    const GMIN: f64 = 1e-12;
    type TestResult = std::result::Result<(), Box<dyn std::error::Error>>;

    fn sample(germ: Series, time: f64) -> f64 {
        (0..=germ.order())
            .rev()
            .fold(0., |sum: f64, n| sum.mul_add(time, germ.coefficient(n)))
    }

    fn germ(base: f64, rate: f64) -> model_kernel_api::Result<Series> {
        let mut coefficients = [0.; ORDER + 1];
        coefficients[..3].copy_from_slice(&[base, rate, -0.05 * rate]);
        Series::from_coefficients(coefficients)
    }

    #[track_caller]
    fn close(actual: f64, expected: f64, scale: f64, relative: f64, context: &str) {
        let tolerance =
            relative * actual.abs().max(expected.abs()) + 128. * f64::EPSILON * scale + 1e-21;
        assert!(
            actual.is_finite() && expected.is_finite() && (actual - expected).abs() <= tolerance,
            "{context}: {actual:.17e} != {expected:.17e}; tolerance {tolerance:.3e}"
        );
    }

    fn scalar_current(instance: &PreparedInstance, voltage: [f64; 4]) -> Result<TerminalPoint> {
        let sign = f64::from(instance.setup().polarity);
        let (dc, _) = instance.evaluate_dc::<f64, false>(
            terminal_bias(voltage, sign),
            GMIN,
            &mut GuardRecorder::disabled(),
        )?;
        Ok(assemble_current(&dc, sign, instance.setup().multiplier, 1.))
    }

    fn physical_storage<S: Scalar>(
        instance: &PreparedInstance,
        voltage: [S; 4],
        trace: &mut GuardTrace,
    ) -> Result<TerminalStorage<S>> {
        let sign = f64::from(instance.setup().polarity);
        let bias = terminal_bias(voltage, sign);
        let mut guards = GuardRecorder::new(trace);
        let (dc, junctions) = instance.evaluate_dc::<S, true>(bias, GMIN, &mut guards)?;
        let charge = super::super::charges::ChargeModel {
            model: &instance.model,
            setup: &instance.setup,
        }
        .evaluate_law::<S, true>(&dc, bias, junctions, &mut guards)?;
        let orientation = if dc.mode >= 0 { [0, 2] } else { [2, 0] };
        Ok(terminal_storage::<S, _>(
            &charge,
            bias.vgs - bias.vbs,
            sign,
            instance.setup().multiplier,
            orientation,
        ))
    }

    #[track_caller]
    fn charge_close(actual: f64, expected: f64, scale: f64, relative: f64, context: &str) {
        let tolerance =
            relative * actual.abs().max(expected.abs()) + 256. * f64::EPSILON * scale + 1e-31;
        assert!(
            actual.is_finite() && expected.is_finite() && (actual - expected).abs() <= tolerance,
            "{context}: {actual:.17e} != {expected:.17e}; tolerance {tolerance:.3e}"
        );
    }

    /// Reconstruct strictly inside the local constitutive branch and the
    /// convergence scale of the retained germ. Near an almost pinched-off
    /// CAPMOD=1 channel, the regularized denominator can set a tiny radius;
    /// evaluating a fixed time past that radius is not a Taylor accuracy test.
    fn local_sample_time(storage: &TerminalStorage<Series>, trace: &GuardTrace) -> f64 {
        let mut time = 0.001_f64;
        for guard in trace.records() {
            let surface = guard.surface;
            if let Some(first) = (0..=ORDER).find(|&n| surface.coefficient(n) != 0.) {
                let leading = surface.coefficient(first).abs();
                for (n, degree) in (first + 1..=ORDER).zip(1_u32..) {
                    let coefficient = surface.coefficient(n).abs();
                    if coefficient > 0. {
                        time = time.min(0.1 * (leading / coefficient).powf(1. / f64::from(degree)));
                    }
                }
            }
        }
        // Bound the highest retained charge/Jacobian terms relative to the
        // physical coefficient-zero scale. This also handles poles which
        // need not be real constitutive guards.
        for values in [&storage.charge[..], &storage.capacitance.concat()[..]] {
            let scale = values
                .iter()
                .map(|x| x.coefficient(0).abs())
                .fold(1e-30, f64::max);
            for value in values {
                for (n, degree) in (ORDER - 2..=ORDER).zip(10_u32..) {
                    let coefficient = value.coefficient(n).abs();
                    if coefficient > 0. {
                        time = time.min((1e-14 * scale / coefficient).powf(1. / f64::from(degree)));
                    }
                }
            }
        }
        time
    }

    #[test]
    fn all_quasi_static_terminal_charge_germs_are_conservative_and_differentiated() -> TestResult {
        let mut checked_partials = 0;
        let mut shortened_samples = 0;
        let mut minimum_sample = 0.001_f64;
        for capmod in 0..=3 {
            for xpart in [0., 0.5, 1.] {
                for polarity in [MosPolarity::Nmos, MosPolarity::Pmos] {
                    let sign: f64 = if polarity == MosPolarity::Nmos {
                        1.
                    } else {
                        -1.
                    };
                    for modified in [false, true] {
                        let source = BoundParameters::bind(
                            ModelVariant::Bsim3V33,
                            ParameterScope::Model,
                            [
                                ("capmod", Integer(capmod)),
                                ("xpart", Real(xpart)),
                                ("cgdl", Real(2e-10)),
                                ("cgsl", Real(3e-10)),
                                ("ckappa", Real(0.7)),
                                ("cgbo", Real(1e-10)),
                                ("cgdo", Real(3e-10)),
                                ("cgso", Real(4e-10)),
                            ]
                            .into_iter()
                            .chain(if modified {
                                vec![
                                    ("noff", Real(1.7)),
                                    ("voffcv", Real(-0.2)),
                                    ("acde", Real(2.5)),
                                    ("moin", Real(8.)),
                                    ("ngate", Real(1e20)),
                                    ("cdscd", Real(0.001)),
                                    ("eta0", Real(0.1)),
                                    ("etab", Real(0.01)),
                                ]
                            } else {
                                vec![]
                            }),
                        )?;
                        let mut setup = ModelSetup::new(
                            ModelDefaults::prepare(
                                &source,
                                polarity,
                                300.15,
                                SelectedVersion::select(None)?,
                            )?,
                            350.,
                        )?;
                        let instance = setup.prepare_instance(&bind_instance([
                            ("l", Real(0.7e-6)),
                            ("w", Real(3e-6)),
                            ("m", Real(3.)),
                            ("ad", Real(1e-12)),
                            ("as", Real(2e-12)),
                            ("pd", Real(3e-6)),
                            ("ps", Real(4e-6)),
                        ])?)?;
                        for (drain, gate, body) in [
                            (-1.6, 1.7, -1.8),
                            (-0.02, 0.3, -0.2),
                            (0., 0.9, -0.2),
                            (0.02, 0.2, -0.1),
                            (0.05, 1.8, 0.1),
                            (0.6, 0.8, -0.5),
                            (1.6, 1.8, -1.8),
                            (3., 3., -0.2),
                            (0.001, 5., -0.2),
                            (0.1, -3., -0.2),
                            (1., -8., -0.2),
                            (0.1, 0.1, 0.),
                        ] {
                            let voltage = [drain, gate, 0., f64::min(drain, 0.) + body]
                                .map(|v| sign.mul_add(v, 0.2));
                            for rates in [
                                [0.04, 0., 0., 0.],
                                [0., 0.04, 0., 0.],
                                [0., 0., 0.04, 0.],
                                [0., 0., 0., 0.04],
                                [0.03, -0.04, 0.01, 0.02],
                            ] {
                                let v = [
                                    germ(voltage[0], rates[0])?,
                                    germ(voltage[1], rates[1])?,
                                    germ(voltage[2], rates[2])?,
                                    germ(voltage[3], rates[3])?,
                                ];
                                let mut trace = GuardTrace::default();
                                let p = physical_storage(&instance, v, &mut trace)?;
                                let context = format!(
                                    "CAPMOD={capmod} XPART={xpart} {polarity:?} modified={modified} v={voltage:?} rates={rates:?}"
                                );
                                for (n, degree) in (1_u32..).take(ORDER).enumerate() {
                                    let terminal_scale = p
                                        .capacitance
                                        .iter()
                                        .flat_map(|row| row.iter().zip(v))
                                        .map(|(derivative, input)| {
                                            (1_u32..=degree)
                                                .rev()
                                                .enumerate()
                                                .map(|(k, factor)| {
                                                    (derivative.coefficient(k)
                                                        * f64::from(factor)
                                                        * input.coefficient(n - k + 1))
                                                    .abs()
                                                })
                                                .sum::<f64>()
                                        })
                                        .sum::<f64>();
                                    for row in 0..4 {
                                        let mut expected = 0.;
                                        let mut scale = terminal_scale;
                                        for (derivative, input) in p.capacitance[row].iter().zip(v)
                                        {
                                            for (k, factor) in (1_u32..=degree).rev().enumerate() {
                                                let term = derivative.coefficient(k)
                                                    * f64::from(factor)
                                                    * input.coefficient(n - k + 1);
                                                expected += term;
                                                scale += term.abs();
                                            }
                                        }
                                        charge_close(
                                            f64::from(degree) * p.charge[row].coefficient(n + 1),
                                            expected,
                                            scale,
                                            2e-9,
                                            &format!(
                                                "charge chain {context} row={row} order={degree}"
                                            ),
                                        );
                                    }
                                }
                                for n in 0..=ORDER {
                                    let rows = p.charge.map(|q| q.coefficient(n));
                                    charge_close(
                                        rows.iter().sum(),
                                        0.,
                                        rows.iter().map(|q| q.abs()).sum(),
                                        0.,
                                        &format!("charge conservation {context} order={n}"),
                                    );
                                    for i in 0..4 {
                                        let row = p.capacitance[i].map(|x| x.coefficient(n));
                                        let column =
                                            p.capacitance.each_ref().map(|r| r[i].coefficient(n));
                                        for values in [row, column] {
                                            charge_close(
                                                values.iter().sum(),
                                                0.,
                                                values.iter().map(|x| x.abs()).sum(),
                                                0.,
                                                &format!(
                                                    "capacitance conservation {context} order={n} i={i} values={values:?}"
                                                ),
                                            );
                                        }
                                    }
                                }
                                let time = local_sample_time(&p, &trace);
                                shortened_samples += usize::from(time < 0.001);
                                minimum_sample = minimum_sample.min(time);
                                assert!(time > 0. && time.is_finite(), "{context}");
                                let volt = v.map(|x| sample(x, time));
                                let scalar = instance
                                    .terminal_point(volt, GMIN)?
                                    .storage
                                    .ok_or("missing scalar charge")?;
                                for row in 0..4 {
                                    charge_close(
                                        sample(p.charge[row], time),
                                        scalar.charge[row],
                                        scalar.charge[row].abs(),
                                        2e-10,
                                        &format!("charge sample {context} row={row}"),
                                    );
                                }
                                for column in 0..4 {
                                    let mut plus = volt;
                                    let mut minus = volt;
                                    let h = 1e-6;
                                    plus[column] += h;
                                    minus[column] -= h;
                                    let mut plus_trace = GuardTrace::default();
                                    let mut minus_trace = GuardTrace::default();
                                    physical_storage(&instance, plus, &mut plus_trace)?;
                                    physical_storage(&instance, minus, &mut minus_trace)?;
                                    let signature = |trace: &GuardTrace| {
                                        trace
                                            .records()
                                            .iter()
                                            .map(|g| (g.site, g.selected))
                                            .collect::<Vec<_>>()
                                    };
                                    if signature(&plus_trace) != signature(&trace)
                                        || signature(&minus_trace) != signature(&trace)
                                    {
                                        continue;
                                    }
                                    let plus = instance
                                        .terminal_point(plus, GMIN)?
                                        .storage
                                        .ok_or("missing scalar charge")?;
                                    let minus = instance
                                        .terminal_point(minus, GMIN)?
                                        .storage
                                        .ok_or("missing scalar charge")?;
                                    for row in 0..4 {
                                        let expected =
                                            (plus.charge[row] - minus.charge[row]) / (2. * h);
                                        // The conserved source charge is formed by subtraction
                                        // of all other terminal charges. Their rounding
                                        // contributes to the finite-difference error.
                                        let scale = plus
                                            .charge
                                            .into_iter()
                                            .chain(minus.charge)
                                            .map(f64::abs)
                                            .sum::<f64>()
                                            / (2. * h);
                                        charge_close(
                                            sample(p.capacitance[row][column], time),
                                            expected,
                                            scale,
                                            3e-5,
                                            &format!("independent C {context} [{row},{column}]"),
                                        );
                                        checked_partials += 1;
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        eprintln!(
            "checked {checked_partials} independent charge partials; {shortened_samples} shortened samples, min {minimum_sample:e}"
        );
        assert!(checked_partials > 30_000);
        Ok(())
    }

    #[test]
    fn physical_dc_terminal_series_follow_native_current_and_independent_local_derivatives()
    -> TestResult {
        let parameters: &[&[(&str, f64)]] = &[
            &[],
            &[
                ("rdsw", 200.),
                ("prwg", 0.8),
                ("prwb", 0.3),
                ("dwg", 1e-8),
                ("dwb", 2e-8),
                ("a1", 0.1),
                ("a2", 0.8),
                ("alpha0", 1e-8),
                ("alpha1", 0.01),
                ("beta0", 0.1),
                ("pdiblcb", 0.8),
                ("pvag", -4.),
                ("pscbe1", 1e6),
                ("pscbe2", 1e-4),
                ("eta0", 0.1),
                ("etab", 0.01),
                ("cdscd", 0.001),
                ("ngate", 1e20),
            ],
            &[
                ("rdsw", 150.),
                ("prwg", -1.),
                ("a1", -0.1),
                ("a2", 0.8),
                ("alpha0", 2e-8),
                ("beta0", 0.05),
                ("pdiblcb", -0.2),
                ("pvag", 0.3),
                ("pscbe1", 1e7),
                ("pscbe2", 1e-4),
                ("eta0", 0.02),
                ("etab", 0.01),
                ("cdscd", 0.001),
            ],
            &[
                ("delta", 0.),
                ("rdsw", 0.),
                ("a1", 0.),
                ("a2", 1.),
                ("alpha0", 1e-8),
                ("beta0", 0.1),
            ],
            &[
                ("delta", 0.),
                ("rdsw", 150.),
                ("a1", 0.05),
                ("a2", 0.9),
                ("alpha0", 1e-8),
                ("beta0", 0.1),
                ("eta0", 0.03),
                ("cdscd", 0.001),
            ],
        ];
        let mut coverage = [[false; 2]; 7];
        let mut checked_partials = 0;
        for (case, params) in parameters.iter().enumerate() {
            for polarity in [MosPolarity::Nmos, MosPolarity::Pmos] {
                let sign = if polarity == MosPolarity::Nmos {
                    1.
                } else {
                    -1.
                };
                for mobmod in 1..=3 {
                    let source = BoundParameters::bind(
                        ModelVariant::Bsim3V33,
                        ParameterScope::Model,
                        params
                            .iter()
                            .map(|&(n, v)| (n, Real(v)))
                            .chain([("mobmod", Integer(mobmod))]),
                    )?;
                    let mut setup = ModelSetup::new(
                        ModelDefaults::prepare(
                            &source,
                            polarity,
                            300.15,
                            SelectedVersion::select(None)?,
                        )?,
                        350.,
                    )?;
                    let instance = setup.prepare_instance(&bind_instance([
                        ("l", Real(0.7e-6)),
                        ("w", Real(3e-6)),
                        ("m", Real(3.)),
                        ("ad", Real(1e-12)),
                        ("as", Real(2e-12)),
                        ("pd", Real(3e-6)),
                        ("ps", Real(4e-6)),
                    ])?)?;
                    for (drain, gate, body) in [
                        (-1.6, 1.7, -1.8),
                        (-0.02, 0.3, -0.2),
                        (0., 0.9, -0.2),
                        (0.02, 0.2, -0.1),
                        (0.05, 1.8, 0.1),
                        (0.6, 0.8, -0.5),
                        (1.6, 1.8, -1.8),
                        (3., 3., -0.2),
                        (0.001, 5., -0.2),
                    ] {
                        let voltage = [drain, gate, 0., f64::min(drain, 0.) + body]
                            .map(|v| sign.mul_add(v, 0.2));
                        for rates in [
                            [0.04, 0., 0., 0.],
                            [0., 0.04, 0., 0.],
                            [0., 0., 0.04, 0.],
                            [0., 0., 0., 0.04],
                            [0.03, -0.04, 0.01, 0.02],
                        ] {
                            let v = [
                                germ(voltage[0], rates[0])?,
                                germ(voltage[1], rates[1])?,
                                germ(voltage[2], rates[2])?,
                                germ(voltage[3], rates[3])?,
                            ];
                            let mut trace = GuardTrace::default();
                            let (dc, _) = instance.evaluate_dc::<Series, true>(
                                terminal_bias(v, sign),
                                GMIN,
                                &mut GuardRecorder::new(&mut trace),
                            )?;
                            let p = assemble_current(&dc, sign, instance.setup().multiplier, 1.);
                            let context = format!(
                                "case={case} {polarity:?} MOBMOD={mobmod} v={voltage:?} rates={rates:?}"
                            );
                            for guard in trace.records() {
                                if (18..=24).contains(&guard.site) {
                                    coverage[usize::from(guard.site - 18)]
                                        [usize::from(guard.selected)] = true;
                                }
                            }
                            for (n, degree) in (1_u32..).take(ORDER).enumerate() {
                                for row in 0..4 {
                                    let mut expected = 0.;
                                    let mut scale = 0.;
                                    for (derivative, input) in p.conductance[row].iter().zip(v) {
                                        for (k, factor) in (1_u32..=degree).rev().enumerate() {
                                            let term = derivative.coefficient(k)
                                                * f64::from(factor)
                                                * input.coefficient(n - k + 1);
                                            expected += term;
                                            scale += term.abs();
                                        }
                                    }
                                    close(
                                        f64::from(degree) * p.current[row].coefficient(n + 1),
                                        expected,
                                        scale,
                                        2e-9,
                                        &format!("chain {context} row={row} order={degree}"),
                                    );
                                }
                            }
                            for n in 0..=ORDER {
                                let rows = p.current.map(|i| i.coefficient(n));
                                close(
                                    rows.iter().sum(),
                                    0.,
                                    rows.iter().map(|x| x.abs()).sum(),
                                    0.,
                                    &format!("KCL {context} order={n}"),
                                );
                                for i in 0..4 {
                                    let row = p.conductance[i].map(|x| x.coefficient(n));
                                    let column =
                                        p.conductance.each_ref().map(|r| r[i].coefficient(n));
                                    for values in [row, column] {
                                        close(
                                            values.iter().sum(),
                                            0.,
                                            values.iter().map(|x| x.abs()).sum(),
                                            0.,
                                            &format!("Jacobian conservation {context} order={n}"),
                                        );
                                    }
                                }
                            }
                            let time = 0.001;
                            let volt = v.map(|x| sample(x, time));
                            let scalar = scalar_current(&instance, volt)?;
                            for row in 0..4 {
                                close(
                                    sample(p.current[row], time),
                                    scalar.current[row],
                                    scalar.current[row].abs(),
                                    2e-10,
                                    &format!("current sample {context} row={row}"),
                                );
                            }
                            // Away from branch boundaries, finite differences of
                            // independently evaluated scalar residuals verify
                            // each local physical partial (not the C stamp).
                            for column in 0..4 {
                                let mut plus = volt;
                                let mut minus = volt;
                                let h = 1e-6;
                                plus[column] += h;
                                minus[column] -= h;
                                let mut plus_trace = GuardTrace::default();
                                let mut minus_trace = GuardTrace::default();
                                instance.evaluate_dc::<f64, true>(
                                    terminal_bias(plus, sign),
                                    GMIN,
                                    &mut GuardRecorder::new(&mut plus_trace),
                                )?;
                                instance.evaluate_dc::<f64, true>(
                                    terminal_bias(minus, sign),
                                    GMIN,
                                    &mut GuardRecorder::new(&mut minus_trace),
                                )?;
                                let signature = |trace: &GuardTrace| {
                                    trace
                                        .records()
                                        .iter()
                                        .map(|guard| (guard.site, guard.selected))
                                        .collect::<Vec<_>>()
                                };
                                if signature(&plus_trace) != signature(&trace)
                                    || signature(&minus_trace) != signature(&trace)
                                {
                                    continue;
                                }
                                let plus = scalar_current(&instance, plus)?;
                                let minus = scalar_current(&instance, minus)?;
                                for row in 0..4 {
                                    let expected =
                                        (plus.current[row] - minus.current[row]) / (2. * h);
                                    let scale = (plus.current[row].abs()
                                        + minus.current[row].abs())
                                        / (2. * h);
                                    close(
                                        sample(p.conductance[row][column], time),
                                        expected,
                                        scale,
                                        3e-5,
                                        &format!("independent G {context} [{row},{column}]"),
                                    );
                                    checked_partials += 1;
                                }
                            }
                        }
                    }
                }
            }
        }
        eprintln!("checked {checked_partials} independent partials");
        assert!(
            checked_partials > 15_000,
            "only {checked_partials} independent partials checked"
        );
        for (i, covered) in coverage.iter().enumerate() {
            assert_eq!(
                *covered,
                [true, true],
                "DC guard site {} missing a branch",
                i + 18
            );
        }
        Ok(())
    }
}
