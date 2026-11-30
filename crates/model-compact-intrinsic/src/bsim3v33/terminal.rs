//! Conservative intrinsic terminal equations in physical D/G/S/B order.

use super::{Bias, ChargeEvaluation, Point, PreparedInstance, Result};

/// Static currents, stored charges and their voltage Jacobians.
///
/// All values include instance multiplicity. Rows and columns use the physical
/// intrinsic drain, gate, source, bulk order, regardless of conduction mode.
#[derive(Clone, Debug, PartialEq)]
pub struct TerminalPoint {
    pub current: [f64; 4],
    pub conductance: [[f64; 4]; 4],
    pub storage: Option<TerminalStorage>,
}

/// Terminal charge and its voltage derivatives, absent for unported storage.
#[derive(Clone, Debug, PartialEq)]
pub struct TerminalStorage {
    pub charge: [f64; 4],
    pub capacitance: [[f64; 4]; 4],
}

fn branch(
    rows: &mut [f64; 4],
    matrix: &mut [[f64; 4]; 4],
    a: usize,
    b: usize,
    value: f64,
    gradient: [f64; 4],
) {
    rows[a] += value;
    rows[b] -= value;
    for (column, derivative) in gradient.into_iter().enumerate() {
        matrix[a][column] += derivative;
        matrix[b][column] -= derivative;
    }
}

pub(super) fn oriented_gradient(
    [high, low]: [usize; 2],
    drain: f64,
    gate: f64,
    bulk: f64,
) -> [f64; 4] {
    let mut result = [0.; 4];
    result[high] = drain;
    result[1] = gate;
    result[3] = bulk;
    result[low] = -(drain + gate + bulk);
    result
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

    pub(super) fn normalized_bias(&self, [drain, gate, source, bulk]: [f64; 4]) -> Bias {
        let sign = f64::from(self.setup().polarity);
        Bias {
            vds: sign * (drain - source),
            vgs: sign * (gate - source),
            vbs: sign * (bulk - source),
        }
    }

    pub(super) fn terminal_from_sample(&self, bias: Bias, point: &Point) -> Result<TerminalPoint> {
        let sign = f64::from(self.setup().polarity);
        let m = self.setup().multiplier;
        let d = &point.dc;
        let [high, low] = if d.mode >= 0 { [0, 2] } else { [2, 0] };
        let mut result = self.conductive_terminal(&point.dc, 1.);
        result.storage = point
            .charge
            .as_ref()
            .map(|charge| terminal_storage(charge, bias.vgs - bias.vbs, sign, m, [high, low]));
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
        Ok(result)
    }

    // ACNQS scales only channel transport, never junction/substrate branches.
    // Assembling the weighted branch directly avoids cancellation when its
    // response approaches zero at high frequency.
    pub(super) fn conductive_terminal(
        &self,
        d: &super::DcEvaluation,
        channel_scale: f64,
    ) -> TerminalPoint {
        let sign = f64::from(self.setup().polarity);
        let m = self.setup().multiplier;
        let [high, low] = if d.mode >= 0 { [0, 2] } else { [2, 0] };
        let mut result = TerminalPoint {
            current: [0.; 4],
            conductance: [[0.; 4]; 4],
            storage: None,
        };
        for (end, current, derivative) in [
            (
                low,
                channel_scale * d.ids,
                [d.gds, d.gm, d.gmbs].map(|v| channel_scale * v),
            ),
            (3, d.isub, [d.gbds, d.gbgs, d.gbbs]),
        ] {
            branch(
                &mut result.current,
                &mut result.conductance,
                high,
                end,
                sign * m * current,
                oriented_gradient([high, low], derivative[0], derivative[1], derivative[2])
                    .map(|v| m * v),
            );
        }
        for (terminal, current, conductance) in [(0, d.cbd, d.gbd), (2, d.cbs, d.gbs)] {
            let mut gradient = [0.; 4];
            gradient[3] = m * conductance;
            gradient[terminal] = -gradient[3];
            branch(
                &mut result.current,
                &mut result.conductance,
                3,
                terminal,
                sign * m * current,
                gradient,
            );
        }
        result
    }
}

fn terminal_storage(
    c: &ChargeEvaluation,
    vgb: f64,
    sign: f64,
    m: f64,
    [high, low]: [usize; 2],
) -> TerminalStorage {
    let mut result = extrinsic_storage(c, vgb, sign, m);
    for (row, charge) in [(high, c.qdrn), (1, c.qgate), (low, c.qsrc), (3, c.qbulk)] {
        result.charge[row] = (sign * m).mul_add(charge, result.charge[row]);
    }
    let intrinsic = intrinsic_capacitance(c, m, [high, low]);
    for (row, intrinsic_row) in result.capacitance.iter_mut().zip(intrinsic) {
        for (value, derivative) in row.iter_mut().zip(intrinsic_row) {
            *value += derivative;
        }
    }
    result
}

/// Mode-oriented intrinsic derivatives, without overlap or junction terms.
pub(super) fn intrinsic_capacitance(
    c: &ChargeEvaluation,
    m: f64,
    [high, low]: [usize; 2],
) -> [[f64; 4]; 4] {
    let mut capacitance = [[0.; 4]; 4];
    // Native channel derivatives are oriented to the conducting drain;
    // derive each reference derivative by gauge invariance. The mobile
    // source derivative comes directly from the partition law, not from
    // cancellation of the much larger gate and bulk derivatives.
    for (row, gate, drain, source) in [
        (1, c.cggb, c.cgdb, c.cgsb),
        (high, c.cdgb, c.cddb, c.cdsb),
        (3, c.cbgb, c.cbdb, c.cbsb),
    ] {
        let mut gradient = [0.; 4];
        gradient[1] = m * gate;
        gradient[high] = m * drain;
        gradient[low] = m * source;
        gradient[3] = -(gradient[1] + gradient[high] + gradient[low]);
        capacitance[row] = gradient;
    }
    let [gate, drain, bulk] = c.qsrc_gradient;
    capacitance[low] = oriented_gradient([high, low], drain, gate, bulk).map(|v| m * v);
    capacitance
}

fn add_extrinsic_capacitance(c: &ChargeEvaluation, m: f64, matrix: &mut [[f64; 4]; 4]) {
    for (a, b, capacitance) in [
        (1, 0, c.cgdo),
        (1, 2, c.cgso),
        (1, 3, c.cgbo),
        (3, 0, c.capbd),
        (3, 2, c.capbs),
    ] {
        let derivative = m * capacitance;
        matrix[a][a] += derivative;
        matrix[b][b] += derivative;
        matrix[a][b] -= derivative;
        matrix[b][a] -= derivative;
    }
}

/// Storage of the instantaneous overlap and junction branches alone.
pub(super) fn extrinsic_storage(
    c: &ChargeEvaluation,
    vgb: f64,
    sign: f64,
    m: f64,
) -> TerminalStorage {
    let qgb = c.cgbo * vgb;
    let qg = c.qgdo + c.qgso + qgb;
    let qd = -c.qgdo - c.qbd;
    let qb = -qgb + c.qbd + c.qbs;
    let mut capacitance = [[0.; 4]; 4];
    add_extrinsic_capacitance(c, m, &mut capacitance);
    TerminalStorage {
        charge: [qd, qg, -(qd + qg + qb), qb].map(|q| sign * m * q),
        capacitance,
    }
}
