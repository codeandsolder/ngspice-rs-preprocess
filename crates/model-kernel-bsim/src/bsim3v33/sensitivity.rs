//! Exact source-coordinate sensitivity of the native v3.3 occurrence.
use super::{
    Bsim3Observations, Bsim3Revision, Bsim3V33Kernel, DeficitObservation, Error, GuardRecorder,
    IntrinsicTerminals, OccurrenceGeometry, ParameterDirection, Point, Result, Scalar,
    SensitivityKernel, Tangent, branch, physical_error, scatter,
};
use model_compact_intrinsic::bsim3v33::ParameterInstance;
use model_kernel_api::residual::AbsoluteTolerance;

#[derive(Clone, Debug)]
pub struct Bsim3Sensitivity {
    /// Coefficient zero is the differentiated physical point, coefficient
    /// one is its derivative in the raw source parameter's units.
    pub observations: Bsim3Observations<Tangent>,
    pub geometry: OccurrenceGeometry<Tangent>,
    pub temperature_k: Tangent,
    pub nominal_temperature_k: Tangent,
}

impl SensitivityKernel for Bsim3V33Kernel {
    type Direction = ParameterDirection;
    type Sensitivity = Bsim3Sensitivity;

    fn evaluate_parameter(
        &self,
        prepared: &Self::Prepared,
        direction: Self::Direction,
        coordinates: &[f64],
        out: &mut Point<'_>,
    ) -> Result<Self::Sensitivity> {
        if self.junctions.is_some() || prepared.physical.revision() != Bsim3Revision::V33 {
            return Err(Error::Unsupported(
                "BSIM3 parameter law requires native v3.3 preparation",
            ));
        }
        let context = self
            .context
            .candidate_at_temperature(prepared.ambient)
            .map_err(|error| physical_error(&error))?;
        let physical = context
            .prepare_parameter(&prepared.source, direction)
            .map_err(|error| physical_error(&error))?;
        let setup = physical.setup();
        let rows = self.rows();
        let voltage = rows.map(|row| coordinates[row]);
        let width = coordinates.len();
        let mut guards = GuardRecorder::disabled();
        out.residual.electrical();
        let (current, charge, deficit, native) = if let Some(row) = self.deficit_row() {
            let (point, native, components) = physical
                .nqs_parameter(voltage, coordinates[row], prepared.gmin, &mut guards)
                .map_err(|error| physical_error(&error))?;
            out.residual.tolerances[row] = AbsoluteTolerance::KCL;
            for (index, component) in components.into_iter().enumerate() {
                out.residual.set(index, component.coefficient(1))?;
            }
            let [d, g, s, b] = rows;
            scatter_parameter(
                out,
                width,
                [d, g, s, b, row],
                point.current,
                point.conductance,
                Some((point.charge, point.capacitance)),
            );
            (
                std::array::from_fn(|i| point.current[i]),
                Some(std::array::from_fn(|i| point.charge[i])),
                Some(DeficitObservation {
                    coordinate: Tangent::constant(coordinates[row]),
                    residual: point.current[4],
                    storage: point.charge[4],
                }),
                native,
            )
        } else {
            let (point, native) = physical
                .terminal_parameter(
                    voltage,
                    prepared.gmin,
                    self.dynamic || self.charge_mode.available(),
                    &mut guards,
                )
                .map_err(|error| physical_error(&error))?;
            for (index, component) in physical
                .static_terminal_components(&native.dc)
                .into_iter()
                .enumerate()
            {
                out.residual.set(index, component.coefficient(1))?;
            }
            scatter_parameter(
                out,
                width,
                rows,
                point.current,
                point.conductance,
                point.storage.as_ref().map(|s| (s.charge, s.capacitance)),
            );
            (point.current, point.storage.map(|s| s.charge), None, native)
        };
        let conductances = [
            setup.multiplier * setup.drain_conductance,
            setup.multiplier * setup.source_conductance,
        ];
        let external_current =
            self.scatter_external_parameter(out, rows, current, conductances, coordinates)?;
        Ok(Bsim3Sensitivity {
            observations: Bsim3Observations {
                native,
                intrinsic: IntrinsicTerminals {
                    voltage: voltage.map(Tangent::constant),
                    current,
                    charge,
                },
                external_current,
                deficit,
                multiplier: setup.multiplier,
                polarity: setup.polarity,
            },
            geometry: geometry(&physical, conductances),
            temperature_k: physical.temperature_k(),
            nominal_temperature_k: physical.nominal_temperature_k(),
        })
    }
}

impl Bsim3V33Kernel {
    fn scatter_external_parameter(
        &self,
        out: &mut Point<'_>,
        rows: [usize; 4],
        current: [Tangent; 4],
        conductances: [Tangent; 2],
        coordinates: &[f64],
    ) -> Result<[Tangent; 4]> {
        let mut external_current = std::array::from_fn(|row| {
            rows.iter()
                .position(|&i| i == row)
                .map_or_else(|| Tangent::constant(0.), |i| current[i])
        });
        let mut term = if self.deficit_row().is_some() { 8 } else { 5 };
        for (external, inner, conductance) in [
            (0, self.layout.drain, conductances[0]),
            (2, self.layout.source, conductances[1]),
        ] {
            if external != inner {
                let value = conductance.scale(coordinates[external] - coordinates[inner]);
                out.residual.set(term, value.coefficient(1))?;
                term += 1;
                branch(
                    out.current,
                    out.conductance,
                    external,
                    inner,
                    value.coefficient(1),
                    conductance.coefficient(1),
                );
                external_current[external] = external_current[external] + value;
            }
        }
        Ok(external_current)
    }
}

const fn geometry(
    physical: &ParameterInstance,
    conductances: [Tangent; 2],
) -> OccurrenceGeometry<Tangent> {
    let setup = physical.setup();
    OccurrenceGeometry {
        drawn_length: setup.length,
        drawn_width: setup.width,
        effective_length: setup.leff,
        effective_width: setup.weff,
        cv_length: setup.leff_cv,
        cv_width: setup.weff_cv,
        drain_area: setup.drain_area,
        source_area: setup.source_area,
        drain_perimeter: setup.drain_perimeter,
        source_perimeter: setup.source_perimeter,
        drain_conductance: conductances[0],
        source_conductance: conductances[1],
        reported_length: setup.length,
    }
}

fn scatter_parameter<const N: usize>(
    out: &mut Point<'_>,
    width: usize,
    rows: [usize; N],
    current: [Tangent; N],
    conductance: [[Tangent; N]; N],
    storage: Option<([Tangent; N], [[Tangent; N]; N])>,
) {
    out.current.fill(0.);
    out.conductance.fill(0.);
    scatter(
        out.current,
        out.conductance,
        width,
        rows,
        current.map(|v| v.coefficient(1)),
        conductance.map(|r| r.map(|v| v.coefficient(1))),
    );
    if let Some((charge, capacitance)) = storage {
        out.charge.fill(0.);
        out.capacitance.fill(0.);
        scatter(
            out.charge,
            out.capacitance,
            width,
            rows,
            charge.map(|v| v.coefficient(1)),
            capacitance.map(|r| r.map(|v| v.coefficient(1))),
        );
    }
}
