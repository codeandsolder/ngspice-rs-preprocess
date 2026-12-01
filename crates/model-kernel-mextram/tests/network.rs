use model_kernel_api::TemperatureContext as Temp;
use model_kernel_api::{PointBuffer, Result};
use model_kernel_mextram::{
    Device, DeviceKernel, MAX_ROWS, Model, Node, Occurrence, Polarity, ThermalMode, artifact,
};

#[derive(Clone, Copy)]
struct Case {
    name: &'static str,
    polarity: Polarity,
    ambient: f64,
    multiplicity: f64,
    substrate: bool,
    thermal: ThermalMode,
    buried: [f64; 2],
}

impl Case {
    fn model(self) -> Model {
        let mut model = Model {
            polarity: self.polarity,
            ..Model::default()
        };
        model.resistances.rcblx = self.buried[0];
        model.resistances.rcbli = self.buried[1];
        model.junctions.cbeo = 25e-15;
        model.junctions.cbco = 31e-15;
        model.temperature.dta = 7.;
        model
    }

    fn artifact(self) -> Result<std::sync::Arc<model_kernel_api::Artifact<DeviceKernel>>> {
        artifact(
            &self.model(),
            Occurrence {
                multiplicity: self.multiplicity,
                substrate: self.substrate,
                thermal: self.thermal,
                ..Occurrence::default()
            },
            [1; 16],
        )
    }
}

const CASES: [Case; 5] = [
    Case {
        name: "full_n",
        polarity: Polarity::Npn,
        ambient: 27.,
        multiplicity: 1.,
        substrate: true,
        thermal: ThermalMode::External,
        buried: [2., 3.],
    },
    Case {
        name: "full_p",
        polarity: Polarity::Pnp,
        ambient: 125.,
        multiplicity: 2.5,
        substrate: true,
        thermal: ThermalMode::External,
        buried: [2., 3.],
    },
    Case {
        name: "collapsed_n",
        polarity: Polarity::Npn,
        ambient: 27.,
        multiplicity: 1.,
        substrate: false,
        thermal: ThermalMode::Isothermal,
        buried: [0., 0.],
    },
    Case {
        name: "outer_p",
        polarity: Polarity::Pnp,
        ambient: -40.,
        multiplicity: 0.75,
        substrate: true,
        thermal: ThermalMode::Isothermal,
        buried: [2., 0.],
    },
    Case {
        name: "inner_n",
        polarity: Polarity::Npn,
        ambient: 125.,
        multiplicity: 3.,
        substrate: false,
        thermal: ThermalMode::External,
        buried: [0., 3.],
    },
];

fn conserved(values: &[f64]) {
    let magnitude = values.iter().map(|value| value.abs()).sum::<f64>();
    let sum = values.iter().sum::<f64>();
    assert!(
        sum.abs() <= 2e-13 * magnitude,
        "nonconservation: {sum:e}, scale {magnitude:e}"
    );
}

fn compare(actual: f64, expected: f64, floor: f64, label: &str, failures: &mut Vec<String>) {
    let tolerance = 5e-9_f64.mul_add(expected.abs(), floor);
    if (actual - expected).abs() > tolerance {
        failures.push(format!(
            "{label}: {actual:.17e} vs {expected:.17e}, tolerance {tolerance:e}"
        ));
    }
}

// Every equation, including heat balance, is invariant under a common
// electrical potential shift. Thermal coordinates are not shifted.
fn verify_gauge(
    descriptor: &model_kernel_api::Descriptor,
    point: &model_kernel_api::Point<'_>,
    thermal: Option<usize>,
) -> Result<()> {
    let residual = &descriptor.residual;
    for row in 0..descriptor.equations.len() {
        for (pattern, values) in [
            (residual.conductance(), &*point.conductance),
            (residual.capacitance(), &*point.capacitance),
        ] {
            let physical = (0..pattern.width())
                .filter(|&col| Some(col) != thermal)
                .map(|col| pattern.value(values, row, col))
                .collect::<Result<Vec<_>>>()?;
            conserved(&physical);
        }
    }
    Ok(())
}

#[test]
fn full_nodal_residual_and_jacobians() -> std::result::Result<(), Box<dyn std::error::Error>> {
    let mut failures = Vec::new();
    let rows = include_str!("fixtures/network.tsv")
        .lines()
        .skip(1)
        .map(|line| line.split_whitespace().collect::<Vec<_>>())
        .collect::<Vec<_>>();
    for case in CASES {
        let artifact = case.artifact()?;
        let instance = artifact.prepare(
            &[case.multiplicity, 1e-13],
            Temp::uniform(case.ambient + 273.15),
        )?;
        let layout =
            model_kernel_mextram::Layout::new(&case.model(), case.substrate, case.thermal)?;
        let width = layout.count();
        let reference = rows
            .iter()
            .filter(|row| row[0] == case.name)
            .collect::<Vec<_>>();
        assert_eq!(reference.len(), width * width, "{}", case.name);
        let mut coordinates = [0.; MAX_ROWS];
        let thermal = layout.node(Node::Thermal);
        for row in 0..width {
            let node = layout.row(row).ok_or("missing layout row")?;
            let name = if node == Node::Thermal {
                "dt"
            } else {
                node.name()
            };
            assert_eq!(reference[row][2], name);
            coordinates[row] = reference[row][3].parse::<f64>()?
                - if node == Node::Thermal {
                    case.ambient + 273.15
                } else {
                    0.
                };
        }
        let mut buffer = PointBuffer::new(artifact.descriptor())?;
        let mut point = buffer.point();
        artifact.evaluate(&instance, &coordinates[..width], &mut point)?;
        let electrical = |values: &[f64]| {
            values
                .iter()
                .enumerate()
                .filter_map(|(i, value)| (Some(i) != thermal).then_some(*value))
                .collect::<Vec<_>>()
        };
        conserved(&electrical(point.current));
        conserved(&electrical(point.charge));
        for column in 0..width {
            for row in 0..width {
                let witness = reference[column * width + row];
                assert_eq!(witness[1].parse::<usize>()?, column);
                let label = format!("{} row {row} col {column}", case.name);
                let current = witness[4].parse()?;
                let g = witness[5].parse()?;
                let c = witness[6].parse()?;
                compare(
                    point.current[row],
                    current,
                    1e-15,
                    &format!("{label} DC"),
                    &mut failures,
                );
                compare(
                    artifact.descriptor().residual.conductance().value(
                        point.conductance,
                        row,
                        column,
                    )?,
                    g,
                    1e-15,
                    &format!("{label} G"),
                    &mut failures,
                );
                compare(
                    artifact.descriptor().residual.capacitance().value(
                        point.capacitance,
                        row,
                        column,
                    )?,
                    c,
                    1e-23,
                    &format!("{label} C"),
                    &mut failures,
                );
            }
        }
        verify_gauge(artifact.descriptor(), &point, thermal)?;
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
    Ok(())
}

#[test]
fn topology_collapse_and_external_terminal_order() -> Result<()> {
    for substrate in [false, true] {
        for thermal in [
            ThermalMode::Isothermal,
            ThermalMode::Internal,
            ThermalMode::External,
        ] {
            for outer in [0., 2.] {
                for inner in [0., 3.] {
                    let mut model = Model::default();
                    model.resistances.rcblx = outer;
                    model.resistances.rcbli = inner;
                    let device =
                        Device::new(&model, Temp::uniform(300.), 1., substrate, thermal, 1e-13)?;
                    let layout = device.layout();
                    assert_eq!(
                        layout.count(),
                        8 + usize::from(substrate)
                            + usize::from(thermal != ThermalMode::Isothermal)
                            + usize::from(outer > 0.)
                            + usize::from(inner > 0.)
                    );
                    assert_eq!(
                        layout.terminal_count(),
                        3 + usize::from(substrate) + usize::from(thermal == ThermalMode::External)
                    );
                    assert_eq!(layout.node(Node::C3) == layout.node(Node::C4), outer == 0.);
                    assert_eq!(layout.node(Node::C4) == layout.node(Node::C1), inner == 0.);
                    assert_eq!(layout.node(Node::S).is_some(), substrate);
                    let coordinates = [0.; MAX_ROWS];
                    let point = device.evaluate(&coordinates[..layout.count()])?;
                    assert!(point.current().iter().all(|value| value.abs() < 1e-12));
                }
            }
        }
    }
    Ok(())
}

#[test]
fn sub_ulp_ambient_and_model_offsets_preserve_heat_balance() -> Result<()> {
    // Binary-exact offsets isolate the coordinate precision from rounding of the test data.
    const STEP: f64 = f64::from_bits(950_u64 << 52);
    let mut model = Model::default();
    model.thermal.rth = 200.;
    model.thermal.cth = 2e-9;
    model.thermal.ath = 0.;
    model.temperature.dta = STEP;
    let occurrence = Occurrence {
        thermal: ThermalMode::External,
        ..Occurrence::default()
    };
    let artifact = artifact(&model, occurrence, [29; 16])?;
    let temperature = Temp {
        reference_kelvin: 300.15,
        ambient_rise: -2. * STEP,
    };
    let prepared = artifact.prepare(&[1., occurrence.gmin], temperature)?;
    let row = artifact
        .descriptor()
        .equations
        .iter()
        .position(|row| row.kind == model_kernel_api::EquationKind::Thermal)
        .ok_or(model_kernel_api::Error::Shape("thermal row"))?;
    let mut x = vec![0.; artifact.descriptor().equations.len()];
    let mut out = PointBuffer::new(artifact.descriptor())?;
    for rise in [-STEP, 0., STEP] {
        x[row] = rise;
        assert_eq!(
            (temperature.reference_kelvin + rise).to_bits(),
            temperature.reference_kelvin.to_bits()
        );
        artifact.evaluate(&prepared, &x, &mut out.point())?;
        let relative = rise + STEP;
        let expected = relative / 200.;
        let expected_charge = relative * 2e-9;
        let point = out.point();
        assert!(
            (point.current[row] - expected).abs() <= 1e-14 * expected.abs(),
            "rise {rise:e}, current {:e}, expected {expected:e}",
            point.current[row]
        );
        assert!(
            (point.charge[row] - expected_charge).abs() <= 1e-14 * expected_charge.abs(),
            "rise {rise:e}, charge {:e}, expected {expected_charge:e}",
            point.charge[row]
        );
    }
    Ok(())
}
