use model_kernel_api::{
    Result,
    taylor::arithmetic::{Scalar, Series},
};
use model_kernel_mextram::{Device, MAX_ROWS, Model, Node, Polarity, ThermalMode};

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
    fn device(self) -> Result<Device> {
        let mut model = Model {
            polarity: self.polarity,
            ..Model::default()
        };
        model.resistances.rcblx = self.buried[0];
        model.resistances.rcbli = self.buried[1];
        model.junctions.cbeo = 25e-15;
        model.junctions.cbco = 31e-15;
        model.temperature.dta = 7.;
        Device::new(
            model,
            self.ambient + 273.15,
            self.multiplicity,
            self.substrate,
            self.thermal,
            1e-13,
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

#[test]
fn full_nodal_residual_and_jacobians() -> std::result::Result<(), Box<dyn std::error::Error>> {
    let mut failures = Vec::new();
    let rows = include_str!("fixtures/network.tsv")
        .lines()
        .skip(1)
        .map(|line| line.split_whitespace().collect::<Vec<_>>())
        .collect::<Vec<_>>();
    for case in CASES {
        let device = case.device()?;
        let layout = device.layout();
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
            coordinates[row] = reference[row][3].parse()?;
        }
        let point = device.evaluate(&coordinates[..width])?;
        let electrical = |values: &[f64]| {
            values
                .iter()
                .enumerate()
                .filter_map(|(i, value)| (Some(i) != thermal).then_some(*value))
                .collect::<Vec<_>>()
        };
        conserved(&electrical(point.current()));
        conserved(&electrical(point.charge()));
        let mut conductance = [[0.; MAX_ROWS]; MAX_ROWS];
        let mut capacitance = [[0.; MAX_ROWS]; MAX_ROWS];
        for column in 0..width {
            let mut germ = [Series::constant(0.); MAX_ROWS];
            for index in 0..width {
                germ[index] = Series::from_coefficients([
                    coordinates[index],
                    f64::from(u8::from(index == column)),
                ])?;
            }
            let tangent = device.evaluate(&germ[..width])?;
            for row in 0..width {
                let witness = reference[column * width + row];
                assert_eq!(witness[1].parse::<usize>()?, column);
                let label = format!("{} row {row} col {column}", case.name);
                let current = witness[4].parse()?;
                let g = witness[5].parse()?;
                let c = witness[6].parse()?;
                conductance[row][column] = tangent.current()[row].coefficient(1);
                capacitance[row][column] = tangent.charge()[row].coefficient(1);
                compare(
                    point.current()[row],
                    current,
                    1e-15,
                    &format!("{label} DC"),
                    &mut failures,
                );
                compare(
                    conductance[row][column],
                    g,
                    1e-15,
                    &format!("{label} G"),
                    &mut failures,
                );
                compare(
                    capacitance[row][column],
                    c,
                    1e-23,
                    &format!("{label} C"),
                    &mut failures,
                );
            }
            conserved(&electrical(
                &tangent
                    .current()
                    .iter()
                    .map(|value| value.coefficient(1))
                    .collect::<Vec<_>>(),
            ));
            conserved(&electrical(
                &tangent
                    .charge()
                    .iter()
                    .map(|value| value.coefficient(1))
                    .collect::<Vec<_>>(),
            ));
        }
        // Every equation, including heat balance, is invariant under a common
        // electrical potential shift. Thermal coordinates are not shifted.
        for row in 0..width {
            conserved(&electrical(&conductance[row][..width]));
            conserved(&electrical(&capacitance[row][..width]));
        }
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
                    let device = Device::new(model, 300., 1., substrate, thermal, 1e-13)?;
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
                    let mut coordinates = [0.; MAX_ROWS];
                    if let Some(row) = layout.node(Node::Thermal) {
                        coordinates[row] = 300.;
                    }
                    let point = device.evaluate(&coordinates[..layout.count()])?;
                    assert!(point.current().iter().all(|value| value.abs() < 1e-12));
                }
            }
        }
    }
    Ok(())
}
