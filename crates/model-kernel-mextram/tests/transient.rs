use model_kernel_api::PointBuffer;
use model_kernel_api::TemperatureContext as Temp;
use model_kernel_mextram::{Model, Node, Occurrence, Polarity, ThermalMode, artifact};

#[test]
fn independent_time_domain_clamp_currents() -> Result<(), Box<dyn std::error::Error>> {
    let rows = include_str!("fixtures/transient.tsv")
        .lines()
        .skip(1)
        .map(|line| line.split_whitespace().collect::<Vec<_>>())
        .collect::<Vec<_>>();
    let mut worst = 0_f64;
    let mut failures = Vec::new();
    for (name, polarity, ambient, multiplicity) in [
        ("npn", Polarity::Npn, 300.15, 1.),
        ("pnp", Polarity::Pnp, 348.15, 2.5),
    ] {
        let mut model = Model {
            polarity,
            ..Model::default()
        };
        model.resistances.rcblx = 2.;
        model.resistances.rcbli = 3.;
        model.junctions.cbeo = 25e-15;
        model.junctions.cbco = 31e-15;
        model.temperature.dta = 7.;
        let occurrence = Occurrence {
            substrate: true,
            thermal: ThermalMode::External,
            multiplicity,
            ..Occurrence::default()
        };
        let artifact = artifact(&model, occurrence, [3; 16])?;
        let instance =
            artifact.prepare(&[multiplicity, occurrence.gmin], Temp::uniform(ambient))?;
        let layout = model_kernel_mextram::Layout::new(&model, true, ThermalMode::External)?;
        let width = layout.count();
        let coarse = rows
            .iter()
            .filter(|row| row[0] == name && row[1] == "2.5")
            .collect::<Vec<_>>();
        let data = rows
            .iter()
            .filter(|row| row[0] == name && row[1] == "1.25")
            .collect::<Vec<_>>();
        assert_eq!(data.len(), 49 * width);
        assert_eq!(coarse.len(), data.len());
        let mut buffer = PointBuffer::new(artifact.descriptor())?;
        for (sample, coarse_sample) in data.chunks_exact(width).zip(coarse.chunks_exact(width)) {
            let (x, rate) = sample_coordinates(sample, &layout, ambient)?;
            let mut point = buffer.point();
            artifact.evaluate(&instance, &x, &mut point)?;
            for (index, row) in sample.iter().enumerate() {
                let pattern = artifact.descriptor().residual.capacitance();
                let mut actual = point.current[index];
                for (column, &rate) in rate.iter().enumerate() {
                    actual = pattern
                        .value(point.capacitance, index, column)?
                        .mul_add(rate, actual);
                }
                let expected = row[6].parse::<f64>()?;
                let coarse_row = coarse_sample[index];
                assert_eq!(&row[2..6], &coarse_row[2..6]);
                let coarse_value = coarse_row[6].parse::<f64>()?;
                let refinement = (expected - coarse_value).abs();
                // Gear-2 and linear output interpolation both have O(h^2)
                // error. Check refinement is small on the physical current
                // scale and bound the remaining discretization error with
                // the observed two-grid difference.
                let scale = expected
                    .abs()
                    .max(point.current[index].abs())
                    .max((actual - point.current[index]).abs());
                let floor = if layout.row(index) == Some(Node::Thermal) {
                    1e-6
                } else {
                    1e-11
                };
                assert!(
                    refinement <= 5e-4_f64.mul_add(scale, floor),
                    "unconverged reference {name} {} {}: {refinement}",
                    row[2],
                    row[3]
                );
                let tolerance = 2e-6_f64.mul_add(scale, floor) + refinement;
                let ratio = (actual - expected).abs() / tolerance;
                worst = worst.max(ratio);
                if ratio > 1. {
                    failures.push(format!(
                        "{name} {} {}: {actual:.17e} vs {expected:.17e} (error/tol {ratio:.2})",
                        row[2], row[3]
                    ));
                }
            }
        }
    }
    assert!(
        failures.is_empty(),
        "{} failures; worst normalized error {worst}:\n{}",
        failures.len(),
        failures
            .iter()
            .take(20)
            .cloned()
            .collect::<Vec<_>>()
            .join("\n")
    );
    Ok(())
}

fn sample_coordinates(
    sample: &[&Vec<&str>],
    layout: &model_kernel_mextram::Layout,
    ambient: f64,
) -> Result<(Vec<f64>, Vec<f64>), Box<dyn std::error::Error>> {
    let width = layout.count();
    let mut x = Vec::with_capacity(width);
    let mut rate = Vec::with_capacity(width);
    for (index, row) in sample.iter().enumerate() {
        let node = layout.row(index).ok_or("missing node")?;
        assert_eq!(
            row[3],
            if node == Node::Thermal {
                "dt"
            } else {
                node.name()
            }
        );
        x.push(row[4].parse::<f64>()? - if node == Node::Thermal { ambient } else { 0. });
        rate.push(row[5].parse::<f64>()?);
    }
    Ok((x, rate))
}
