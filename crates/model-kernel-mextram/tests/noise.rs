use model_kernel_api::{
    Result,
    noise::{Sink, Source},
};
use model_kernel_mextram::{Layout, Model, Node, Occurrence, Polarity, ThermalMode, artifact};

/// Output spectral density for a complex linear measurement of clamped
/// local residual currents. Independent generators add incoherently.
struct Measurement {
    first: usize,
    second: Option<usize>,
    weight: [f64; 2],
    density: f64,
}

impl Sink for Measurement {
    fn push(&mut self, source: Source<'_>) -> Result<()> {
        let mut re = 0.;
        let mut im = 0.;
        for injection in source.injections {
            if injection.row == self.first {
                re += injection.re;
                im += injection.im;
            }
            if Some(injection.row) == self.second {
                re += self.weight[0].mul_add(injection.re, -self.weight[1] * injection.im);
                im += self.weight[0].mul_add(injection.im, self.weight[1] * injection.re);
            }
        }
        self.density = source
            .density
            .mul_add(re.mul_add(re, im * im), self.density);
        Ok(())
    }
}

fn node(layout: Layout, name: &str) -> Option<usize> {
    let identity = Node::ALL
        .into_iter()
        .find(|node| node.name() == name || (*node == Node::Thermal && name == "dt"))?;
    layout.node(identity)
}

#[test]
fn independent_spectral_matrix_projections() -> std::result::Result<(), Box<dyn std::error::Error>>
{
    let biases = include_str!("fixtures/noise-bias.tsv")
        .lines()
        .skip(1)
        .map(|line| line.split_whitespace().collect::<Vec<_>>())
        .collect::<Vec<_>>();
    let mut failures = Vec::new();
    for line in include_str!("fixtures/noise.tsv").lines().skip(1) {
        let row: Vec<_> = line.split_whitespace().collect();
        let polarity = if row[1] == "1" {
            Polarity::Npn
        } else {
            Polarity::Pnp
        };
        let mut model = Model {
            polarity,
            avalanche_noise: true,
            rf_noise: row[4].parse()?,
            ..Model::default()
        };
        model.base.xibi = 0.25;
        model.charge.ke = 0.7;
        model.noise.ftaun = 0.4;
        model.resistances.rcblx = 2.;
        model.resistances.rcbli = 3.;
        model.junctions.cbeo = 25e-15;
        model.junctions.cbco = 31e-15;
        model.temperature.dta = 7.;
        let multiplicity = row[3].parse()?;
        let ambient = row[2].parse::<f64>()? + 273.15;
        let occurrence = Occurrence {
            substrate: true,
            thermal: ThermalMode::External,
            multiplicity,
            ..Occurrence::default()
        };
        let layout = Layout::new(&model, true, ThermalMode::External)?;
        let artifact = artifact(&model, occurrence, [7; 16])?;
        let instance = artifact.prepare(
            &[multiplicity, occurrence.gmin],
            model_kernel_api::TemperatureContext::uniform(ambient),
        )?;
        let mut coordinates = vec![0.; layout.count()];
        for bias in biases.iter().filter(|bias| bias[0] == row[0]) {
            coordinates[node(layout, bias[1]).ok_or("missing bias coordinate")?] =
                bias[2].parse::<f64>()? - if bias[1] == "dt" { ambient } else { 0. };
        }
        let mut measurement = Measurement {
            first: node(layout, row[6]).ok_or("missing primary probe")?,
            second: node(layout, row[7]),
            weight: if row[8] == "phase" {
                [0.5, -0.5]
            } else {
                [1., 0.]
            },
            density: 0.,
        };
        artifact.evaluate_noise(&instance, &coordinates, row[5].parse()?, &mut measurement)?;
        let expected = row[9].parse::<f64>()?;
        let tolerance = 2e-7_f64.mul_add(expected.abs(), 1e-40);
        if (measurement.density - expected).abs() > tolerance {
            failures.push(format!(
                "{}: {:.17e} vs {expected:.17e}, tolerance {tolerance:e}",
                &line[..line.rfind('\t').ok_or("missing density")?],
                measurement.density
            ));
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
    Ok(())
}
