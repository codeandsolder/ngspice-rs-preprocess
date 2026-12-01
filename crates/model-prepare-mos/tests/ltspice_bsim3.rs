use anyhow::{Context, Result, ensure};
use model_compact_intrinsic::Bsim3Revision;
use model_kernel_api::{PointBuffer, ac::AcPoint};
use model_normalize_ngspice::model_card::{
    instance_fields, parse_model_card, parse_spice_constant,
};
use model_prepare_mos::{
    HspiceBsim3Artifact, HspiceMosBinCandidate, HspiceMosCandidateContext, HspiceMosDeck,
    HspiceMosKind, HspiceMosModel, HspiceMosOccurrenceRecipe, SourcePolarity,
};
use std::collections::BTreeMap;

struct Case<'a> {
    name: &'a str,
    polarity: SourcePolarity,
    temperature: f64,
    bias: [f64; 4],
    instance: &'a str,
    model: &'a str,
}

impl<'a> Case<'a> {
    fn parse(row: &'a str) -> Result<Self> {
        let fields = row.split('\t').collect::<Vec<_>>();
        let [name, polarity, temperature, d, g, s, b, instance, model] = fields.as_slice() else {
            anyhow::bail!("invalid reference case {row}")
        };
        let polarity = match *polarity {
            "NMOS" => SourcePolarity::Nmos,
            "PMOS" => SourcePolarity::Pmos,
            _ => anyhow::bail!("invalid polarity {polarity}"),
        };
        Ok(Self {
            name,
            polarity,
            temperature: temperature.parse::<f64>()? + 273.15,
            bias: [d.parse()?, g.parse()?, s.parse()?, b.parse()?],
            instance,
            model,
        })
    }

    fn compile(&self) -> Result<HspiceBsim3Artifact> {
        let card = parse_model_card(&format!(".model test NMOS {}", self.model), 1, &[])?;
        let mut deck = HspiceMosDeck::default();
        deck.models.insert(
            "model".into(),
            HspiceMosModel {
                kind: HspiceMosKind::LtspiceBsim3,
                polarity: self.polarity,
                parameters: card.parameters.into_iter().map(Into::into).collect(),
            },
        );
        deck.occurrences.insert(
            "anchor".into(),
            HspiceMosOccurrenceRecipe {
                anchor: "anchor".into(),
                instance_name: "m1".into(),
                candidates: vec![HspiceMosBinCandidate {
                    model: "model".into(),
                    exact: true,
                }],
                fields: instance_fields(self.instance, 3)?
                    .into_iter()
                    .map(Into::into)
                    .collect(),
            },
        );
        deck.occurrence_order.push("anchor".into());
        let serialized = serde_json::to_string(&deck)?;
        let roundtrip: HspiceMosDeck = serde_json::from_str(&serialized)?;
        assert_eq!(roundtrip, deck);
        let mut compiled = roundtrip.compile_bsim3_candidate(
            HspiceMosCandidateContext {
                temperature_k: self.temperature,
                nominal_temperature_k: 300.15,
                gmin: 1e-12,
                fingerprint: [2; 16],
            },
            parse_spice_constant,
        )?;
        let (_, artifact) = compiled
            .remove("anchor")
            .context("missing compiled reference occurrence")?;
        assert_eq!(
            artifact.artifact.metadata(&artifact.prepared)?.revision,
            Bsim3Revision::V33
        );
        Ok(artifact)
    }

    fn series_resistance(&self) -> [f64; 2] {
        if self.name.starts_with("series_") {
            [1000., 1500.]
        } else {
            [0.; 2]
        }
    }
}

struct Witness {
    frequency: f64,
    excitation: Option<usize>,
    current: [[f64; 2]; 4],
}

fn complex(raw: &str) -> Result<[f64; 2]> {
    let (real, imaginary) = raw.split_once(',').unwrap_or((raw, "0"));
    Ok([real.parse()?, imaginary.parse()?])
}

fn witnesses() -> Result<BTreeMap<&'static str, Vec<Witness>>> {
    let mut result = BTreeMap::<_, Vec<_>>::new();
    for row in include_str!("fixtures/ltspice-bsim3/physics.tsv")
        .lines()
        .skip(1)
    {
        let fields = row.split('\t').collect::<Vec<_>>();
        let [case, _point, frequency, d, g, s, b] = fields.as_slice() else {
            anyhow::bail!("invalid physical witness {row}")
        };
        let (case, drive) = case.rsplit_once('_').context("missing excitation")?;
        let excitation = match drive {
            "op" => None,
            "d" => Some(0),
            "g" => Some(1),
            "s" => Some(2),
            "b" => Some(3),
            _ => anyhow::bail!("invalid excitation {drive}"),
        };
        result.entry(case).or_default().push(Witness {
            frequency: complex(frequency)?[0],
            excitation,
            current: [complex(d)?, complex(g)?, complex(s)?, complex(b)?],
        });
    }
    Ok(result)
}

fn close(actual: f64, expected: f64, name: &str) {
    assert!(
        actual.is_finite()
            && expected.is_finite()
            && (actual - expected).abs() <= 5e-8 * expected.abs().max(actual.abs()) + 5e-13,
        "{name}: {actual:e} != {expected:e}"
    );
}

fn coordinates(case: &Case<'_>, artifact: &HspiceBsim3Artifact, op: &Witness) -> Result<Vec<f64>> {
    let metadata = artifact.artifact.metadata(&artifact.prepared)?;
    let mut coordinates = case.bias.to_vec();
    coordinates.resize(artifact.artifact.descriptor().equations.len(), 0.);
    for (terminal, resistance) in [0, 2].into_iter().zip(case.series_resistance()) {
        let internal = metadata.intrinsic_rows[terminal];
        coordinates[internal] =
            op.current[terminal][0].mul_add(resistance / metadata.multiplier, case.bias[terminal]);
    }
    Ok(coordinates)
}

fn compare_dc(
    case: &Case<'_>,
    artifact: &HspiceBsim3Artifact,
    op: &Witness,
    coordinates: &[f64],
) -> Result<()> {
    let mut buffer = PointBuffer::new(artifact.artifact.descriptor())?;
    let mut point = buffer.point();
    artifact
        .artifact
        .evaluate(&artifact.prepared, coordinates, &mut point)?;
    for (row, current) in point.current.iter().enumerate() {
        let reference = op.current.get(row).map_or(0., |value| -value[0]);
        close(*current, reference, case.name);
    }
    Ok(())
}

fn compare_ac(
    case: &Case<'_>,
    artifact: &HspiceBsim3Artifact,
    reference: &Witness,
    coordinates: &[f64],
) -> Result<()> {
    let metadata = artifact.artifact.metadata(&artifact.prepared)?;
    let n = coordinates.len();
    let mut real = vec![0.; n * n];
    let mut imaginary = vec![0.; n * n];
    let mut excitation = vec![[0.; 2]; n];
    excitation[reference.excitation.context("missing AC drive")?][0] = 1.;
    for (terminal, resistance) in [0, 2].into_iter().zip(case.series_resistance()) {
        let factor = resistance / metadata.multiplier;
        let internal = metadata.intrinsic_rows[terminal];
        excitation[internal] = [
            reference.current[terminal][0].mul_add(factor, excitation[terminal][0]),
            reference.current[terminal][1] * factor,
        ];
    }
    artifact.artifact.evaluate_ac(
        &artifact.prepared,
        coordinates,
        2. * std::f64::consts::PI * reference.frequency,
        &mut AcPoint {
            real: &mut real,
            imaginary: &mut imaginary,
        },
    )?;
    for row in 0..n {
        let mut current = [0.; 2];
        for (col, [re, im]) in excitation.iter().copied().enumerate() {
            let index = row * n + col;
            current[0] += real[index].mul_add(re, -imaginary[index] * im);
            current[1] += real[index].mul_add(im, imaginary[index] * re);
        }
        let expected = reference.current.get(row).copied().unwrap_or([0.; 2]);
        for (actual, expected) in current.into_iter().zip(expected) {
            close(actual, -expected, case.name);
        }
    }
    Ok(())
}

fn compare_vendor_references(ac: bool) -> Result<()> {
    let mut witnesses = witnesses()?;
    let mut count = 0;
    for row in include_str!("fixtures/ltspice-bsim3/cases.tsv").lines() {
        let case = Case::parse(row)?;
        let samples = witnesses.remove(case.name).context("missing physical reference case")?;
        let op = samples.iter().find(|sample| sample.excitation.is_none()).context("missing OP")?;
        let artifact = case.compile()?;
        let coords = coordinates(&case, &artifact, op)?;
        if ac {
            for reference in samples.iter().filter(|sample| sample.excitation.is_some()) {
                compare_ac(&case, &artifact, reference, &coords)?;
                count += 1;
            }
        } else {
            compare_dc(&case, &artifact, op, &coords)?;
            count += 1;
        }
    }
    ensure!(witnesses.is_empty());
    assert_eq!(count, if ac { 560 } else { 20 });
    Ok(())
}

#[test]
fn vendor_dc_terminal_references() -> Result<()> {
    compare_vendor_references(false)
}

#[test]
fn vendor_ac_terminal_references() -> Result<()> {
    compare_vendor_references(true)
}

#[test]
fn source_defaults_and_ordered_series_resistance() -> Result<()> {
    for (instance, model, expected, width) in [
        ("", "RSH=100", 1.447_635_845_565_212e-5, 4),
        ("L=1u W=10u", "RSH=100 RD=100", 1.461_730_899_039_019e-4, 5),
        (
            "L=1u W=10u NRD=2",
            "RSH=100 RD=100",
            1.460_526_802_969_983e-4,
            5,
        ),
        ("L=1u W=10u L=2u", "RSH=100", 7.762_794_113_915_883e-5, 4),
    ] {
        let model = format!("LEVEL=7 TOX=10n VTH0=.5 U0=400 NCH=1e17 {model}");
        let case = Case {
            name: "default-series",
            polarity: SourcePolarity::Nmos,
            temperature: 300.15,
            bias: [1., 1.2, 0., 0.],
            instance,
            model: &model,
        };
        let artifact = case.compile()?;
        let n = artifact.artifact.descriptor().equations.len();
        assert_eq!(n, width);
        let mut coordinates = case.bias.to_vec();
        if n == 5 {
            let r = if instance.contains("NRD=2") {
                200.
            } else {
                100.
            };
            coordinates.push(f64::mul_add(-expected, r, 1.));
        }
        let mut buffer = PointBuffer::new(artifact.artifact.descriptor())?;
        let mut point = buffer.point();
        artifact
            .artifact
            .evaluate(&artifact.prepared, &coordinates, &mut point)?;
        close(point.current[0], expected, case.name);
        for current in &point.current[4..] {
            close(*current, 0., case.name);
        }
    }
    Ok(())
}
