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

#[derive(Clone, Copy, Debug)]
struct DerivativeColumn {
    conductance: [f64; 4],
    capacitance: [f64; 4],
}

fn derivative_witnesses(
    source: &'static str,
) -> Result<BTreeMap<&'static str, [DerivativeColumn; 4]>> {
    let mut cases = BTreeMap::<_, [Option<DerivativeColumn>; 4]>::new();
    for row in source.lines() {
        let mut fields = row.split('\t');
        let name = fields.next().context("missing derivative case")?;
        let col = fields
            .next()
            .context("missing derivative column")?
            .parse::<usize>()?;
        let values = fields
            .map(str::parse::<f64>)
            .collect::<Result<Vec<_>, _>>()?;
        let [g0, g1, g2, g3, c0, c1, c2, c3]: [f64; 8] = values
            .try_into()
            .map_err(|_| anyhow::anyhow!("invalid derivative width"))?;
        let slot = cases
            .entry(name)
            .or_default()
            .get_mut(col)
            .context("invalid derivative column")?;
        ensure!(slot.is_none(), "duplicate derivative column");
        *slot = Some(DerivativeColumn {
            conductance: [g0, g1, g2, g3],
            capacitance: [c0, c1, c2, c3],
        });
    }
    cases
        .into_iter()
        .map(|(name, columns)| {
            let [a, b, c, d] = columns;
            Ok((
                name,
                [
                    a.context("missing D derivative")?,
                    b.context("missing G derivative")?,
                    c.context("missing S derivative")?,
                    d.context("missing B derivative")?,
                ],
            ))
        })
        .collect()
}

fn close_derivative(actual: f64, expected: f64, absolute: f64, relative: f64, name: &str) {
    assert!(
        actual.is_finite()
            && expected.is_finite()
            && (actual - expected).abs()
                <= relative.mul_add(expected.abs().max(actual.abs()), absolute),
        "{name}: {actual:.17e} != {expected:.17e}"
    );
}

fn compare_ac(
    case: &Case<'_>,
    artifact: &HspiceBsim3Artifact,
    derivatives: &[DerivativeColumn; 4],
    reference: &Witness,
    coordinates: &[f64],
) -> Result<()> {
    let metadata = artifact.artifact.metadata(&artifact.prepared)?;
    let n = coordinates.len();
    let mut real = vec![0.; n * n];
    let mut imaginary = vec![0.; n * n];
    let omega = std::f64::consts::TAU * reference.frequency;
    artifact.artifact.evaluate_ac(
        &artifact.prepared,
        coordinates,
        omega,
        &mut AcPoint {
            real: &mut real,
            imaginary: &mut imaginary,
        },
    )?;
    // The vendor's raw AC stamp is not always the derivative of its physical
    // equations. Reference the independently differentiated terminal laws,
    // with ideal external series resistors reinserted at the measured bias.
    let mut conductance = vec![0.; n * n];
    let mut capacitance = vec![0.; n * n];
    for (column, derivative) in derivatives.iter().enumerate() {
        for row in 0..4 {
            let index = metadata.intrinsic_rows[row] * n + metadata.intrinsic_rows[column];
            conductance[index] = derivative.conductance[row];
            capacitance[index] = derivative.capacitance[row];
        }
    }
    for (terminal, resistance) in [0, 2].into_iter().zip(case.series_resistance()) {
        if resistance > 0. {
            let internal = metadata.intrinsic_rows[terminal];
            let g = metadata.multiplier / resistance;
            for (row, col, value) in [
                (terminal, terminal, g),
                (internal, internal, g),
                (terminal, internal, -g),
                (internal, terminal, -g),
            ] {
                conductance[row * n + col] += value;
            }
        }
    }
    for (index, ((actual_g, actual_wc), (expected_g, expected_c))) in real
        .into_iter()
        .zip(imaginary)
        .zip(conductance.into_iter().zip(capacitance))
        .enumerate()
    {
        let label = format!(
            "{} frequency {} [{},{}]",
            case.name,
            reference.frequency,
            index / n,
            index % n
        );
        close_derivative(actual_g, expected_g, 5e-13, 5e-8, &label);
        close_derivative(actual_wc / omega, expected_c, 2e-21, 5e-6, &label);
    }
    Ok(())
}

#[test]
fn vendor_dc_terminal_references() -> Result<()> {
    let mut witnesses = witnesses()?;
    let mut count = 0;
    for row in include_str!("fixtures/ltspice-bsim3/cases.tsv").lines() {
        let case = Case::parse(row)?;
        let samples = witnesses
            .remove(case.name)
            .context("missing physical reference case")?;
        let op = samples
            .iter()
            .find(|sample| sample.excitation.is_none())
            .context("missing OP")?;
        let artifact = case.compile()?;
        let coords = coordinates(&case, &artifact, op)?;
        compare_dc(&case, &artifact, op, &coords)?;
        count += 1;
    }
    ensure!(witnesses.is_empty());
    assert_eq!(count, 20);
    Ok(())
}

#[test]
fn vendor_physical_ac_terminal_references() -> Result<()> {
    let mut witnesses = witnesses()?;
    let mut coarse =
        derivative_witnesses(include_str!("fixtures/ltspice-bsim3/derivatives-h1.tsv"))?;
    let mut fine = derivative_witnesses(include_str!("fixtures/ltspice-bsim3/derivatives-h2.tsv"))?;
    let mut count = 0;
    for row in include_str!("fixtures/ltspice-bsim3/cases.tsv").lines() {
        let case = Case::parse(row)?;
        let samples = witnesses
            .remove(case.name)
            .context("missing physical reference case")?;
        let op = samples
            .iter()
            .find(|sample| sample.excitation.is_none())
            .context("missing OP")?;
        let artifact = case.compile()?;
        let coords = coordinates(&case, &artifact, op)?;
        let coarse = coarse
            .remove(case.name)
            .context("missing coarse derivative reference")?;
        let fine = fine
            .remove(case.name)
            .context("missing fine derivative reference")?;
        for (a, b) in coarse.into_iter().zip(fine) {
            for (a, b) in a.conductance.into_iter().zip(b.conductance) {
                close_derivative(a, b, 5e-14, 5e-9, case.name);
            }
            for (a, b) in a.capacitance.into_iter().zip(b.capacitance) {
                close_derivative(a, b, 1e-21, 5e-6, case.name);
            }
        }
        for reference in samples.iter().filter(|sample| sample.excitation.is_some()) {
            compare_ac(&case, &artifact, &fine, reference, &coords)?;
            count += 1;
        }
    }
    ensure!(witnesses.is_empty() && coarse.is_empty() && fine.is_empty());
    assert_eq!(count, 560);
    Ok(())
}

#[test]
fn vendor_body_clamp_stamp_is_not_the_physical_derivative() -> Result<()> {
    let witnesses = witnesses()?;
    let derivatives =
        derivative_witnesses(include_str!("fixtures/ltspice-bsim3/derivatives-h2.tsv"))?;
    let samples = witnesses.get("base_NMOS").context("missing base witness")?;
    let raw = samples
        .iter()
        .find(|sample| sample.excitation == Some(2))
        .context("missing raw source stamp")?;
    let physical = derivatives
        .get("base_NMOS")
        .context("missing physical base derivative")?[2]
        .conductance[0];
    close_derivative(
        physical,
        -5.272_001_552_303e-4,
        5e-14,
        5e-9,
        "physical source derivative",
    );
    let raw = -raw.current[0][0];
    assert!((raw - physical).abs() > 3e-9);
    Ok(())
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

struct TransientWitness {
    time: f64,
    current: [f64; 4],
    current_rate: [f64; 4],
}

fn transient_witnesses(
    source: &'static str,
) -> Result<BTreeMap<&'static str, Vec<TransientWitness>>> {
    let mut cases = BTreeMap::<_, Vec<_>>::new();
    for row in source.lines() {
        let mut fields = row.split('\t');
        let name = fields.next().context("missing transient case")?;
        let values = fields
            .map(str::parse::<f64>)
            .collect::<Result<Vec<_>, _>>()?;
        let [time, d, g, s, b, dd, dg, ds, db]: [f64; 9] = values
            .try_into()
            .map_err(|_| anyhow::anyhow!("invalid transient reference width"))?;
        cases.entry(name).or_default().push(TransientWitness {
            time,
            current: [d, g, s, b],
            current_rate: [dd, dg, ds, db],
        });
    }
    Ok(cases)
}

fn compare_transient(
    case: &Case<'_>,
    artifact: &HspiceBsim3Artifact,
    reference: &TransientWitness,
) -> Result<()> {
    let metadata = artifact.artifact.metadata(&artifact.prepared)?;
    let n = artifact.artifact.descriptor().equations.len();
    let sign = if case.polarity == SourcePolarity::Nmos {
        1.
    } else {
        -1.
    };
    let delta = [0.2_f64, 0.3, -0.1, 0.1].map(|value| sign * value);
    let offset = (reference.time - 1e-10) / 1e-9 - 0.5;
    let mut coordinates = case
        .bias
        .into_iter()
        .zip(delta)
        .map(|(bias, delta)| delta.mul_add(offset, bias))
        .collect::<Vec<_>>();
    let mut rate = delta.map(|delta| delta * 1e9).to_vec();
    coordinates.resize(n, 0.);
    rate.resize(n, 0.);
    // A series node has v_internal = v_external + R/M * I(Vterminal).
    // Both its voltage and slope are reconstructed from the independent
    // transient reference, not from a Rust-solved trajectory.
    for (terminal, resistance) in [0, 2].into_iter().zip(case.series_resistance()) {
        let internal = metadata.intrinsic_rows[terminal];
        let factor = resistance / metadata.multiplier;
        coordinates[internal] = reference.current[terminal].mul_add(factor, coordinates[terminal]);
        rate[internal] = reference.current_rate[terminal].mul_add(factor, rate[terminal]);
    }
    let mut buffer = PointBuffer::new(artifact.artifact.descriptor())?;
    let mut point = buffer.point();
    artifact
        .artifact
        .evaluate(&artifact.prepared, &coordinates, &mut point)?;
    for (row, current) in point.current.iter().copied().enumerate() {
        let observed = point.capacitance[row * n..(row + 1) * n]
            .iter()
            .zip(&rate)
            .fold(current, |sum, (c, dv)| c.mul_add(*dv, sum));
        let expected = reference.current.get(row).map_or(0., |value| -*value);
        let label = format!("{} t={:e} row={row}", case.name, reference.time);
        close_derivative(observed, expected, 1e-10, 1e-4, &label);
    }
    Ok(())
}

#[test]
fn vendor_finite_ramp_transient_references() -> Result<()> {
    let mut coarse = transient_witnesses(include_str!("fixtures/ltspice-bsim3/transient-t1.tsv"))?;
    let mut fine = transient_witnesses(include_str!("fixtures/ltspice-bsim3/transient-t2.tsv"))?;
    let mut count = 0;
    for row in include_str!("fixtures/ltspice-bsim3/cases.tsv").lines() {
        let case = Case::parse(row)?;
        let artifact = case.compile()?;
        let coarse = coarse
            .remove(case.name)
            .context("missing coarse transient reference")?;
        let fine = fine
            .remove(case.name)
            .context("missing fine transient reference")?;
        assert_eq!(coarse.len(), 5);
        assert_eq!(fine.len(), 5);
        for (a, b) in coarse.into_iter().zip(fine) {
            assert_eq!(a.time.to_bits(), b.time.to_bits());
            for (a, b) in a.current.into_iter().zip(b.current) {
                close_derivative(a, b, 1e-11, 1e-5, case.name);
            }
            // Only drain/source slopes influence the hidden series-node rates.
            if case.series_resistance()[0] > 0. {
                for terminal in [0, 2] {
                    close_derivative(
                        a.current_rate[terminal],
                        b.current_rate[terminal],
                        0.2,
                        1e-5,
                        case.name,
                    );
                }
            }
            compare_transient(&case, &artifact, &b)?;
            count += 1;
        }
    }
    ensure!(coarse.is_empty() && fine.is_empty());
    assert_eq!(count, 100);
    Ok(())
}
