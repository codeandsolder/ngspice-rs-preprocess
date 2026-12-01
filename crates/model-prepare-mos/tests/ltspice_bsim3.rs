use anyhow::{Context, Result, ensure};
use model_compact_intrinsic::Bsim3Revision;
use model_kernel_api::{PointBuffer, ac::AcPoint, derivative::Pattern};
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

fn dense_admittance(
    artifact: &HspiceBsim3Artifact,
    coordinates: &[f64],
    omega: f64,
) -> Result<(Vec<f64>, Vec<f64>)> {
    let pattern = artifact
        .artifact
        .descriptor()
        .residual
        .admittance()
        .context("missing AC pattern")?;
    let mut real = vec![0.; pattern.slots()];
    let mut imaginary = vec![0.; pattern.slots()];
    artifact.artifact.evaluate_ac(
        &artifact.prepared,
        coordinates,
        omega,
        &mut AcPoint {
            real: &mut real,
            imaginary: &mut imaginary,
        },
    )?;
    let expand = |values: &[f64]| -> Result<Vec<f64>> {
        let n = pattern.width();
        (0..n * n)
            .map(|i| Ok(pattern.value(values, i / n, i % n)?))
            .collect()
    };
    Ok((expand(&real)?, expand(&imaginary)?))
}

fn charge_rate(
    pattern: &Pattern,
    capacitance: &[f64],
    row: usize,
    rate: &[f64],
    current: f64,
) -> Result<f64> {
    rate.iter()
        .enumerate()
        .try_fold(current, |sum, (column, dv)| {
            Ok(pattern.value(capacitance, row, column)?.mul_add(*dv, sum))
        })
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
    let omega = std::f64::consts::TAU * reference.frequency;
    let (real, imaginary) = dense_admittance(artifact, coordinates, omega)?;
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
    let pattern = artifact.artifact.descriptor().residual.capacitance();
    for (row, current) in point.current.iter().copied().enumerate() {
        let observed = charge_rate(pattern, point.capacitance, row, &rate, current)?;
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

fn reduced_ac_column(
    artifact: &HspiceBsim3Artifact,
    bias: [f64; 4],
    omega: f64,
    column: usize,
) -> Result<[[f64; 2]; 4]> {
    let n = artifact.artifact.descriptor().equations.len();
    let mut coordinates = bias.to_vec();
    coordinates.resize(n, 0.);
    let (real, imaginary) = dense_admittance(artifact, &coordinates, omega)?;
    let metadata = artifact.artifact.metadata(&artifact.prepared)?;
    let mut result = [[0.; 2]; 4];
    for (row, value) in result.iter_mut().enumerate() {
        let index = row * n + column;
        *value = [real[index], imaginary[index]];
        if let Some(state) = metadata.deficit_row {
            let a = state * n + state;
            let b = state * n + column;
            let c = row * n + state;
            let denominator = real[a].mul_add(real[a], imaginary[a] * imaginary[a]);
            ensure!(
                denominator > 0. && denominator.is_finite(),
                "invalid NQS AC state pole"
            );
            let re = real[b].mul_add(real[a], imaginary[b] * imaginary[a]) / denominator;
            let im = imaginary[b].mul_add(real[a], -real[b] * imaginary[a]) / denominator;
            value[0] -= real[c].mul_add(re, -imaginary[c] * im);
            value[1] -= real[c].mul_add(im, imaginary[c] * re);
        }
    }
    Ok(result)
}

#[test]
fn vendor_nqs_ac_gate_response() -> Result<()> {
    let mut count = 0;
    for row in include_str!("fixtures/ltspice-bsim3/nqs-ac.tsv").lines() {
        let fields = row.split('\t').collect::<Vec<_>>();
        let [name, frequency, d, g, s, b] = fields.as_slice() else {
            anyhow::bail!("invalid NQS witness {row}");
        };
        let parts = name.split('_').collect::<Vec<_>>();
        let [polarity, nqs, acnqs] = parts.as_slice() else {
            anyhow::bail!("invalid NQS mode {name}");
        };
        let (polarity, sign) = match *polarity {
            "NMOS" => (SourcePolarity::Nmos, 1.),
            "PMOS" => (SourcePolarity::Pmos, -1.),
            _ => anyhow::bail!("invalid NQS polarity"),
        };
        let model = format!(
            "LEVEL=7 TOX=10n VTH0={} U0=400 NCH=1e17 NQSMOD={nqs} ACNQSMOD={acnqs}",
            sign * 0.5
        );
        let case = Case {
            name,
            polarity,
            temperature: 300.15,
            bias: [sign, sign * 1.2, 0., sign * (-0.2)],
            instance: "L=1u W=10u",
            model: &model,
        };
        let artifact = case.compile()?;
        let meta = artifact.artifact.metadata(&artifact.prepared)?;
        assert_eq!(meta.charge_mode.transient_nqs(), *nqs == "1");
        assert_eq!(meta.charge_mode.ac_nqs(), *acnqs == "1");
        assert_eq!(meta.deficit_row.is_some(), *nqs == "1");
        let frequency = complex(frequency)?[0];
        let response =
            reduced_ac_column(&artifact, case.bias, std::f64::consts::TAU * frequency, 1)?;
        for (index, (actual, raw)) in response.into_iter().zip([d, g, s, b]).enumerate() {
            let expected = complex(raw)?;
            for (part, (a, b)) in actual.into_iter().zip(expected).enumerate() {
                close_derivative(
                    a,
                    -b,
                    1e-11,
                    1e-6,
                    &format!("{name} f={frequency:e} row={index} part={part}"),
                );
            }
        }
        count += 1;
    }
    assert_eq!(count, 48);
    Ok(())
}

type AcMatrix = [[[f64; 2]; 4]; 4];

fn ac_matrix_witnesses() -> Result<BTreeMap<&'static str, BTreeMap<u64, AcMatrix>>> {
    let mut cases = BTreeMap::<_, BTreeMap<_, AcMatrix>>::new();
    let mut seen = std::collections::BTreeSet::new();
    for row in include_str!("fixtures/ltspice-bsim3/nqs-ac-matrix.tsv").lines() {
        let fields = row.split('\t').collect::<Vec<_>>();
        let [name, frequency, d, g, s, b] = fields.as_slice() else {
            anyhow::bail!("invalid NQS matrix witness {row}");
        };
        let (name, drive) = name.rsplit_once('_').context("missing NQS drive")?;
        let column = match drive {
            "d" => 0,
            "g" => 1,
            "s" => 2,
            "b" => 3,
            _ => anyhow::bail!("invalid NQS drive {drive}"),
        };
        let frequency = complex(frequency)?[0];
        ensure!(frequency.is_finite() && frequency > 0.);
        let key = frequency.to_bits();
        ensure!(
            seen.insert((name, key, column)),
            "duplicate AC matrix column"
        );
        let matrix = cases.entry(name).or_default().entry(key).or_default();
        for (row, raw) in [d, g, s, b].into_iter().enumerate() {
            matrix[column][row] = complex(raw)?.map(|v| -v);
        }
    }
    assert_eq!(seen.len(), 768);
    ensure!(cases.values().all(|points| points.len() == 6));
    Ok(cases)
}

fn correct_vendor_body_stamp(matrix: &mut AcMatrix, acnqs: bool, name: &str) {
    // Gauge invariance supplies an independent identity for the body drive.
    // The historical native ACNQS body-transconductance sign error violates
    // this identity in the imaginary drain/source terms only. Do not copy
    // it into the physical kernel. Check the rest of the matrix unchanged.
    for row in 0..4 {
        for part in 0..2 {
            let sum: f64 = matrix.iter().map(|column| column[row][part]).sum();
            if acnqs && part == 1 && matches!(row, 0 | 2) {
                matrix[3][row][part] -= sum;
            } else {
                close_derivative(sum, 0., 1e-15, 0., name);
            }
        }
    }
    for column in matrix {
        for part in 0..2 {
            let sum: f64 = column.iter().map(|value| value[part]).sum();
            close_derivative(sum, 0., 1e-15, 0., name);
        }
    }
}

fn ac_matrix(artifact: &HspiceBsim3Artifact, bias: [f64; 4], frequency: f64) -> Result<AcMatrix> {
    let mut matrix = AcMatrix::default();
    for (column, values) in matrix.iter_mut().enumerate() {
        *values = reduced_ac_column(artifact, bias, std::f64::consts::TAU * frequency, column)?;
    }
    Ok(matrix)
}

// A separately observed, single-pole transfer law. Extract the pole and
// equilibrium partition from the vendor's gate-drive response, not the
// implementation under test. Correct only the independently measured
// physical charge derivative discrepancy.
struct RelaxationWitness {
    rate: f64,
    drain_fraction: f64,
}

impl RelaxationWitness {
    fn from_raw(
        points: &BTreeMap<u64, AcMatrix>,
        static_points: &BTreeMap<u64, AcMatrix>,
    ) -> Result<Self> {
        let (&k1, m1) = points.iter().nth(3).context("missing 1 GHz pole witness")?;
        let (&k2, m2) = points
            .iter()
            .nth(4)
            .context("missing 10 GHz pole witness")?;
        let w1 = std::f64::consts::TAU * f64::from_bits(k1);
        let w2 = std::f64::consts::TAU * f64::from_bits(k2);
        let a1 = m1[1][1][0];
        let a2 = m2[1][1][0];
        let rate = ((a2 - a1) / (a1 / w1.powi(2) - a2 / w2.powi(2))).sqrt();
        let static_matrix = static_points
            .get(&k2)
            .context("missing static pole reference")?;
        let drain_fraction = -(m2[1][0][0] - static_matrix[1][0][0]) / a2;
        ensure!(rate.is_finite() && rate > 0. && drain_fraction.is_finite());
        Ok(Self {
            rate,
            drain_fraction,
        })
    }

    fn charge_correction(
        &self,
        nqs: bool,
        acnqs: bool,
        omega: f64,
        delta: [f64; 4],
    ) -> [[f64; 2]; 4] {
        let x = omega / self.rate;
        let h = 1. / x.mul_add(x, 1.);
        if acnqs {
            let filtered = |c| [omega * x * h * c, omega * h * c];
            let d = filtered(delta[0]);
            let s = filtered(delta[2]);
            let b = omega * delta[3];
            [d, [-d[0] - s[0], -d[1] - s[1] - b], s, [0., b]]
        } else if nqs {
            let equilibrium = -(delta[1] + delta[3]);
            [self.drain_fraction, -1., 1. - self.drain_fraction, 0.].map(|p| {
                let gain = p * self.rate * equilibrium;
                [gain * x * x * h, gain * x * h]
            })
        } else {
            delta.map(|v| [0., omega * v])
        }
    }
}

#[test]
fn vendor_nqs_ac_frequency_dependence() -> Result<()> {
    let cases = ac_matrix_witnesses()?;
    let coarse = derivative_witnesses(include_str!(
        "fixtures/ltspice-bsim3/nqs-derivatives-h1.tsv"
    ))?;
    let fine = derivative_witnesses(include_str!(
        "fixtures/ltspice-bsim3/nqs-derivatives-h2.tsv"
    ))?;
    let mut count = 0;
    for (&name, points) in &cases {
        let parts = name.split('_').collect::<Vec<_>>();
        let [polarity, nqs, acnqs, capmod, xpart, temperature] = parts.as_slice() else {
            anyhow::bail!("invalid NQS matrix case {name}");
        };
        let (source_polarity, sign) = match *polarity {
            "NMOS" => (SourcePolarity::Nmos, 1.),
            "PMOS" => (SourcePolarity::Pmos, -1.),
            _ => anyhow::bail!("invalid NQS polarity"),
        };
        let physical_name = format!("{polarity}_{capmod}_{xpart}_{temperature}");
        let fine = fine
            .get(physical_name.as_str())
            .context("missing fine NQS physical derivative")?;
        let coarse = coarse
            .get(physical_name.as_str())
            .context("missing coarse NQS physical derivative")?;
        let static_name = format!("{polarity}_0_0_{capmod}_{xpart}_{temperature}");
        let static_points = cases
            .get(static_name.as_str())
            .context("missing raw static reference")?;
        let dynamic_name = format!("{polarity}_1_0_{capmod}_{xpart}_{temperature}");
        let dynamic_points = cases
            .get(dynamic_name.as_str())
            .context("missing raw relaxation reference")?;
        let relaxation = RelaxationWitness::from_raw(dynamic_points, static_points)?;
        let (&static_key, raw_static) = static_points
            .first_key_value()
            .context("missing static AC frequencies")?;
        let static_omega = std::f64::consts::TAU * f64::from_bits(static_key);
        let model = format!(
            "LEVEL=7 TOX=10n VTH0={} U0=400 NCH=1e17 NQSMOD={nqs} ACNQSMOD={acnqs} CAPMOD={capmod} XPART={xpart}",
            sign * 0.5
        );
        let case = Case {
            name,
            polarity: source_polarity,
            temperature: temperature.parse::<f64>()? + 273.15,
            bias: [sign, sign * 1.2, 0., sign * (-0.2)],
            instance: "L=1u W=10u",
            model: &model,
        };
        let artifact = case.compile()?;
        let meta = artifact.artifact.metadata(&artifact.prepared)?;
        assert_eq!(meta.charge_mode.transient_nqs(), *nqs == "1");
        assert_eq!(meta.charge_mode.ac_nqs(), *acnqs == "1");
        assert_eq!(meta.deficit_row.is_some(), *nqs == "1");
        if let Some(state) = meta.deficit_row {
            let n = artifact.artifact.descriptor().equations.len();
            let mut coordinates = case.bias.to_vec();
            coordinates.resize(n, 0.);
            let mut buffer = PointBuffer::new(artifact.artifact.descriptor())?;
            let mut point = buffer.point();
            artifact
                .artifact
                .evaluate(&artifact.prepared, &coordinates, &mut point)?;
            let residual = &artifact.artifact.descriptor().residual;
            let g = residual
                .conductance()
                .value(point.conductance, state, state)?;
            let c = residual
                .capacitance()
                .value(point.capacitance, state, state)?;
            close_derivative(g / c, relaxation.rate, 1e-3, 1e-8, name);
            close_derivative(
                residual.conductance().value(point.conductance, 0, state)? / g,
                relaxation.drain_fraction,
                1e-10,
                1e-8,
                name,
            );
        }
        let mut charge_delta = [[0.; 4]; 4];
        let mut uncertainty = [0.; 4];
        for column in 0..4 {
            for row in 0..4 {
                let physical_g = fine[column].conductance[row];
                close_derivative(
                    physical_g,
                    coarse[column].conductance[row],
                    5e-14,
                    5e-9,
                    name,
                );
                close_derivative(physical_g, raw_static[column][row][0], 5e-14, 5e-9, name);
                let physical_c = fine[column].capacitance[row];
                let coarse_c = coarse[column].capacitance[row];
                close_derivative(physical_c, coarse_c, 1e-21, 5e-6, name);
                charge_delta[column][row] = physical_c - raw_static[column][row][1] / static_omega;
                uncertainty[column] += (physical_c - coarse_c).abs();
            }
        }
        for (&key, raw) in points {
            let frequency = f64::from_bits(key);
            let omega = std::f64::consts::TAU * frequency;
            let mut expected = *raw;
            correct_vendor_body_stamp(&mut expected, *acnqs == "1", name);
            let actual = ac_matrix(&artifact, case.bias, frequency)?;
            for column in 0..4 {
                let correction = relaxation.charge_correction(
                    *nqs == "1",
                    *acnqs == "1",
                    omega,
                    charge_delta[column],
                );
                // Bound finite-ramp reference uncertainty by the observed
                // two-resolution spread of all contributing charge rows.
                let absolute = (4. * omega).mul_add(uncertainty[column], 1e-11);
                for row in 0..4 {
                    let label = format!("{name} f={frequency:e} [{row},{column}]");
                    for part in 0..2 {
                        close_derivative(
                            actual[column][row][part],
                            expected[column][row][part] + correction[row][part],
                            absolute,
                            1e-6,
                            &label,
                        );
                    }
                }
            }
            count += 1;
        }
    }
    assert_eq!(count, 192);
    Ok(())
}

#[test]
fn vendor_nqs_pole_geometry_and_elm() -> Result<()> {
    let mut count = 0;
    for row in include_str!("fixtures/ltspice-bsim3/nqs-poles.tsv").lines() {
        let (name, expected) = row.split_once('\t').context("invalid pole witness")?;
        let parts = name.split('_').collect::<Vec<_>>();
        let [polarity, length, width, elm] = parts.as_slice() else {
            anyhow::bail!("invalid pole geometry {name}");
        };
        let (polarity, sign) = match *polarity {
            "NMOS" => (SourcePolarity::Nmos, 1.),
            "PMOS" => (SourcePolarity::Pmos, -1.),
            _ => anyhow::bail!("invalid pole polarity"),
        };
        let instance = format!("L={length} W={width}");
        let model = format!(
            "LEVEL=7 TOX=10n VTH0={} U0=400 NCH=1e17 NQSMOD=1 ACNQSMOD=0 ELM={elm}",
            sign * 0.5
        );
        let case = Case {
            name,
            polarity,
            temperature: 300.15,
            bias: [sign, sign * 1.2, 0., sign * (-0.2)],
            instance: &instance,
            model: &model,
        };
        let artifact = case.compile()?;
        let meta = artifact.artifact.metadata(&artifact.prepared)?;
        let state = meta.deficit_row.context("missing NQS state")?;
        let mut voltage = case.bias.to_vec();
        let n = artifact.artifact.descriptor().equations.len();
        voltage.resize(n, 0.);
        let mut buffer = PointBuffer::new(artifact.artifact.descriptor())?;
        let mut point = buffer.point();
        artifact
            .artifact
            .evaluate(&artifact.prepared, &voltage, &mut point)?;
        let residual = &artifact.artifact.descriptor().residual;
        let pole = residual
            .conductance()
            .value(point.conductance, state, state)?
            / residual
                .capacitance()
                .value(point.capacitance, state, state)?;
        close_derivative(pole, expected.parse()?, 1e-3, 1e-8, name);
        count += 1;
    }
    assert_eq!(count, 48);
    Ok(())
}

struct NqsTransientWitness {
    time: f64,
    supply: [f64; 4],
}

fn nqs_transient_witnesses(
    source: &'static str,
) -> Result<BTreeMap<&'static str, Vec<NqsTransientWitness>>> {
    let mut cases = BTreeMap::<_, Vec<NqsTransientWitness>>::new();
    for row in source.lines() {
        let mut fields = row.split('\t');
        let name = fields.next().context("missing NQS transient case")?;
        let values = fields
            .map(str::parse::<f64>)
            .collect::<Result<Vec<_>, _>>()?;
        let [time, d, g, s, b]: [f64; 5] = values
            .try_into()
            .map_err(|_| anyhow::anyhow!("invalid NQS transient width"))?;
        let samples = cases.entry(name).or_default();
        if samples.last().is_none_or(|last| last.time < time) {
            samples.push(NqsTransientWitness {
                time,
                supply: [d, g, s, b],
            });
        } else {
            anyhow::bail!("unordered NQS transient samples");
        }
    }
    Ok(cases)
}

fn nqs_transient_trajectory(name: &str, witnesses: &[NqsTransientWitness]) -> Result<()> {
    let fields = name.split('_').collect::<Vec<_>>();
    let ["tran", polarity, acnqs, capmod, xpart, temperature] = fields.as_slice() else {
        anyhow::bail!("invalid NQS transient name {name}");
    };
    let (polarity, sign) = match *polarity {
        "NMOS" => (SourcePolarity::Nmos, 1.),
        "PMOS" => (SourcePolarity::Pmos, -1.),
        _ => anyhow::bail!("invalid NQS polarity"),
    };
    let start = [0.85, 0.9, 0., -0.3].map(|v| sign * v);
    let rate = [0.3e9, 0.6e9, 0., 0.2e9].map(|v| sign * v);
    let model = format!(
        "LEVEL=7 TOX=10n VTH0={} U0=400 NCH=1e17 NQSMOD=1 ACNQSMOD={acnqs} CAPMOD={capmod} XPART={xpart}",
        sign * 0.5
    );
    let case = Case {
        name,
        polarity,
        temperature: temperature.parse::<f64>()? + 273.15,
        bias: start,
        instance: "L=1u W=10u",
        model: &model,
    };
    let artifact = case.compile()?;
    let metadata = artifact.artifact.metadata(&artifact.prepared)?;
    let state_row = metadata
        .deficit_row
        .context("missing transient NQS state")?;
    let n = artifact.artifact.descriptor().equations.len();
    assert_eq!(n, 5);
    let mut coordinates = start.to_vec();
    coordinates.resize(n, 0.);
    let mut buffer = PointBuffer::new(artifact.artifact.descriptor())?;
    let mut point = buffer.point();
    artifact
        .artifact
        .evaluate(&artifact.prepared, &coordinates, &mut point)?;
    let mut previous_q = point.charge[state_row];
    let mut previous_f = point.current[state_row];
    let residual = &artifact.artifact.descriptor().residual;
    let conductance = residual.conductance();
    let capacitance = residual.capacitance();
    let mut time = 0.;
    let mut state = 0.;
    for witness in witnesses {
        while time < witness.time {
            let next = (time + 0.125e-12_f64).min(witness.time);
            ensure!(next > time, "unrepresentable transient reference step");
            let half_step = (next - time) * 0.5;
            for (i, (v, dv)) in start.into_iter().zip(rate).enumerate() {
                coordinates[i] = dv.mul_add(next, v);
            }
            coordinates[state_row] = 0.;
            artifact
                .artifact
                .evaluate(&artifact.prepared, &coordinates, &mut point)?;
            let g = conductance.value(point.conductance, state_row, state_row)?;
            let c = capacitance.value(point.capacitance, state_row, state_row)?;
            // Independent trapezoidal integration of the affine deficit
            // equation. No simulator time-step implementation is reused.
            state = half_step.mul_add(-previous_f, previous_q - point.charge[state_row])
                / half_step.mul_add(g, c);
            previous_q = c.mul_add(state, point.charge[state_row]);
            previous_f = g * state;
            time = next;
        }
        coordinates[state_row] = state;
        artifact
            .artifact
            .evaluate(&artifact.prepared, &coordinates, &mut point)?;
        let state_rate = -charge_rate(
            capacitance,
            point.capacitance,
            state_row,
            &rate,
            point.current[state_row],
        )? / capacitance.value(point.capacitance, state_row, state_row)?;
        for row in 0..n {
            let current = charge_rate(
                capacitance,
                point.capacitance,
                row,
                &rate,
                point.current[row],
            )?;
            let current = capacitance
                .value(point.capacitance, row, state_row)?
                .mul_add(state_rate, current);
            let expected = witness.supply.get(row).map_or(0., |i| -i);
            close_derivative(
                current,
                expected,
                2e-10,
                1e-5,
                &format!("{name} t={:e} row={row}", witness.time),
            );
        }
    }
    Ok(())
}

#[test]
fn vendor_nqs_transient_trajectories() -> Result<()> {
    let mut coarse =
        nqs_transient_witnesses(include_str!("fixtures/ltspice-bsim3/nqs-transient-t1.tsv"))?;
    let fine =
        nqs_transient_witnesses(include_str!("fixtures/ltspice-bsim3/nqs-transient-t2.tsv"))?;
    let mut count = 0;
    for (name, samples) in fine {
        let coarse = coarse
            .remove(name)
            .context("missing coarse NQS trajectory")?;
        assert_eq!(samples.len(), 9);
        assert_eq!(coarse.len(), samples.len());
        for (a, b) in coarse.iter().zip(&samples) {
            assert_eq!(a.time.to_bits(), b.time.to_bits());
            for (a, b) in a.supply.into_iter().zip(b.supply) {
                close_derivative(a, b, 3e-11, 1e-6, name);
            }
        }
        nqs_transient_trajectory(name, &samples)?;
        count += samples.len();
    }
    ensure!(coarse.is_empty());
    assert_eq!(count, 144);
    Ok(())
}

#[test]
fn vendor_model_parameter_admission() -> Result<()> {
    let mut count = 0;
    for row in include_str!("fixtures/ltspice-bsim3/model-fields.tsv").lines() {
        let fields = row.split('\t').collect::<Vec<_>>();
        let [name, value, admission] = fields.as_slice() else {
            anyhow::bail!("invalid parameter admission witness {row}");
        };
        let model = format!("LEVEL=7 TOX=10n VTH0=.5 U0=400 NCH=1e17 {name}={value}");
        let case = Case {
            name,
            polarity: SourcePolarity::Nmos,
            temperature: 300.15,
            bias: [1., 1.2, 0., -0.2],
            instance: "L=1u W=10u",
            model: &model,
        };
        let artifact = case
            .compile()
            .with_context(|| format!("source parameter {name}={value}"))?;
        let source = artifact
            .ltspice_source
            .context("missing source diagnostic metadata")?;
        match *admission {
            "accepted" => assert!(source.ignored_model_parameters.is_empty(), "{name}"),
            "ignored" => assert_eq!(source.ignored_model_parameters, [*name], "{name}"),
            _ => anyhow::bail!("invalid admission witness {admission}"),
        }
        count += 1;
    }
    assert_eq!(count, 428);
    Ok(())
}
