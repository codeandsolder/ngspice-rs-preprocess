//! Shared artifact-level witnesses for the early BSIM3 releases.
use model_kernel_api::{
    Artifact, Point, PointBuffer, Prepared, TemperatureContext,
    ac::AcPoint,
    batch::{BatchOutput, LaneUpdate, PreparedTile},
    noise::{Sink, Source},
    residual::AbsoluteTolerance,
    taylor::{MAX_ORDER, TaylorBuffer, TaylorInput},
};
use model_kernel_bsim::bsim3_early::{EarlyKernel, EarlyModel};
pub type TestResult<T = ()> = Result<T, Box<dyn std::error::Error>>;

pub fn close(actual: f64, expected: f64, relative: f64, absolute: f64) {
    assert!(
        (actual - expected).abs() <= relative.mul_add(actual.abs().max(expected.abs()), absolute),
        "{actual:.17e} != {expected:.17e}"
    );
}

#[derive(Debug, PartialEq)]
pub struct Sample {
    pub f: Vec<f64>,
    pub q: Vec<f64>,
    pub df: Vec<f64>,
    pub dq: Vec<f64>,
}
pub fn sample<M: EarlyModel>(
    artifact: &Artifact<EarlyKernel<M>>,
    prepared: &Prepared<EarlyKernel<M>>,
    coordinates: &[f64],
) -> TestResult<Sample> {
    let mut buffer = PointBuffer::new(artifact.descriptor())?;
    let out = &mut buffer.point();
    artifact.evaluate(prepared, coordinates, out)?;
    Ok(Sample {
        f: out.current.to_vec(),
        q: out.charge.to_vec(),
        df: out.conductance.to_vec(),
        dq: out.capacitance.to_vec(),
    })
}
/// Electrical-only early BSIM3 releases use absolute material temperature,
/// independently of the common thermal reference. Rebinding the same
/// absolute temperature must preserve the complete constitutive point.
pub fn check_temperature_context<M: EarlyModel>(
    artifact: &std::sync::Arc<Artifact<EarlyKernel<M>>>,
    values: &[f64],
    coordinates: &[f64],
) -> TestResult {
    let relative = TemperatureContext {
        reference_kelvin: 300.15,
        ambient_rise: 30.,
    };
    let absolute = TemperatureContext::uniform(relative.ambient_kelvin());
    let a = artifact.prepare(values, relative)?;
    let b = artifact.prepare(values, absolute)?;
    assert_eq!(
        sample(artifact, &a, coordinates)?,
        sample(artifact, &b, coordinates)?
    );
    let invalid = TemperatureContext {
        reference_kelvin: -1.,
        ambient_rise: 331.15,
    };
    assert!(artifact.prepare(values, invalid).is_err());
    check_batch_candidates(artifact, values, coordinates, relative, absolute)
}

#[derive(Debug, PartialEq)]
struct BitPoint {
    fields: [Vec<u64>; 5],
    tolerances: Vec<AbsoluteTolerance>,
}

impl BitPoint {
    fn new(point: &Point<'_>) -> Self {
        Self {
            fields: [
                &*point.current,
                &*point.charge,
                &*point.conductance,
                &*point.capacitance,
                &*point.residual.values,
            ]
            .map(|values| values.iter().map(|value| value.to_bits()).collect()),
            tolerances: point.residual.tolerances.to_vec(),
        }
    }
}

/// Qualify both preparation representations against the same immutable
/// artifact, including physical contributions and transactional lane updates.
fn check_batch_candidates<M: EarlyModel>(
    artifact: &std::sync::Arc<Artifact<EarlyKernel<M>>>,
    values: &[f64],
    coordinates: &[f64],
    relative: TemperatureContext,
    absolute: TemperatureContext,
) -> TestResult {
    let descriptor = artifact.descriptor();
    let mut tile = PreparedTile::new(artifact, &[(values, relative), (values, absolute)])?;
    let x = [coordinates, coordinates].concat();
    let mut out = BatchOutput::new(descriptor, 2)?;
    tile.evaluate(&x, &mut out)?;
    let before = BitPoint::new(&out.point(0)?);
    assert_eq!(BitPoint::new(&out.point(1)?), before);
    let mut changed = values.to_vec();
    let length = descriptor
        .parameters
        .iter()
        .position(|p| p.name == "l")
        .ok_or("length parameter")?;
    changed[length] *= 1.1;
    let temperature = TemperatureContext {
        reference_kelvin: relative.reference_kelvin,
        ambient_rise: relative.ambient_rise + 20.,
    };
    let mut invalid = changed.clone();
    invalid[length] = -1.;
    let updates = [
        LaneUpdate {
            lane: 0,
            values: &changed,
            temperature,
        },
        LaneUpdate {
            lane: 1,
            values: &invalid,
            temperature,
        },
    ];
    assert!(tile.stage_replacements(artifact, &updates).is_err());
    tile.evaluate(&x, &mut out)?;
    for lane in 0..2 {
        assert_eq!(BitPoint::new(&out.point(lane)?), before);
    }
    drop(tile.stage_replacements(artifact, &updates[..1])?);
    tile.evaluate(&x, &mut out)?;
    for lane in 0..2 {
        assert_eq!(BitPoint::new(&out.point(lane)?), before);
    }
    tile.stage_replacements(artifact, &updates[..1])?.commit();
    tile.evaluate(&x, &mut out)?;
    let candidate = artifact.prepare(&changed, temperature)?;
    let mut scalar = PointBuffer::new(descriptor)?;
    artifact.evaluate(&candidate, coordinates, &mut scalar.point())?;
    let after = BitPoint::new(&scalar.point());
    assert_ne!(after, before);
    assert_eq!(BitPoint::new(&out.point(0)?), after);
    assert_eq!(BitPoint::new(&out.point(1)?), before);
    Ok(())
}

#[derive(Default)]
pub struct Noise(pub Vec<String>);
impl Sink for Noise {
    fn push(&mut self, source: Source<'_>) -> model_kernel_api::Result<()> {
        assert!(source.density.is_finite() && source.density >= 0.);
        self.0.push(source.name.into());
        Ok(())
    }
}

pub fn check_derivatives<M: EarlyModel>(
    artifact: &Artifact<EarlyKernel<M>>,
    prepared: &Prepared<EarlyKernel<M>>,
    coordinates: &[f64],
) -> TestResult {
    let base = sample(artifact, prepared, coordinates)?;
    let width = coordinates.len();
    let mut germ = coordinates.to_vec();
    let slope: Vec<_> = (0..width)
        .map(|row| f64::from(u32::try_from(row).unwrap_or_default() + 1) * 1e-4)
        .collect();
    germ.extend(&slope);
    germ.resize(width * (MAX_ORDER + 1), 0.);
    let mut buffer = TaylorBuffer::new(width, MAX_ORDER)?;
    let out = &mut buffer.point();
    artifact
        .evaluate_taylor(
            prepared,
            TaylorInput {
                order: MAX_ORDER,
                coefficients: &germ,
            },
            out,
        )
        .map_err(|error| format!("Taylor germ {coordinates:?}: {error}"))?;
    for row in 0..width {
        close(out.current[row], base.f[row], 1e-13, 1e-24);
        close(out.charge[row], base.q[row], 1e-13, 1e-27);
        let df = base.df[row * width..(row + 1) * width]
            .iter()
            .zip(&slope)
            .map(|(d, s)| d * s)
            .sum();
        let dq = base.dq[row * width..(row + 1) * width]
            .iter()
            .zip(&slope)
            .map(|(d, s)| d * s)
            .sum();
        close(out.current[width + row], df, 1e-10, 1e-19);
        close(out.charge[width + row], dq, 1e-10, 1e-26);
    }
    for t in [-0.5_f64, 0.5] {
        let shifted: Vec<_> = coordinates
            .iter()
            .zip(&slope)
            .map(|(&v, &dv)| dv.mul_add(t, v))
            .collect();
        let expected = sample(artifact, prepared, &shifted)?;
        for (series, scalar, stride, absolute) in [
            (&*out.current, &expected.f, width, 1e-20),
            (&*out.charge, &expected.q, width, 1e-26),
            (&*out.conductance, &expected.df, width * width, 1e-16),
            (&*out.capacitance, &expected.dq, width * width, 1e-24),
        ] {
            for (slot, &value) in scalar.iter().enumerate() {
                let evaluated = (0..=MAX_ORDER).rev().fold(0., |acc: f64, degree| {
                    acc.mul_add(t, series[degree * stride + slot])
                });
                close(evaluated, value, 2e-9, absolute);
            }
        }
    }
    let equilibrium = artifact.metadata(prepared)?.deficit_row.map_or_else(
        || coordinates.to_vec(),
        |row| {
            let mut bias = coordinates.to_vec();
            bias[row] = 0.;
            bias
        },
    );
    let equilibrium_point = sample(artifact, prepared, &equilibrium)?;
    let omega = 1e9;
    let mut real = vec![0.; width * width];
    let mut imaginary = real.clone();
    artifact.evaluate_ac(
        prepared,
        coordinates,
        omega,
        &mut AcPoint {
            real: &mut real,
            imaginary: &mut imaginary,
        },
    )?;
    for (index, (r, i)) in real.into_iter().zip(imaginary).enumerate() {
        close(r, equilibrium_point.df[index], 1e-13, 1e-24);
        close(i, omega * equilibrium_point.dq[index], 1e-13, 1e-24);
    }
    Ok(())
}

pub fn check_hidden_trajectory<M: EarlyModel>(
    fixtures: [(bool, &str); 2],
    compile: impl Fn(
        &[f64],
        bool,
    ) -> TestResult<(
        std::sync::Arc<Artifact<EarlyKernel<M>>>,
        Prepared<EarlyKernel<M>>,
    )>,
    state_scale: f64,
) -> TestResult {
    for (diffusion, fixture) in fixtures {
        let rows = reference_rows(fixture)?;
        let (ramps, remainder) = rows.as_chunks::<7>();
        assert_eq!(remainder.len(), 0);
        for ramp in ramps {
            let first = &ramp[0];
            if first[2] == 0. {
                continue;
            }
            let (artifact, prepared) = compile(first, diffusion)?;
            let mut voltage = first[6..10].to_vec();
            for (v, rate) in voltage.iter_mut().zip(&first[10..14]) {
                *v -= rate * first[5];
            }
            voltage.push(0.);
            let mut time = 0.;
            let mut state = 0.;
            let initial = sample(&artifact, &prepared, &voltage)?;
            let mut previous_q = initial.q[4];
            let mut previous_f = initial.f[4];
            for row in ramp {
                for next in std::iter::successors(
                    (time < row[5]).then(|| (time + 0.25e-12_f64).min(row[5])),
                    |&t| (t < row[5]).then(|| (t + 0.25e-12_f64).min(row[5])),
                ) {
                    for (i, v) in voltage[..4].iter_mut().enumerate() {
                        *v = row[10 + i].mul_add(next - row[5], row[6 + i]);
                    }
                    voltage[4] = 0.;
                    let point = sample(&artifact, &prepared, &voltage)?;
                    let half_step = (next - time) * 0.5;
                    let g = point.df[24];
                    let c = point.dq[24];
                    state = half_step.mul_add(-previous_f, previous_q - point.q[4])
                        / half_step.mul_add(g, c);
                    previous_q = c.mul_add(state, point.q[4]);
                    previous_f = g * state;
                    time = next;
                }
                close(state * state_scale, row[14], 5e-6, 1e-21);
            }
        }
    }
    Ok(())
}

pub fn reference_rows(data: &str) -> TestResult<Vec<Vec<f64>>> {
    Ok(data
        .lines()
        .filter(|line| !line.starts_with('#') && !line.trim().is_empty())
        .map(|line| line.split_whitespace().map(str::parse::<f64>).collect())
        .collect::<Result<_, _>>()?)
}
