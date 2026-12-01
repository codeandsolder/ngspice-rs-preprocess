//! Reproducible validation-only and batch/scalar overhead measurements.
//! This intentionally uses a cheap linear residual so the interface work is
//! not hidden by nonlinear constitutive evaluation.
use std::{hint::black_box, time::Instant};

use model_kernel_api::{
    ABI_VERSION, Artifact, Binding, Capability, Descriptor, Equation, EquationKind, Error, Kernel,
    Point, PointBuffer, Result, TemperatureContext,
    batch::{BatchOutput, PreparedTile},
    residual::{AbsoluteTolerance, Layout},
    taylor::TaylorCapability,
    trial::TrialCapabilities,
};

#[derive(Debug)]
struct LinearProbe {
    matrix: Vec<f64>,
    tolerances: Vec<AbsoluteTolerance>,
}

impl Kernel for LinearProbe {
    type Prepared = ();

    fn prepare(&self, _: &[f64], _: TemperatureContext) -> Result<()> {
        Ok(())
    }

    fn evaluate(&self, (): &(), _: &[f64], out: &mut Point<'_>) -> Result<()> {
        out.current.fill(0.);
        out.charge.fill(0.);
        out.conductance.copy_from_slice(&self.matrix);
        out.capacitance.copy_from_slice(&self.matrix);
        out.residual.tolerances.copy_from_slice(&self.tolerances);
        Ok(())
    }
}

fn probe(width: usize, mixed: bool) -> Result<(Descriptor, LinearProbe)> {
    let equations: Vec<_> = (0..width)
        .map(|row| Equation {
            name: format!("x{row}"),
            kind: if mixed && row % 3 == 2 {
                EquationKind::Thermal
            } else {
                EquationKind::Electrical
            },
            binding: Binding::Hidden,
        })
        .collect();
    let mut matrix = vec![0.; width * width];
    let mut tolerances = Vec::new();
    let electrical: Vec<_> = equations
        .iter()
        .enumerate()
        .filter_map(|(i, e)| (e.kind == EquationKind::Electrical).then_some(i))
        .collect();
    for &row in &electrical {
        for &column in &electrical {
            matrix[row * width + column] = if row == column {
                f64::from(
                    u32::try_from(electrical.len() - 1)
                        .map_err(|_| Error::Shape("profile width"))?,
                )
            } else {
                -1.
            };
        }
    }
    for (row, equation) in equations.iter().enumerate() {
        let tolerance = if equation.kind == EquationKind::Electrical {
            AbsoluteTolerance::KCL
        } else {
            matrix[row * width + row] = 1.;
            AbsoluteTolerance::Physical { floor: 0. }
        };
        tolerances.push(tolerance);
    }
    let residual = Layout::dense(&equations, Vec::new(), false)?;
    Ok((
        Descriptor {
            family: "validation_probe".into(),
            fingerprint: [1; 16],
            abi: ABI_VERSION,
            equations,
            residual,
            parameters: Vec::new(),
            charge: Capability::Computed,
            noise: Capability::Unavailable,
            taylor: TaylorCapability::Unavailable,
            trial: TrialCapabilities::ENGINE,
        },
        LinearProbe { matrix, tolerances },
    ))
}

// Linux's scheduler runtime excludes time spent descheduled. Use it for
// profiling on shared build workers; retain wall time on other platforms.
fn scheduler_ns() -> Option<u64> {
    std::fs::read_to_string("/proc/thread-self/schedstat")
        .ok()?
        .split_whitespace()
        .next()?
        .parse()
        .ok()
}

fn measure(count: u32, mut operation: impl FnMut() -> Result<()>) -> Result<f64> {
    for _ in 0..256 {
        operation()?;
    }
    let started = Instant::now();
    let cpu_start = scheduler_ns();
    for _ in 0..count {
        operation()?;
    }
    let elapsed = started.elapsed().as_secs_f64() * 1e9;
    let cpu = cpu_start.zip(scheduler_ns()).and_then(|(start, end)| {
        let ns = end.checked_sub(start)?;
        // The individual measurement must be short enough for exact
        // conversion to a double; these loops run for milliseconds.
        Some(f64::from(u32::try_from(ns).ok()?))
    });
    Ok(cpu.unwrap_or(elapsed) / f64::from(count))
}

#[test]
#[ignore = "on-demand release-mode prepared output overhead benchmark"]
fn profile_dense_and_mixed_equation_validation() -> Result<()> {
    const LANES: usize = 32;
    eprintln!(
        "timing={}",
        if scheduler_ns().is_some() {
            "thread CPU"
        } else {
            "wall"
        }
    );
    for width in [2, 4, 7, 10, 16, 64] {
        for mixed in [false, true] {
            let (descriptor, kernel) = probe(width, mixed)?;
            let artifact = Artifact::new(descriptor, kernel)?;
            let candidate = artifact.prepare(&[], TemperatureContext::uniform(300.))?;
            let x = vec![0.; width];
            let mut buffer = PointBuffer::new(artifact.descriptor())?;
            artifact.evaluate(&candidate, &x, &mut buffer.point())?;
            let count = if width >= 32 { 20_000 } else { 200_000 };
            let validate = measure(count, || {
                black_box(buffer.point()).validate(black_box(artifact.descriptor()))
            })?;
            let evaluate = measure(count, || {
                artifact.evaluate(
                    black_box(&candidate),
                    black_box(&x),
                    &mut black_box(buffer.point()),
                )
            })?;
            let tile = PreparedTile::new(
                &artifact,
                &[(&[] as &[f64], TemperatureContext::uniform(300.)); LANES],
            )?;
            let coordinates = vec![0.; width * LANES];
            let mut out = BatchOutput::new(artifact.descriptor(), LANES)?;
            let batch = measure(count / 32, || {
                tile.evaluate(black_box(&coordinates), black_box(&mut out))
            })? / 32.;
            eprintln!(
                "width={width} mixed={mixed}: validate={validate:.1} ns, scalar={evaluate:.1} ns, tile={batch:.1} ns/lane"
            );
        }
    }
    Ok(())
}
