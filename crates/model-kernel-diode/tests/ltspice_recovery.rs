//! Independent `LTspice` 24.0.12 terminal witnesses. A dense complex reduction
//! of the ABI Jacobian treats the hidden current states as general unknowns.
#[path = "support/sparse.rs"]
mod sparse;

use model_kernel_api::TemperatureContext as Temp;
use model_kernel_api::{
    Artifact, Binding, EquationKind, PointBuffer, Prepared,
    noise::{Injection, Sink, Source},
};
use model_kernel_diode::{
    artifact::ltspice::{SemiconductorKernel, artifact},
    compile_ltspice,
    ltspice_semiconductor::{Instance, SourceModel},
};
use std::{collections::BTreeMap, sync::Arc};

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

#[derive(Clone, Copy, Debug, Default)]
struct Complex {
    re: f64,
    im: f64,
}

impl Complex {
    const fn new(re: f64, im: f64) -> Self {
        Self { re, im }
    }
    fn norm(self) -> f64 {
        self.re.hypot(self.im)
    }
    fn add(self, b: Self) -> Self {
        Self::new(self.re + b.re, self.im + b.im)
    }
    fn sub(self, b: Self) -> Self {
        Self::new(self.re - b.re, self.im - b.im)
    }
    fn mul(self, b: Self) -> Self {
        Self::new(
            self.re.mul_add(b.re, -self.im * b.im),
            self.re.mul_add(b.im, self.im * b.re),
        )
    }
    fn div(self, b: Self) -> Self {
        let d = b.re.mul_add(b.re, b.im * b.im);
        Self::new(
            self.re.mul_add(b.re, self.im * b.im) / d,
            self.im.mul_add(b.re, -self.re * b.im) / d,
        )
    }
    const fn neg(self) -> Self {
        Self::new(-self.re, -self.im)
    }
}

// Test-only general pivoted elimination, independent of the family law.
fn solve(mut a: Vec<Vec<Complex>>, mut rhs: Vec<Complex>) -> Result<Vec<Complex>> {
    let n = rhs.len();
    for i in 0..n {
        let pivot = (i..n)
            .max_by(|&x, &y| a[x][i].norm().total_cmp(&a[y][i].norm()))
            .ok_or("missing pivot")?;
        if a[pivot][i].norm() == 0. {
            return Err("singular hidden matrix".into());
        }
        a.swap(i, pivot);
        rhs.swap(i, pivot);
        for j in i + 1..n {
            let m = a[j][i].div(a[i][i]);
            for k in i + 1..n {
                a[j][k] = a[j][k].sub(m.mul(a[i][k]));
            }
            rhs[j] = rhs[j].sub(m.mul(rhs[i]));
        }
    }
    let mut result = vec![Complex::default(); n];
    for i in (0..n).rev() {
        let sum = (i + 1..n).fold(rhs[i], |r, j| r.sub(a[i][j].mul(result[j])));
        result[i] = sum.div(a[i][i]);
    }
    Ok(result)
}

struct Circuit {
    artifact: Arc<Artifact<SemiconductorKernel>>,
    candidate: Prepared<SemiconductorKernel>,
    point: PointBuffer,
    coordinates: Vec<f64>,
}

impl Circuit {
    fn new(model: &SourceModel, instance: Instance) -> Result<Self> {
        let artifact = artifact(model, instance, true, [90; 16])?;
        let values = artifact
            .descriptor()
            .parameters
            .iter()
            .map(|p| p.default)
            .collect::<Vec<_>>();
        let candidate = artifact.prepare(&values, Temp::uniform(300.15))?;
        let width = artifact.descriptor().equations.len();
        let point = PointBuffer::new(artifact.descriptor())?;
        Ok(Self {
            artifact,
            candidate,
            point,
            coordinates: vec![0.; width],
        })
    }

    fn eval(&mut self) -> Result<()> {
        self.artifact
            .evaluate(&self.candidate, &self.coordinates, &mut self.point.point())?;
        Ok(())
    }

    fn jacobian(&mut self, frequency: f64) -> Result<Vec<Vec<Complex>>> {
        self.eval()?;
        let p = self.point.point();
        let n = self.coordinates.len();
        let omega = std::f64::consts::TAU * frequency;
        let layout = &self.artifact.descriptor().residual;
        let g = sparse::dense(layout.conductance(), p.conductance);
        let c = sparse::dense(layout.capacitance(), p.capacitance);
        Ok((0..n)
            .map(|row| {
                (0..n)
                    .map(|col| Complex::new(g[row * n + col], omega * c[row * n + col]))
                    .collect()
            })
            .collect())
    }

    fn bias(&mut self, voltage: f64) -> Result<()> {
        self.coordinates[0] = voltage;
        let n = self.coordinates.len();
        for _ in 0..100 {
            self.eval()?;
            let point = self.point.point();
            let rhs = point.current[2..]
                .iter()
                .map(|&v| Complex::new(-v, 0.))
                .collect();
            let g = sparse::dense(
                self.artifact.descriptor().residual.conductance(),
                point.conductance,
            );
            let a = (2..n)
                .map(|row| {
                    (2..n)
                        .map(|col| Complex::new(g[row * n + col], 0.))
                        .collect()
                })
                .collect();
            let delta = solve(a, rhs)?;
            let max = delta.iter().map(|v| v.norm()).fold(0., f64::max);
            for (x, d) in self.coordinates[2..].iter_mut().zip(delta) {
                *x += d.re;
            }
            if max < 1e-15 {
                self.eval()?;
                return Ok(());
            }
        }
        Err("reference Newton did not converge".into())
    }

    fn hidden_response(matrix: &[Vec<Complex>], rhs: Vec<Complex>) -> Result<Vec<Complex>> {
        solve(
            matrix[2..].iter().map(|row| row[2..].to_vec()).collect(),
            rhs,
        )
    }

    fn admittance(&mut self, frequency: f64) -> Result<Complex> {
        let y = self.jacobian(frequency)?;
        let hidden = Self::hidden_response(&y, y[2..].iter().map(|row| row[0].neg()).collect())?;
        Ok(y[0][2..]
            .iter()
            .zip(hidden)
            .fold(y[0][0], |sum, (&coef, x)| sum.add(coef.mul(x))))
    }

    fn noise(&mut self, frequency: f64) -> Result<[f64; 3]> {
        #[derive(Default)]
        struct Sources(Vec<(String, f64, Vec<Injection>)>);
        impl Sink for Sources {
            fn push(&mut self, source: Source<'_>) -> model_kernel_api::Result<()> {
                self.0.push((
                    source.name.to_owned(),
                    source.density,
                    source.injections.to_vec(),
                ));
                Ok(())
            }
        }
        let y = self.jacobian(frequency)?;
        let mut sources = Sources::default();
        self.artifact.evaluate_noise(
            &self.candidate,
            &self.coordinates,
            frequency,
            &mut sources,
        )?;
        let mut power = [0.; 3];
        for (name, density, injections) in sources.0 {
            let mut rhs = vec![Complex::default(); y.len()];
            for i in injections {
                rhs[i.row] = rhs[i.row].add(Complex::new(i.re, i.im));
            }
            let hidden = Self::hidden_response(&y, rhs[2..].to_vec())?;
            let terminal = y[0][2..]
                .iter()
                .zip(hidden)
                .fold(rhs[0], |sum, (&coef, x)| sum.sub(coef.mul(x)));
            let category = if name.ends_with("_series") {
                0
            } else if name.ends_with("_shot") {
                1
            } else if name.ends_with("_flicker") {
                2
            } else {
                return Err(format!("unknown source {name}").into());
            };
            power[category] = density.mul_add(terminal.norm().powi(2), power[category]);
        }
        Ok(power.map(f64::sqrt))
    }
}

fn near(actual: f64, expected: f64, abs: f64, rel: f64, label: &str) -> Result<()> {
    if (actual - expected).abs() > rel.mul_add(expected.abs(), abs) {
        return Err(format!("{label}: {actual:.17e} != {expected:.17e}").into());
    }
    Ok(())
}

#[test]
fn active_recovery_floor_geometry_and_temperature() -> Result<()> {
    let mut circuits = BTreeMap::new();
    let mut samples = 0;
    for row in include_str!("fixtures/ltspice/vp-floor.tsv")
        .lines()
        .skip(1)
    {
        let (id, data) = row.split_once('\t').ok_or("missing floor case ID")?;
        let id: usize = id.parse()?;
        let v = data
            .split('\t')
            .map(str::parse::<f64>)
            .collect::<std::result::Result<Vec<_>, _>>()?;
        let &[
            area,
            multiplier,
            series,
            rs,
            rsw,
            isw,
            temperature,
            trs,
            frequency,
            real,
            imaginary,
        ] = v.as_slice()
        else {
            return Err("floor witness shape".into());
        };
        if let std::collections::btree_map::Entry::Vacant(slot) = circuits.entry(id) {
            let model = compile_ltspice([
                ("is", 1e-30),
                ("n", 1.5),
                ("tt", 5e-9),
                ("vp", 0.5),
                ("rs", rs),
                ("trs1", trs),
                ("isw", isw),
                ("ns", 2.),
                ("perim", 2.),
                ("rsw", rsw),
            ])?;
            let mut circuit = Circuit::new(
                &model,
                Instance {
                    area,
                    multiplier,
                    series,
                    temperature: temperature + 273.15,
                    gmin: 1e-3,
                    ..Instance::default()
                },
            )?;
            circuit.bias(0.3)?;
            slot.insert(circuit);
        }
        let actual = circuits
            .get_mut(&id)
            .ok_or("missing circuit")?
            .admittance(frequency)?;
        let expected = Complex::new(real, imaginary);
        // Independent vendor tiny-series conductance subtracts nearly equal
        // current terms: 0 and 1 micro-ohm traces agree bitwise, but differ
        // up to 3.9e-7 from the independently evaluated normalized law.
        let tolerance = if rs <= 1e-6 { 5e-7 } else { 2e-10 };
        near(
            actual.sub(expected).norm(),
            0.,
            tolerance * expected.norm(),
            0.,
            &format!("case {id}, {frequency} Hz: {actual:?} vs {expected:?}"),
        )?;
        samples += 1;
    }
    assert_eq!(samples, 864);
    assert_eq!(circuits.len(), 216);
    Ok(())
}

#[test]
fn recovery_derivatives_and_immutable_candidates() -> Result<()> {
    let model = compile_ltspice([
        ("is", 1e-12),
        ("n", 1.5),
        ("rs", 0.1),
        ("tt", 5e-9),
        ("vp", 0.5),
        ("cjo", 1e-9),
        ("isw", 1e-10),
        ("ns", 2.),
        ("perim", 2.),
        ("rsw", 0.2),
        ("cjsw", 0.4e-9),
        ("kf", 1e-12),
    ])?;
    for area in [0.5, 1., 2.] {
        let mut circuit = Circuit::new(
            &model,
            Instance {
                area,
                ..Instance::default()
            },
        )?;
        let equations = &circuit.artifact.descriptor().equations;
        assert_eq!(equations.len(), 5);
        assert_eq!(
            equations
                .iter()
                .filter(|e| e.kind == EquationKind::Internal && e.binding == Binding::Hidden)
                .count(),
            2
        );
        circuit.bias(0.7)?;
        let origin = circuit.coordinates.clone();
        let p = circuit.point.point();
        let layout = &circuit.artifact.descriptor().residual;
        let jacobian = sparse::dense(layout.conductance(), p.conductance);
        let storage = sparse::dense(layout.capacitance(), p.capacitance);
        let residual = p.current.to_vec();
        let charge = p.charge.to_vec();
        let n = origin.len();
        for col in 0..n {
            let h = 1e-7;
            circuit.coordinates[col] = origin[col] + h;
            circuit.eval()?;
            let p = circuit.point.point();
            let plus = p.current.to_vec();
            let plus_q = p.charge.to_vec();
            circuit.coordinates[col] = origin[col] - h;
            circuit.eval()?;
            let p = circuit.point.point();
            for row in 0..n {
                near(
                    (plus[row] - p.current[row]) / (2. * h),
                    jacobian[row * n + col],
                    2e-9,
                    3e-6,
                    "F derivative",
                )?;
                near(
                    (plus_q[row] - p.charge[row]) / (2. * h),
                    storage[row * n + col],
                    2e-17,
                    3e-6,
                    "Q derivative",
                )?;
            }
            circuit.coordinates[col] = origin[col];
        }
        circuit.eval()?;
        assert_eq!(circuit.point.point().current, residual);
        assert_eq!(circuit.point.point().charge, charge);
        let noise = circuit.noise(1e8)?;
        assert!(noise.iter().all(|value| value.is_finite() && *value >= 0.));
        assert!(noise.iter().all(|value| *value > 0.));
        let mut slots = circuit
            .artifact
            .descriptor()
            .parameters
            .iter()
            .map(|p| p.default)
            .collect::<Vec<_>>();
        slots[0] = 0.;
        assert!(
            circuit
                .artifact
                .prepare(&slots, Temp::uniform(300.15))
                .is_err()
        );
    }
    Ok(())
}

#[test]
fn active_recovery_uses_physical_dc_current_scale_at_small_area() -> Result<()> {
    use model_kernel_api::residual::Incidence;
    let model = compile_ltspice([("vp", 0.5), ("tt", 5e-9), ("rs", 1.)])?;
    let mut circuit = Circuit::new(
        &model,
        Instance {
            area: 1e-9,
            ..Instance::default()
        },
    )?;
    assert_eq!(circuit.coordinates.len(), 4);
    circuit
        .coordinates
        .copy_from_slice(&[0.7, 0., 1e-12, 1e-12]);
    circuit.eval()?;
    let point = circuit.point.point();
    let electrical = circuit
        .artifact
        .descriptor()
        .residual
        .terms()
        .iter()
        .zip(point.residual.values.iter())
        .filter_map(|(incidence, &value)| (*incidence == Incidence::branch(0, 1)).then_some(value))
        .collect::<Vec<_>>();
    assert_eq!(electrical, [1e-12, 0.]);
    near(point.current[0], 1e-12, 0., 1e-15, "terminal current")?;
    Ok(())
}

#[test]
fn inactive_recovery_preserves_static_topology() -> Result<()> {
    for (vp, tt, area, multiplier) in [
        (0., 5e-9, 1., 1.),
        (0.5, 0., 1., 1.),
        (0.5, 5e-9, 0., 1.),
        (0.5, 5e-9, 1., 0.),
    ] {
        let model = compile_ltspice([("vp", vp), ("tt", tt)])?;
        let instance = Instance {
            area,
            multiplier,
            ..Instance::default()
        };
        let circuit = Circuit::new(&model, instance)?;
        assert!(
            circuit
                .artifact
                .descriptor()
                .equations
                .iter()
                .all(|e| e.kind != EquationKind::Internal)
        );
    }
    Ok(())
}

#[test]
fn active_recovery_noise_components() -> Result<()> {
    let mut circuits = BTreeMap::new();
    let mut samples = 0;
    for row in include_str!("fixtures/ltspice/vp-noise.tsv")
        .lines()
        .skip(1)
    {
        let (name, data) = row.split_once('\t').ok_or("noise case name")?;
        let data = data
            .split('\t')
            .map(str::parse::<f64>)
            .collect::<std::result::Result<Vec<_>, _>>()?;
        let &[
            area,
            multiplier,
            series,
            bias,
            rs,
            vp,
            kf,
            perimeter,
            rsw,
            gmin,
            frequency,
            thermal,
            shot,
            flicker,
        ] = data.as_slice()
        else {
            return Err("noise witness shape".into());
        };
        if let std::collections::btree_map::Entry::Vacant(slot) = circuits.entry(name) {
            let model = compile_ltspice([
                ("is", 1e-12),
                ("n", 1.5),
                ("tt", 5e-9),
                ("vp", vp),
                ("rs", rs),
                ("cjo", 1e-9),
                ("vj", 0.8),
                ("m", 0.4),
                ("kf", kf),
                ("af", 1.),
                ("isw", 1e-10),
                ("ns", 2.),
                ("perim", perimeter),
                ("rsw", rsw),
                ("cjsw", 0.4e-9),
                ("vjsw", 0.7),
                ("mjsw", 0.4),
            ])?;
            let mut circuit = Circuit::new(
                &model,
                Instance {
                    area,
                    multiplier,
                    series,
                    gmin,
                    ..Instance::default()
                },
            )?;
            circuit.bias(bias)?;
            slot.insert(circuit);
        }
        let actual = circuits
            .get_mut(name)
            .ok_or("missing noise circuit")?
            .noise(frequency)?;
        for (i, (a, b)) in actual.into_iter().zip([thermal, shot, flicker]).enumerate() {
            near(
                a,
                b,
                1e-20,
                2e-6,
                &format!("{name} {frequency} Hz component {i}"),
            )?;
            samples += 1;
        }
    }
    assert_eq!(samples, 17 * 25 * 3);
    Ok(())
}

// Integrate only the public F/Q/J ABI, with a trapezoidal companion derived
// independently of the production simulator. Source corners are exact stops.
const WAVE: [(f64, f64); 8] = [
    (0., 0.3),
    (20e-9, 0.3),
    (60e-9, 0.9),
    (100e-9, 0.9),
    (120e-9, -0.2),
    (180e-9, -0.2),
    (220e-9, 0.6),
    (300e-9, 0.6),
];

fn drive(t: f64) -> f64 {
    for pair in WAVE.windows(2) {
        let [(t0, v0), (t1, v1)] = pair else { continue };
        if t <= *t1 {
            return ((t - t0) / (t1 - t0)).mul_add(v1 - v0, *v0);
        }
    }
    0.6
}

impl Circuit {
    fn transient_step(&mut self, time: f64, dt: f64) -> Result<()> {
        let point = self.point.point();
        let alpha = 2. / dt;
        let old_f = [point.current[2], point.current[3]];
        let old_q = [point.charge[2], point.charge[3]];
        self.coordinates[0] = drive(time);
        for _ in 0..32 {
            self.eval()?;
            let point = self.point.point();
            let residual = [0, 1].map(|i| {
                alpha.mul_add(
                    point.charge[i + 2] - old_q[i],
                    point.current[i + 2] + old_f[i],
                )
            });
            let layout = &self.artifact.descriptor().residual;
            let conductance = sparse::dense(layout.conductance(), point.conductance);
            let capacitance = sparse::dense(layout.capacitance(), point.capacitance);
            let a = alpha.mul_add(capacitance[10], conductance[10]);
            let b = alpha.mul_add(capacitance[11], conductance[11]);
            let c = alpha.mul_add(capacitance[14], conductance[14]);
            let d = alpha.mul_add(capacitance[15], conductance[15]);
            let det = a.mul_add(d, -b * c);
            let dr = (-residual[0]).mul_add(d, b * residual[1]) / det;
            let dz = c.mul_add(residual[0], -a * residual[1]) / det;
            self.coordinates[2] += dr;
            self.coordinates[3] += dz;
            if dr.abs().max(dz.abs()) <= 2e-13 {
                self.eval()?;
                return Ok(());
            }
        }
        Err(format!("transient Newton failed at {time:e}").into())
    }
}

#[test]
fn active_recovery_transient_storage() -> Result<()> {
    let mut groups = BTreeMap::<(bool, bool, bool), Vec<[f64; 3]>>::new();
    for line in include_str!("fixtures/ltspice/vp-transient.tsv")
        .lines()
        .skip(1)
    {
        let row = line
            .split('\t')
            .map(str::parse::<f64>)
            .collect::<std::result::Result<Vec<_>, _>>()?;
        let &[uic, area, side, t, v, current] = row.as_slice() else {
            return Err("transient witness shape".into());
        };
        groups
            .entry((uic != 0., area > 1., side != 0.))
            .or_default()
            .push([t, v, current]);
    }
    assert_eq!(groups.len(), 8);
    let mut count = 0;
    for ((uic, large, side), rows) in groups {
        let area = if large { 2. } else { 0.5 };
        let model = compile_ltspice([
            ("is", 1e-12),
            ("n", 1.5),
            ("tt", 5e-9),
            ("vp", 0.5),
            ("rs", 0.1),
            ("cjo", 1e-9),
            ("vj", 0.8),
            ("m", 0.4),
            ("isw", 1e-10),
            ("ns", 2.),
            ("perim", if side { 2. } else { 0. }),
            ("cjsw", 0.4e-9),
            ("vjsw", 0.7),
            ("mjsw", 0.4),
        ])?;
        let mut circuit = Circuit::new(
            &model,
            Instance {
                area,
                ..Instance::default()
            },
        )?;
        assert_eq!(circuit.coordinates.len(), 4);
        if uic {
            // Right limit of the ideal drive step: intrinsic voltage and
            // filtered current remain zero; the algebraic core current jumps.
            circuit.coordinates[0] = drive(0.);
            circuit.coordinates[2] = drive(0.) * area / 0.1;
            circuit.eval()?;
        } else {
            circuit.bias(drive(0.))?;
        }
        let mut time = 0.;
        let mut max_error = 0_f64;
        for [target, voltage, expected] in rows {
            if uic && target == 0. {
                continue;
            }
            loop {
                if time >= target {
                    break;
                }
                let corner = WAVE
                    .iter()
                    .map(|(t, _)| *t)
                    .find(|t| *t > time)
                    .unwrap_or(target);
                let next = (time + 1e-12).min(corner).min(target);
                if next <= time {
                    return Err("nonrepresentable transient reference step".into());
                }
                circuit.transient_step(next, next - time)?;
                time = next;
            }
            near(drive(target), voltage, 1e-12, 0., "reference drive")?;
            let actual = circuit.point.point().current[0];
            max_error = max_error.max((actual - expected).abs());
            near(
                actual,
                expected,
                1e-7,
                1e-5,
                &format!("UIC={uic} area={area} side={side} t={target:e}"),
            )?;
            count += 1;
        }
        eprintln!("UIC={uic} area={area} side={side} max current error {max_error:e}");
    }
    assert_eq!(count, 1204);
    Ok(())
}
