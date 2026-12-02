//! On-demand physical kernel profile: observed derivative occupancy and
//! validated evaluation cost. A sampled zero is not a structural zero.
use std::{hint::black_box, sync::Arc, time::Instant};

use model_kernel_api::{
    Artifact, Kernel, PointBuffer, TemperatureContext,
    batch::{BatchOutput, PreparedTile},
};

type TestResult<T = ()> = Result<T, Box<dyn std::error::Error>>;

fn scheduler_ns() -> Option<u64> {
    std::fs::read_to_string("/proc/thread-self/schedstat")
        .ok()?
        .split_whitespace()
        .next()?
        .parse()
        .ok()
}

fn measure(
    count: u32,
    mut operation: impl FnMut() -> model_kernel_api::Result<()>,
) -> TestResult<f64> {
    for _ in 0..64 {
        operation()?;
    }
    let started = Instant::now();
    let cpu_start = scheduler_ns();
    for _ in 0..count {
        operation()?;
    }
    let elapsed = started.elapsed().as_secs_f64() * 1e9;
    let cpu = cpu_start
        .zip(scheduler_ns())
        .and_then(|(start, end)| Some(f64::from(u32::try_from(end.checked_sub(start)?).ok()?)));
    Ok(cpu.unwrap_or(elapsed) / f64::from(count))
}

// A paired test-only dense baseline uses exactly the same physical point
// and incidence metadata, with absent entries expanded to structural zero.
fn paired_storage_profile(
    descriptor: &model_kernel_api::Descriptor,
    buffer: &mut PointBuffer,
) -> TestResult {
    const COUNT: u32 = 200_000;
    let mut dense_descriptor = descriptor.clone();
    dense_descriptor.residual = model_kernel_api::residual::Layout::dense(
        &descriptor.equations,
        descriptor.residual.terms().to_vec(),
        descriptor.residual.admittance().is_some(),
    )?;
    let mut dense = PointBuffer::new(&dense_descriptor)?;
    let sparse = buffer.point();
    let expanded = dense.point();
    expanded.current.copy_from_slice(sparse.current);
    expanded.charge.copy_from_slice(sparse.charge);
    expanded
        .residual
        .values
        .copy_from_slice(sparse.residual.values);
    expanded
        .residual
        .tolerances
        .copy_from_slice(sparse.residual.tolerances);
    let width = descriptor.equations.len();
    for (pattern, values, destination) in [
        (
            descriptor.residual.conductance(),
            &*sparse.conductance,
            expanded.conductance,
        ),
        (
            descriptor.residual.capacitance(),
            &*sparse.capacitance,
            expanded.capacitance,
        ),
    ] {
        destination.fill(0.);
        for ((row, column), &value) in pattern.coordinates().zip(values) {
            destination[row * width + column] = value;
        }
    }
    let dense_validate = measure(COUNT, || {
        black_box(dense.point()).validate(black_box(&dense_descriptor))
    })?;
    let sparse_validate = measure(COUNT, || {
        black_box(buffer.point()).validate(black_box(descriptor))
    })?;
    let dense_reset = measure(COUNT, || {
        black_box(dense.point()).reset(dense_descriptor.charge);
        Ok(())
    })?;
    let sparse_reset = measure(COUNT, || {
        black_box(buffer.point()).reset(descriptor.charge);
        Ok(())
    })?;
    let dense_bytes = 2 * width * width * size_of::<f64>();
    let sparse_bytes = (descriptor.residual.conductance().slots()
        + descriptor.residual.capacitance().slots())
        * size_of::<f64>();
    eprintln!(
        "  paired G+C bytes={dense_bytes}->{sparse_bytes}; reset={dense_reset:.1}->{sparse_reset:.1} ns; validate={dense_validate:.1}->{sparse_validate:.1} ns"
    );
    Ok(())
}

fn profile<K: Kernel>(
    label: &str,
    artifact: &Arc<Artifact<K>>,
    temperature: TemperatureContext,
    biases: &[Vec<f64>],
) -> TestResult {
    const LANES: usize = 32;
    let descriptor = artifact.descriptor();
    let width = descriptor.equations.len();
    let parameters: Vec<_> = descriptor.parameters.iter().map(|p| p.default).collect();
    let candidate = artifact.prepare(&parameters, temperature)?;
    let mut buffer = PointBuffer::new(descriptor)?;
    let mut static_seen = vec![false; width * width];
    let mut charge_seen = static_seen.clone();
    for bias in biases {
        artifact.evaluate(&candidate, bias, &mut buffer.point())?;
        let point = buffer.point();
        for ((row, column), value) in descriptor
            .residual
            .conductance()
            .coordinates()
            .zip(point.conductance)
        {
            static_seen[row * width + column] |= *value != 0.;
        }
        for ((row, column), value) in descriptor
            .residual
            .capacitance()
            .coordinates()
            .zip(point.capacitance)
        {
            charge_seen[row * width + column] |= *value != 0.;
        }
    }
    let coordinates: Vec<_> = (0..LANES)
        .flat_map(|lane| biases[lane % biases.len()].iter().copied())
        .collect();
    let tile = PreparedTile::new(artifact, &[(&parameters[..], temperature); LANES])?;
    let mut out = BatchOutput::new(descriptor, LANES)?;
    let mut bias_index = 0;
    let scalar = measure(20_000, || {
        let x = &biases[bias_index % biases.len()];
        bias_index += 1;
        artifact.evaluate(
            black_box(&candidate),
            black_box(x),
            &mut black_box(buffer.point()),
        )
    })?;
    let validate = measure(20_000, || {
        black_box(buffer.point()).validate(black_box(descriptor))
    })?;
    let batch = measure(625, || {
        tile.evaluate(black_box(&coordinates), black_box(&mut out))
    })? / 32.;
    let g = static_seen.iter().filter(|&&seen| seen).count();
    let c = charge_seen.iter().filter(|&&seen| seen).count();
    let union = static_seen
        .iter()
        .zip(&charge_seen)
        .filter(|(g, c)| **g || **c)
        .count();
    eprintln!(
        "{label}: width={width}, G={g}, C={c}, union={union}/{}; allocated G+C={}; scalar={scalar:.1} ns, validate={validate:.1} ns, tile={batch:.1} ns/lane",
        width * width,
        descriptor.residual.conductance().slots() + descriptor.residual.capacitance().slots()
    );
    paired_storage_profile(descriptor, &mut buffer)
}

#[test]
#[ignore = "on-demand cross-family release-mode profiling"]
fn prepared_physical_derivative_occupancy() -> TestResult {
    eprintln!(
        "timing={}",
        if scheduler_ns().is_some() {
            "thread CPU"
        } else {
            "wall"
        }
    );
    let temp = TemperatureContext::uniform(300.15);
    for rs in [0., 3.] {
        let model = model_kernel_diode::compile_simetrix([
            ("RS", rs),
            ("IS", 1e-12),
            ("CJO", 2e-9),
            ("TT", 5e-9),
        ])?;
        let artifact = model_kernel_diode::artifact::artifact(
            model,
            model_kernel_diode::Instance::default(),
            [1; 16],
        )?;
        let biases: Vec<_> = [-1., 0.1, 0.52, 0.7]
            .into_iter()
            .map(|v| {
                if rs == 0. {
                    vec![v, 0.]
                } else {
                    vec![v + 0.01, 0., v]
                }
            })
            .collect();
        profile(&format!("diode rs={rs}"), &artifact, temp, &biases)?;
    }
    profile_vdmos(temp)?;
    profile_vbic(temp)?;
    profile_hicum(temp)?;
    profile_bsim(temp)?;
    profile_ekv(temp)?;
    profile_mextram(temp)?;
    profile_soi3(temp)?;
    Ok(())
}

fn profile_vdmos(temp: TemperatureContext) -> TestResult {
    use model_kernel_vdmos::{Model, Polarity, QuasiSaturation, artifact::artifact};
    let mut model = Model::defaults(Polarity::N);
    model.channel.lambda = 0.01;
    model.channel.tcvth = -0.003;
    model.series.rd = 0.04;
    model.series.rs = 0.02;
    model.series.rg = 2.;
    model.series.rb = 0.015;
    model.series.trd1 = 0.003;
    model.series.quasi_saturation = Some(QuasiSaturation { rq: 0.02, vq: 2. });
    model.diode.tt = 80e-9;
    model.diode.vp = 0.2;
    model.diode.ttt1 = 0.001;
    let prepared = Arc::new(model.prepare()?);
    for thermal in [false, true] {
        let artifact = artifact(Arc::clone(&prepared), thermal, [2; 16])?;
        let mut biases = Vec::new();
        for (drain, gate) in [(2., 5.), (0.1, 2.), (-0.3, 5.), (3., 0.5)] {
            let bias = artifact
                .descriptor()
                .equations
                .iter()
                .map(|row| {
                    Ok(match row.name.as_str() {
                        "drain" => drain + 0.01,
                        "gate" => gate + 0.01,
                        "source" => 0.,
                        "drain_prime" => drain,
                        "gate_prime" => gate,
                        "source_prime" => 0.01,
                        "body_prime" => 0.02,
                        "junction" => 30.,
                        "case" => 10.,
                        "recovery" => 1e-8,
                        name => {
                            return Err(model_kernel_api::Error::Domain(format!(
                                "unexpected coordinate: {name}"
                            )));
                        }
                    })
                })
                .collect::<model_kernel_api::Result<Vec<_>>>()?;
            biases.push(bias);
        }
        profile(
            &format!("vdmos thermal={thermal}"),
            &artifact,
            temp,
            &biases,
        )?;
    }
    Ok(())
}

fn profile_vbic(temp: TemperatureContext) -> TestResult {
    use model_kernel_bipolar::{
        Temperature,
        vbic::{
            binding::{self, Assignment, Value},
            device::{Node, Prepared},
            shared,
        },
    };
    let ambient = Temperature::new(temp.reference_kelvin)?;
    let reference = binding::instance(&[])?;
    for thermal in [false, true] {
        let mut parameters = vec![
            ("rcx", 2.),
            ("rbx", 4.),
            ("re", 1.),
            ("rs", 6.),
            ("rci", 3.),
            ("rbi", 5.),
            ("rbp", 7.),
            ("is", 4.81e-17),
            ("nf", 1.018),
            ("nr", 1.01),
            ("vef", 189.),
            ("ver", 5.3),
            ("ikf", 0.009),
            ("ikr", 0.01),
            ("ibei", 2e-18),
            ("ibci", 1e-16),
            ("isp", 1e-16),
            ("cje", 1e-12),
            ("cjc", 0.5e-12),
            ("cjep", 0.1e-12),
            ("cjcp", 0.2e-12),
            ("tf", 10e-12),
            ("tr", 1e-9),
            ("td", 2e-12),
        ];
        if thermal {
            parameters.extend([("rth", 200.), ("cth", 2e-10)]);
        }
        let assignments: Vec<_> = parameters
            .into_iter()
            .map(|(name, value)| Assignment {
                name,
                value: Value::Scalar(value),
            })
            .collect();
        let model = binding::model("npn", 9., &assignments)?;
        let artifact = shared::artifact(&model, ambient, reference)?;
        let template = Prepared::new(&model, reference, temp)?;
        let layout = template.layout();
        let mut biases = Vec::new();
        for (collector, base) in [(1.2, 0.75), (0.1, 0.72), (2., 0.2), (-0.2, 0.5)] {
            let mut x = vec![0.; layout.count()];
            for node in Node::ALL {
                x[layout.node(node)] = match node {
                    Node::C | Node::Cx | Node::Ci | Node::Bp => collector,
                    Node::B | Node::Bx | Node::Bi => base,
                    Node::E | Node::Ei => 0.,
                    Node::S | Node::Si => -0.1,
                };
            }
            if let Some([first, second]) = layout.phase_rows() {
                x[first] = 0.001;
                x[second] = 0.002;
            }
            if let Some(row) = layout.thermal_row() {
                x[row] = 10.;
            }
            biases.push(x);
        }
        profile(&format!("vbic thermal={thermal}"), &artifact, temp, &biases)?;
    }
    Ok(())
}

fn profile_hicum(temp: TemperatureContext) -> TestResult {
    use model_kernel_bipolar::{
        Temperature,
        hicum2::{
            artifact::Model, instance::Options, shared, temperature::Nominal, topology::Node,
        },
    };
    let ambient = Temperature::new(temp.reference_kelvin)?;
    for nqs in [false, true] {
        let mut nominal = Nominal::source_defaults();
        nominal.auxiliary.rbx = 3.;
        nominal.auxiliary.rbi0 = 3.;
        nominal.auxiliary.rcx = 3.;
        nominal.auxiliary.re = 3.;
        nominal.auxiliary.rsu = 3.;
        nominal.transport.flcomp = 2.3;
        nominal.transport.t0 = 5e-12;
        nominal.auxiliary.flnqs = nqs;
        let model = Model::new(&nominal, None)?;
        let options = Options::default();
        let direct = model.bind(ambient, options)?;
        let artifact = shared::artifact(&model, ambient, options)?;
        let layout = direct.layout();
        let mut biases = Vec::new();
        for (collector, base) in [(1.2, 0.75), (0.1, 0.72), (2., 0.2), (-0.2, 0.5)] {
            let mut x = vec![0.; layout.count()];
            for node in Node::ALL {
                x[layout.node(node)] = match node {
                    Node::B | Node::Bp | Node::Bi => base,
                    Node::C | Node::Ci => collector,
                    _ => 0.,
                };
            }
            for (slot, value) in [1e-4, 2e-4, 1e-14].into_iter().enumerate() {
                if let Some(row) = layout.nqs_slot(slot) {
                    x[row] = value;
                }
            }
            biases.push(x);
        }
        profile(&format!("hicum2 nqs={nqs}"), &artifact, temp, &biases)?;
    }
    Ok(())
}

fn profile_bsim(temp: TemperatureContext) -> TestResult {
    use model_compact_intrinsic::{
        BoundParameters, ModelVariant, MosPolarity, ParameterScope,
        ParameterValue::{Integer, Real},
        bsim3v33::{ModelDefaults, ModelSetup, SelectedVersion, bind_instance},
    };
    use model_kernel_bsim::bsim3v33::{ChargeRequirement, artifact};
    for (rsh, nqs) in [(0., 0), (25., 0), (0., 1), (25., 1)] {
        let source = BoundParameters::bind(
            ModelVariant::Bsim3V33,
            ParameterScope::Model,
            [
                ("rsh", Real(rsh)),
                ("vth0", Real(0.6)),
                ("k1", Real(0.5)),
                ("k2", Real(-0.02)),
                ("tox", Real(8e-9)),
                ("capmod", Integer(3)),
                ("nqsmod", Integer(nqs)),
            ],
        )?;
        let defaults = ModelDefaults::prepare(
            &source,
            MosPolarity::Nmos,
            temp.reference_kelvin,
            SelectedVersion::select(None)?,
        )?;
        let mut setup = ModelSetup::new(defaults, temp.reference_kelvin)?;
        let template = bind_instance([
            ("l", Real(1e-6)),
            ("w", Real(5e-6)),
            ("m", Real(2.)),
            ("ad", Real(2e-12)),
            ("as", Real(3e-12)),
            ("pd", Real(7e-6)),
            ("ps", Real(9e-6)),
            ("nrd", Real(2.)),
            ("nrs", Real(3.)),
        ])?;
        let (artifact, _) = artifact(
            &mut setup,
            &template,
            1e-12,
            [3; 16],
            ChargeRequirement::Dynamic,
        )?;
        let width = artifact.descriptor().equations.len();
        let biases: Vec<_> = [(0.8, 1.6), (0.05, 0.8), (-0.4, 1.2), (1.2, 0.2)]
            .into_iter()
            .map(|(d, g)| {
                let mut values = vec![d, g, 0., -0.4];
                if rsh > 0. {
                    values.extend([d - 0.01, 0.01]);
                }
                if nqs == 1 {
                    values.push(1e-6);
                }
                assert_eq!(values.len(), width);
                values
            })
            .collect();
        profile(
            &format!("bsim3v33 rsh={rsh} nqs={nqs}"),
            &artifact,
            temp,
            &biases,
        )?;
    }
    Ok(())
}

fn profile_ekv(temp: TemperatureContext) -> TestResult {
    use model_kernel_ekv::{
        Geometry, Model, Polarity,
        device::{Device, OperatingTemperature, ResistanceTemperature},
        junction::Junction,
    };
    for series in [false, true] {
        let device = Device {
            channel: Model::reference_defaults(Polarity::N),
            temperature: OperatingTemperature::Ambient,
            junctions: [Junction::default(); 2],
            overlap: [1e-10, 2e-10, 3e-10],
            resistance: if series {
                [17., 29., 13., 43.]
            } else {
                [0.; 4]
            },
            resistance_temperature: [ResistanceTemperature::default(); 4],
            shunt: 2e-6,
            noise: None,
        };
        let artifact = device.artifact(
            Geometry {
                length: 1e-6,
                width: 4e-6,
                parallel: 2.,
                series: 3.,
            },
            [5; 16],
        )?;
        let biases: Vec<_> = [(0.8, 1.6), (0.05, 0.8), (-0.4, 1.2), (1.2, 0.2)]
            .into_iter()
            .map(|(d, g)| {
                let mut x = vec![d, g, 0., -0.4];
                if series {
                    x.extend([d - 0.01, g - 0.01, 0.01, -0.39]);
                }
                x
            })
            .collect();
        profile(&format!("ekv series={series}"), &artifact, temp, &biases)?;
    }
    Ok(())
}

fn profile_mextram(temp: TemperatureContext) -> TestResult {
    use model_kernel_mextram::{Layout, Model, Node, Occurrence, ThermalMode, artifact};
    for full in [false, true] {
        let mut model = Model::default();
        model.resistances.rcblx = if full { 2. } else { 0. };
        model.resistances.rcbli = if full { 3. } else { 0. };
        model.junctions.cbeo = 25e-15;
        model.junctions.cbco = 31e-15;
        let thermal = if full {
            ThermalMode::External
        } else {
            ThermalMode::Isothermal
        };
        let artifact = artifact(
            &model,
            Occurrence {
                substrate: full,
                thermal,
                ..Occurrence::default()
            },
            [6; 16],
        )?;
        let layout = Layout::new(&model, full, thermal)?;
        let biases: Vec<_> = [(1.2, 0.72), (0.1, 0.65), (2., 0.2), (-0.2, 0.5)]
            .into_iter()
            .map(|(collector, base)| {
                (0..layout.count())
                    .map(|row| match layout.row(row) {
                        Some(Node::C | Node::C3 | Node::C4 | Node::C1) => collector,
                        Some(Node::C2) => collector - 0.01,
                        Some(Node::B | Node::B1 | Node::B2) => base,
                        Some(Node::E1) => 0.01,
                        Some(Node::S) => -0.1,
                        Some(Node::Thermal) => 15.,
                        _ => 0.,
                    })
                    .collect()
            })
            .collect();
        profile(&format!("mextram full={full}"), &artifact, temp, &biases)?;
    }
    Ok(())
}

fn profile_soi3(temp: TemperatureContext) -> TestResult {
    use model_compact_intrinsic::{
        BoundParameters, ModelVariant, ParameterScope, ParameterValue::Real, Soi3CircuitDefaults,
        bind_soi3_instance, prepare_soi3_model, soi3_artifacts,
    };
    for full in [false, true] {
        let model = BoundParameters::bind(
            ModelVariant::Soi3,
            ParameterScope::Model,
            [
                ("tof", Real(20e-9)),
                ("tob", Real(300e-9)),
                ("tb", Real(500e-9)),
                ("nsub", Real(1e16)),
                ("rd", Real(if full { 10. } else { 0. })),
                ("rs", Real(if full { 20. } else { 0. })),
            ],
        )?;
        let prepared = prepare_soi3_model(&model, temp.reference_kelvin)?;
        let mut parameters = vec![
            ("l", Real(2e-6)),
            ("w", Real(10e-6)),
            ("rt", Real(if full { 100. } else { 0. })),
            ("ct", Real(1e-12)),
        ];
        if full {
            parameters.extend([
                ("rt1", Real(200.)),
                ("ct1", Real(2e-12)),
                ("rt2", Real(300.)),
                ("ct2", Real(3e-12)),
                ("rt3", Real(400.)),
                ("ct3", Real(4e-12)),
                ("rt4", Real(500.)),
                ("ct4", Real(5e-12)),
            ]);
        }
        let raw = bind_soi3_instance(parameters)?;
        let (artifact, _) = soi3_artifacts(
            &prepared,
            &[(&raw, [7; 16])],
            Soi3CircuitDefaults {
                temperature_kelvin: temp.reference_kelvin,
                length_m: 1e-4,
                width_m: 1e-4,
            },
            1e-12,
        )?
        .pop()
        .ok_or("missing SOI3 artifact")?;
        let biases: Vec<_> = [(0.8, 1.7), (0.05, 0.8), (-0.4, 1.7), (1.2, 0.2)]
            .into_iter()
            .map(|(d, g)| {
                artifact
                    .descriptor()
                    .equations
                    .iter()
                    .map(|eq| match eq.name.as_str() {
                        "drain" | "drain_prime" => d,
                        "front_gate" => g,
                        "source" | "source_prime" => 0.,
                        "back_gate" => -0.3,
                        _ if full && eq.kind == model_kernel_api::EquationKind::Thermal => 15.,
                        _ => 0.,
                    })
                    .collect()
            })
            .collect();
        profile(&format!("soi3 full={full}"), &artifact, temp, &biases)?;
    }
    Ok(())
}

#[test]
#[ignore = "on-demand BSIM4 release-mode profiling"]
fn prepared_bsim4_derivative_occupancy() -> TestResult {
    use model_compact_intrinsic::{
        Bsim4ModelDefaults, Bsim4Revision,
        ParameterValue::{Flag, Integer, Real},
    };
    use model_kernel_bsim::bsim4::Bsim4Group;

    let temp = TemperatureContext::uniform(330.15);
    for (rsh, series, gate, body, nqs) in [(0., 0, 0, 0, 0), (25., 0, 1, 0, 0), (25., 1, 3, 2, 1)] {
        let model = Bsim4ModelDefaults::prepare(
            Bsim4Revision::V470,
            [
                ("nmos", Flag(true)),
                ("rsh", Real(rsh)),
                ("rdsmod", Integer(series)),
                ("rshg", Real(100.)),
                ("rgatemod", Integer(gate)),
                ("rbodymod", Integer(body)),
                ("trnqsmod", Integer(nqs)),
                ("acnqsmod", Integer(nqs)),
                ("igcmod", Integer(1)),
                ("igbmod", Integer(1)),
            ],
            300.15,
        )?;
        let instance = [
            ("l", Real(0.7e-6)),
            ("w", Real(6e-6)),
            ("nf", Real(3.)),
            ("nrd", Real(2.)),
            ("nrs", Real(1.)),
            ("ad", Real(1e-12)),
            ("as", Real(1.2e-12)),
            ("pd", Real(8e-6)),
            ("ps", Real(9e-6)),
        ]
        .into_iter()
        .map(|(name, value)| (name.to_owned(), value))
        .collect();
        let (artifact, _) = Arc::new(Bsim4Group::new(model, vec![instance], false)?)
            .compile(temp.reference_kelvin, 1e-12, &[[8; 16]])?
            .pop()
            .ok_or("missing BSIM4 artifact")?;
        let mut biases = Vec::new();
        for (d, g) in [(0.8, 1.1), (0.05, 0.8), (-0.4, 1.2), (1.2, 0.2)] {
            biases.push(
                artifact
                    .descriptor()
                    .equations
                    .iter()
                    .map(|row| match row.name.as_str() {
                        "drain" => Ok(d + 0.01),
                        "drain_prime" => Ok(d),
                        "gate" => Ok(g + 0.02),
                        "gate_prime" => Ok(g),
                        "midgate" => Ok(g + 0.01),
                        "source" => Ok(0.),
                        "source_prime" => Ok(0.01),
                        "bulk" => Ok(-0.2),
                        "bulk_prime" => Ok(-0.19),
                        "drain_bulk" => Ok(-0.18),
                        "source_bulk" => Ok(-0.17),
                        "charge_deficit" => Ok(1e-6),
                        name => Err(model_kernel_api::Error::Domain(format!(
                            "unexpected coordinate: {name}"
                        ))),
                    })
                    .collect::<model_kernel_api::Result<Vec<_>>>()?,
            );
        }
        profile(
            &format!("bsim4 rsh={rsh} series={series} gate={gate} body={body} nqs={nqs}"),
            &artifact,
            temp,
            &biases,
        )?;
    }
    Ok(())
}
