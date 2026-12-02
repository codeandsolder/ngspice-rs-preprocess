use model_compact_intrinsic::{
    Bsim4DiffusionOverrides, Bsim4DiodeLaw, Bsim4JunctionComponent, Bsim4JunctionGeometry,
    Bsim4JunctionModel, Bsim4JunctionPerimeter, Bsim4NativeLayout, Bsim4PerimeterMode,
    Bsim4Revision, Bsim4Tunneling, MosDepletionShape, MosDepletionTemperatureCoefficients,
    MosJunctionBandgap,
};

type TestResult<T = ()> = Result<T, Box<dyn std::error::Error>>;

const REVISIONS: [Bsim4Revision; 3] = [
    Bsim4Revision::V450,
    Bsim4Revision::V464,
    Bsim4Revision::V470,
];

fn close(label: &str, actual: f64, expected: f64, rel: f64, abs: f64) {
    assert!(
        actual.is_finite()
            && expected.is_finite()
            && (actual - expected).abs() <= rel.mul_add(actual.abs().max(expected.abs()), abs),
        "{label}: {actual:.17e} != {expected:.17e}"
    );
}

fn coefficients(
    revision: Bsim4Revision,
    mode: usize,
    drain: bool,
    tunneling: bool,
) -> Bsim4JunctionModel {
    let (bv, xjbv, forward, reverse, emission, xti) = if drain {
        (1.6, 0.8, 3e-8, 6e-9, 1.2, 2.5)
    } else {
        (1.4, 0.6, 2e-8, 4e-9, 1.1, 3.2)
    };
    let law = match mode {
        0 => Bsim4DiodeLaw::ExponentialBreakdown {
            breakdown_voltage_v: bv,
            breakdown_coefficient: xjbv,
        },
        1 => Bsim4DiodeLaw::ForwardLimited {
            forward_limit_a: forward,
        },
        _ => Bsim4DiodeLaw::BidirectionalLimited {
            breakdown_voltage_v: bv,
            breakdown_coefficient: xjbv,
            forward_limit_a: forward,
            reverse_limit_a: reverse,
        },
    };
    let saturation = if drain {
        [2e-3, 3e-10, 4e-10]
    } else {
        [1e-3, 2e-10, 3e-10]
    };
    let capacitance = if drain {
        [1.4e-3, 1.8e-10, 3.8e-10]
    } else {
        [1.1e-3, 2.1e-10, 2.8e-10]
    };
    let potentials = if drain {
        [0.9, 0.8, 0.7]
    } else {
        [0.8, 0.7, 0.6]
    };
    let grading = if drain {
        [0.48, 0.37, 0.24]
    } else {
        [0.45, 0.35, 0.25]
    };
    let trap_density = if !tunneling {
        [0.; 3]
    } else if drain {
        [2e-3, 3e-10, 4e-10]
    } else {
        [1e-3, 2e-10, 3e-10]
    };
    let shared_emission = !drain || revision == Bsim4Revision::V450;
    let trap_emission = if shared_emission {
        [10., 14., 18.]
    } else {
        [11., 15., 19.]
    };
    let trap_emission_tc = if shared_emission {
        [0.1, 0.2, 0.3]
    } else {
        [0.2, 0.3, 0.4]
    };
    let trap_exponent = if drain {
        [0.08, 0.09, 0.10]
    } else {
        [0.04, 0.05, 0.06]
    };
    let trap_threshold = if drain {
        [2.5, 2.6, 2.7]
    } else {
        [2.1, 2.2, 2.3]
    };
    Bsim4JunctionModel {
        revision,
        law,
        nominal_temperature_k: 300.15,
        bandgap: MosJunctionBandgap::SILICON,
        emission_coefficient: emission,
        saturation_temperature_exponent: xti,
        tunneling_width_m: if revision == Bsim4Revision::V450 {
            0.
        } else {
            1e-6
        },
        components: std::array::from_fn(|i| Bsim4JunctionComponent {
            saturation_density: saturation[i],
            capacitance_density: capacitance[i],
            depletion_shape: MosDepletionShape {
                potential_v: potentials[i],
                grading: grading[i],
            },
            depletion_temperature: MosDepletionTemperatureCoefficients {
                capacitance_per_k: [0.002, 0.001, 0.003][i],
                potential_v_per_k: [0.001, 0.002, 0.0015][i],
            },
            tunneling: Bsim4Tunneling {
                density: trap_density[i],
                emission_coefficient: trap_emission[i],
                emission_temperature_coefficient: trap_emission_tc[i],
                saturation_temperature_exponent: trap_exponent[i],
                threshold_v: trap_threshold[i],
            },
        }),
    }
}

const fn geometry(drain: bool, fingers: f64, empty: bool) -> Bsim4JunctionGeometry {
    Bsim4JunctionGeometry {
        area_m2: if empty {
            0.
        } else if drain {
            3e-12
        } else {
            2e-12
        },
        perimeter: Bsim4JunctionPerimeter::NativeSidewall(if empty {
            0.
        } else if drain {
            5e-6
        } else {
            4e-6
        }),
        junction_width_per_finger_m: 2e-6,
        fingers,
    }
}

#[test]
fn charge_and_current_derivatives_cover_all_releases_and_modes() -> TestResult {
    for revision in REVISIONS {
        for mode in 0..3 {
            for drain in [false, true] {
                for temperature in [273.15, 300.15, 358.15] {
                    for empty in [false, true] {
                        let junction = coefficients(revision, mode, drain, true)
                            .prepare(geometry(drain, 4., empty), temperature)?;
                        for voltage in [-3., -2.2, -1.7, -0.3, -1e-3, 0., 1e-3, 0.2, 0.6, 0.9] {
                            let p = junction.evaluate(voltage)?;
                            let step = 1e-6;
                            let high = junction.evaluate(voltage + step)?;
                            let low = junction.evaluate(voltage - step)?;
                            close(
                                "dI/dV",
                                p.conductance_s,
                                (high.current_a - low.current_a) / (2. * step),
                                2e-6,
                                1e-18,
                            );
                            close(
                                "dQ/dV",
                                p.capacitance_f,
                                (high.charge_c - low.charge_c) / (2. * step),
                                2e-6,
                                1e-23,
                            );
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn release_specific_zero_geometry_fallback() -> TestResult {
    for revision in REVISIONS {
        let junction =
            coefficients(revision, 1, false, false).prepare(geometry(false, 4., true), 300.15)?;
        let point = junction.evaluate(-0.2)?;
        let thermal = 1.1f64 * 8.617_087e-5 * 300.15;
        let expected = if revision == Bsim4Revision::V450 {
            1e-14 * (-0.2 / thermal).exp_m1()
        } else {
            0.
        };
        close(
            "zero geometry current",
            point.current_a,
            expected,
            1e-12,
            1e-30,
        );
        assert!(point.capacitance_f > 0.); // Gate edge still contributes to storage.
    }
    Ok(())
}

mod native {
    use super::*;
    use std::{collections::BTreeMap, fmt::Write as _, process::Command};

    fn model_card(revision: Bsim4Revision, mode: usize, polarity: &str, tunneling: bool) -> String {
        let version = match revision {
            Bsim4Revision::V450 => "4.5.0",
            Bsim4Revision::V464 => "4.6.4",
            Bsim4Revision::V470 => "4.7.0",
        };
        let mut card = format!(
            ".model n {polarity} level=54 version={version} diomod={mode} permod=0 dwj=0 wint=0 dwc=0 tnom=27\n"
        );
        let _ = writeln!(
            card,
            "+ bvs=1.4 bvd=1.6 xjbvs=0.6 xjbvd=0.8 ijthsfwd=2e-8 ijthdfwd=3e-8 ijthsrev=4e-9 ijthdrev=6e-9 njs=1.1 njd=1.2 xtis=3.2 xtid=2.5\n+ tcj=0.002 tcjsw=0.001 tcjswg=0.003 tpb=0.001 tpbsw=0.002 tpbswg=0.0015"
        );
        for (drain, suffix) in [(false, "s"), (true, "d")] {
            let model = coefficients(revision, mode, drain, tunneling);
            for (index, part) in model.components.iter().enumerate() {
                let (js, cj, pb, mj, jts, xts, vts, njts, tnjts) = match index {
                    0 => (
                        format!("js{suffix}"),
                        format!("cj{suffix}"),
                        format!("pb{suffix}"),
                        format!("mj{suffix}"),
                        format!("jts{suffix}"),
                        format!("xts{suffix}"),
                        format!("vts{suffix}"),
                        format!("njts{suffix}"),
                        format!("tnjts{suffix}"),
                    ),
                    1 => (
                        format!("jsw{suffix}"),
                        format!("cjsw{suffix}"),
                        format!("pbsw{suffix}"),
                        format!("mjsw{suffix}"),
                        format!("jtssw{suffix}"),
                        format!("xtssw{suffix}"),
                        format!("vtssw{suffix}"),
                        format!("njtssw{suffix}"),
                        format!("tnjtssw{suffix}"),
                    ),
                    _ => (
                        format!("jswg{suffix}"),
                        format!("cjswg{suffix}"),
                        format!("pbswg{suffix}"),
                        format!("mjswg{suffix}"),
                        format!("jtsswg{suffix}"),
                        format!("xtsswg{suffix}"),
                        format!("vtsswg{suffix}"),
                        format!("njtsswg{suffix}"),
                        format!("tnjtsswg{suffix}"),
                    ),
                };
                let _ = write!(
                    card,
                    "+ {js}={:e} {cj}={:e} {pb}={} {mj}={} {jts}={:e} {xts}={} {vts}={} ",
                    part.saturation_density,
                    part.capacitance_density,
                    part.depletion_shape.potential_v,
                    part.depletion_shape.grading,
                    part.tunneling.density,
                    part.tunneling.saturation_temperature_exponent,
                    part.tunneling.threshold_v
                );
                if revision != Bsim4Revision::V450 && drain {
                    let _ = write!(
                        card,
                        "{njts}={} {tnjts}={}",
                        part.tunneling.emission_coefficient,
                        part.tunneling.emission_temperature_coefficient
                    );
                }
                card.push('\n');
            }
        }
        if revision == Bsim4Revision::V450 {
            card.push_str("+ njts=10 njtssw=14 njtsswg=18 tnjts=0.1 tnjtssw=0.2 tnjtsswg=0.3\n");
        } else {
            // The common source coefficients use the unsuffixed names.
            card.push_str(
                "+ njts=10 njtssw=14 njtsswg=18 tnjts=0.1 tnjtssw=0.2 tnjtsswg=0.3 jtweff=1u\n",
            );
        }
        card
    }

    // Bind the independently authored native witness card through the typed
    // setup catalog. This is a fixture parser only: all source conversion,
    // omission handling and release selection remain in model preparation.
    fn bind_card(
        revision: Bsim4Revision,
        card: &str,
    ) -> TestResult<model_compact_intrinsic::Bsim4ModelDefaults> {
        use model_compact_intrinsic::{Bsim4ModelDefaults, ParameterType, ParameterValue};
        let inputs = card
            .split_whitespace()
            .filter_map(|word| {
                if matches!(word, "nmos" | "pmos") {
                    return Some(Ok((word, ParameterValue::Flag(true))));
                }
                let (name, value) = word.split_once('=')?;
                if name == "level" {
                    return None;
                }
                Some((|| {
                    let kind = revision
                        .model_parameter_type(name)
                        .ok_or("unknown witness parameter")?;
                    let value = match kind {
                        ParameterType::Real => {
                            let number = if let Some(micro) = value.strip_suffix('u') {
                                micro.parse::<f64>()? * 1e-6
                            } else {
                                value.parse()?
                            };
                            ParameterValue::Real(number)
                        }
                        ParameterType::Integer => ParameterValue::Integer(value.parse()?),
                        ParameterType::Text => ParameterValue::Text(value.to_owned()),
                        _ => return Err("unsupported witness parameter kind".into()),
                    };
                    Ok((name, value))
                })())
            })
            .collect::<TestResult<Vec<_>>>()?;
        Ok(Bsim4ModelDefaults::prepare(revision, inputs, 300.15)?)
    }

    fn bound_junctions(
        model: &model_compact_intrinsic::Bsim4ModelDefaults,
        fingers: f64,
        empty: bool,
        temperature: f64,
    ) -> TestResult<model_compact_intrinsic::PreparedBsim4NativeJunctions> {
        use model_compact_intrinsic::{Bsim4InstanceDefaults, ParameterValue::Real};
        let [drain, source] = [
            geometry(true, fingers, empty),
            geometry(false, fingers, empty),
        ];
        let occurrence = Bsim4InstanceDefaults::prepare(
            model,
            [
                ("l", Real(1e-6)),
                ("w", Real(2e-6 * fingers)),
                ("nf", Real(fingers)),
                ("ad", Real(drain.area_m2)),
                ("as", Real(source.area_m2)),
                ("pd", Real(drain.sidewall_lengths()?.sidewall_m)),
                ("ps", Real(source.sidewall_lengths()?.sidewall_m)),
            ],
            1.,
        )?;
        Ok(occurrence.prepare_native_junctions(temperature)?)
    }

    #[test]
    fn native_model_and_geometry_bind_to_qualified_junctions() -> TestResult {
        for revision in REVISIONS {
            for mode in 0..3 {
                for polarity in ["nmos", "pmos"] {
                    for tunneling in [false, true] {
                        let card = model_card(revision, mode, polarity, tunneling);
                        let model = bind_card(revision, &card)?;
                        let laws = model.native_junction_models()?;
                        for (index, law) in laws.into_iter().enumerate() {
                            assert_eq!(law, coefficients(revision, mode, index == 0, tunneling));
                        }
                        for fingers in [1., 4.] {
                            for empty in [false, true] {
                                for temperature in [273.15, 300.15, 358.15] {
                                    let bound =
                                        bound_junctions(&model, fingers, empty, temperature)?;
                                    for (index, law) in laws.into_iter().enumerate() {
                                        let expected = geometry(index == 0, fingers, empty);
                                        let actual = bound.diffusion.junctions[index];
                                        close(
                                            "junction area",
                                            actual.area_m2,
                                            expected.area_m2,
                                            1e-14,
                                            0.,
                                        );
                                        close(
                                            "junction width",
                                            actual.junction_width_per_finger_m,
                                            expected.junction_width_per_finger_m,
                                            1e-14,
                                            0.,
                                        );
                                        close(
                                            "junction perimeter",
                                            actual.sidewall_lengths()?.sidewall_m,
                                            expected.sidewall_lengths()?.sidewall_m,
                                            1e-14,
                                            0.,
                                        );
                                        let reference = law.prepare(expected, temperature)?;
                                        for voltage in [-2.2, -0.3, 0., 0.3, 0.7] {
                                            let got = bound.junctions[index].evaluate(voltage)?;
                                            let want = reference.evaluate(voltage)?;
                                            close(
                                                "bound current",
                                                got.current_a,
                                                want.current_a,
                                                1e-12,
                                                1e-25,
                                            );
                                            close(
                                                "bound charge",
                                                got.charge_c,
                                                want.charge_c,
                                                1e-12,
                                                1e-25,
                                            );
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        Ok(())
    }

    fn observe(deck: &str) -> TestResult<BTreeMap<String, f64>> {
        let dir = tempfile::tempdir()?;
        std::fs::write(dir.path().join("witness.cir"), deck)?;
        let output = Command::new("ngspice")
            .current_dir(dir.path())
            .args(["-b", "-n", "witness.cir"])
            .output()?;
        let log = String::from_utf8_lossy(&output.stdout);
        let err = String::from_utf8_lossy(&output.stderr);
        assert!(
            output.status.success()
                && !log.contains("aborted")
                && !err.contains("unrecognized parameter"),
            "{deck}\n{log}\n{err}"
        );
        Ok(log
            .lines()
            .filter_map(|line| {
                let (name, value) = line.split_once(" = ")?;
                let name = name.trim();
                let name = match name {
                    "vd#branch" | "vs#branch" => name,
                    _ => name.strip_prefix("@m1[")?.strip_suffix(']')?,
                };
                Some((name.into(), value.trim().parse().ok()?))
            })
            .collect())
    }

    fn compare(
        revision: Bsim4Revision,
        mode: usize,
        sign: f64,
        temp: f64,
        geometry_case: (f64, bool),
        bias: [f64; 2],
        tunneling: bool,
    ) -> TestResult {
        let (fingers, empty) = geometry_case;
        let [drain, source] = [
            geometry(true, fingers, empty),
            geometry(false, fingers, empty),
        ];
        let [vbd, vbs] = bias;
        let polarity = if sign > 0. { "nmos" } else { "pmos" };
        let card = model_card(revision, mode, polarity, tunneling);
        let deck = format!(
            "BSIM4 exact revision junction witness\nvd d 0 {:e}\nvg g 0 {:e}\nvb b 0 {:e}\nm1 d g 0 b n l=1u w={:e} nf={fingers} m=2 ad={:e} as={:e} pd={:e} ps={:e}\n{card}.options temp={temp} tnom=27 gmin=1e-14 reltol=1e-9 abstol=1e-18 vntol=1e-12 bypass=0\n.control\nset num_threads=1\nset numdgt=17\nop\nprint @m1[vbs] @m1[vds] @m1[ibd] @m1[ibs] @m1[gbd] @m1[gbs] @m1[capbd] @m1[capbs]\nquit\n.endc\n.end\n",
            sign * (vbs - vbd),
            -sign,
            sign * vbs,
            2e-6 * fingers,
            drain.area_m2,
            source.area_m2,
            drain.sidewall_lengths()?.sidewall_m,
            source.sidewall_lengths()?.sidewall_m
        );
        let model = bind_card(revision, &card)?;
        let bound = bound_junctions(&model, fingers, empty, temp + 273.15)?;
        let asks = observe(&deck)?;
        assert_eq!(asks.len(), 8, "{deck}\n{asks:?}");
        let measured = [asks["vbs"] - asks["vds"], asks["vbs"]];
        for (i, voltage) in measured.into_iter().enumerate() {
            close("applied bias", voltage, bias[i], 1e-8, 1e-11);
            let point = bound.junctions[i].evaluate(voltage)?;
            let label = format!(
                "{revision:?} mode={mode} sign={sign} temp={temp} nf={fingers} empty={empty} bias={bias:?} terminal={i}"
            );
            let [current, conductance, capacitance] = if i == 0 {
                ["ibd", "gbd", "capbd"]
            } else {
                ["ibs", "gbs", "capbs"]
            };
            close(
                &format!("{label} I"),
                2. * 1e-14f64.mul_add(voltage, point.current_a),
                asks[current],
                2e-8,
                1e-20,
            );
            close(
                &format!("{label} G"),
                2. * (point.conductance_s + 1e-14),
                asks[conductance],
                2e-8,
                1e-20,
            );
            close(
                &format!("{label} C"),
                2. * point.capacitance_f,
                asks[capacitance],
                2e-8,
                1e-23,
            );
        }
        Ok(())
    }

    #[test]
    #[ignore = "requires independent ngspice 47 binary on PATH"]
    fn native_exact_release_asymmetric_junctions() -> TestResult {
        for revision in REVISIONS {
            for mode in 0..3 {
                for sign in [1., -1.] {
                    for temp in [0., 85.] {
                        for fingers in [1., 4.] {
                            for (bias, empty, tunneling) in [
                                ([-0.3, -0.7], false, true),
                                ([-2.2, -1.9], false, true),
                                ([0.2, 0.3], false, true),
                                ([0.75, 0.65], false, true),
                                ([-0.4, -0.3], true, false),
                            ] {
                                compare(
                                    revision,
                                    mode,
                                    sign,
                                    temp,
                                    (fingers, empty),
                                    bias,
                                    tunneling,
                                )?;
                            }
                        }
                    }
                }
            }
        }
        Ok(())
    }
    #[test]
    #[ignore = "requires independent ngspice 47 binary on PATH"]
    fn native_prime_topology_and_base_conductance() -> TestResult {
        use model_compact_intrinsic::{
            Bsim4InstanceDefaults, Bsim4NativeSeriesConnection,
            ParameterValue::{Integer, Real},
        };
        for revision in REVISIONS {
            for tnoi in 0..=if revision == Bsim4Revision::V470 {
                2
            } else {
                1
            } {
                let card = format!(
                    ".model n nmos level=54 version={} tnoimod={tnoi} rdsmod=0 rsh=50 dmcg=3e-7 dmci=2e-7",
                    revision.version(),
                );
                let model = bind_card(revision, &card)?;
                for automatic in [false, true] {
                    let rgeo = i32::from(automatic);
                    for explicit in [None, Some(0.), Some(2.)] {
                        let given = explicit.map_or_else(String::new, |r| format!(" nrd={r}"));
                        let instance = Bsim4InstanceDefaults::prepare(
                            &model,
                            [
                                ("l", Real(1e-6)),
                                ("w", Real(8e-6)),
                                ("nf", Real(4.)),
                                ("m", Real(2.)),
                                ("rgeomod", Integer(rgeo)),
                                ("nrs", Real(0.)),
                            ]
                            .into_iter()
                            .chain(explicit.map(|r| ("nrd", Real(r)))),
                            1.,
                        )?;
                        for noise in [false, true] {
                            let prepared = model.prepare_native_occurrences(
                                std::slice::from_ref(&instance),
                                300.15,
                                noise,
                            )?;
                            let connections = prepared[0].metadata().series;
                            // run (not a separate .control op task) preserves
                            // the original analysis list seen by native setup.
                            let analysis = if noise {
                                ".noise v(d) vg lin 1 1e6 1e6"
                            } else {
                                ""
                            };
                            let deck = format!(
                                "Native prime setup witness\nvd d 0 0.8\nvs s 0 0\nvg g 0 1.2 ac 1\nvb b 0 -0.2\nm1 d g s b n l=1u w=8u nf=4 m=2 nrs=0 rgeomod={rgeo}{given}\n{card}\n.options temp=27 tnom=27 reltol=1e-9 abstol=1e-18 vntol=1e-12 bypass=0\n.op\n{analysis}\n.control\nset num_threads=1\nset numdgt=17\nrun\nsetplot op1\nprint @m1[vbs] @m1[vds] vd#branch vs#branch\nquit\n.endc\n.end\n",
                            );
                            let asks = observe(&deck)?;
                            assert_eq!(asks.len(), 4, "{deck} {asks:?}");
                            let source = -0.2 - asks["vbs"];
                            let drain = source + asks["vds"];
                            let drops = [0.8 - drain, source];
                            let currents = [-asks["vd#branch"], asks["vs#branch"]];
                            for (i, connection) in connections.into_iter().enumerate() {
                                let label = format!(
                                    "{revision:?} tnoi={tnoi} rgeo={rgeo} nrd={explicit:?} noise={noise} terminal={i}"
                                );
                                match connection {
                                    Bsim4NativeSeriesConnection::Aliased => {
                                        close(&label, drops[i], 0., 0., 1e-12);
                                    }
                                    Bsim4NativeSeriesConnection::Prime {
                                        resistance_ohm, ..
                                    } => {
                                        // Two parallel occurrences; base
                                        // conductance is stored before M.
                                        close(
                                            &label,
                                            drops[i] * resistance_ohm.recip() * 2.,
                                            currents[i],
                                            2e-6,
                                            1e-11,
                                        );
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        Ok(())
    }

    fn layout_fields(fields: [Bsim4DiffusionOverrides; 2]) -> String {
        let mut text = String::new();
        for (fields, keys) in fields
            .into_iter()
            .zip([["ad", "pd", "nrd"], ["as", "ps", "nrs"]])
        {
            for (key, value) in
                keys.into_iter()
                    .zip([fields.area_m2, fields.perimeter_m, fields.squares])
            {
                if let Some(value) = value {
                    let _ = write!(text, " {key}={value:e}");
                }
            }
        }
        text
    }

    fn compare_layout(
        input: Bsim4NativeLayout,
        fields: [Bsim4DiffusionOverrides; 2],
    ) -> TestResult {
        let prepared = input.prepare(fields)?;
        let model = model_card(input.revision, 1, "nmos", true);
        let permod = u8::from(input.perimeter_mode == Bsim4PerimeterMode::IncludesGateEdge);
        let model = model.replace("permod=0", &format!("permod={permod}"));
        let rgeo = u8::from(input.automatic_resistance);
        let minimum = u8::from(input.minimize_source);
        let fields = layout_fields(fields);
        let width = input.junction_width_per_finger_m * input.fingers;
        let deck = format!(
            "BSIM4 layout witness\nvd d 0 0.8\nvs s 0 0\nvg g 0 1.2\nvb b 0 -0.2\nm1 d g s b n l=1u w={width:e} nf={} geomod={} min={minimum} rgeomod={rgeo}{fields}\n{model}+ rsh={:e} dmcg={:e} dmci={:e} dmdg={:e} dmcgt={:e}\n.options temp=27 tnom=27 gmin=1e-14 reltol=1e-9 abstol=1e-18 vntol=1e-12 bypass=0\n.control\nset num_threads=1\nset numdgt=17\nop\nprint @m1[vbs] @m1[vds] @m1[ibd] @m1[ibs] @m1[gbd] @m1[gbs] @m1[capbd] @m1[capbs] vd#branch vs#branch\nquit\n.endc\n.end\n",
            input.fingers,
            input.geometry_mode,
            input.sheet_resistance_ohm,
            input.contact_gate_spacing_m,
            input.contact_isolation_spacing_m,
            input.merged_gate_spacing_m,
            input.test_spacing_correction_m
        );
        let asks = observe(&deck)?;
        assert_eq!(asks.len(), 10, "{deck}\n{asks:?}");
        let measured = [asks["vbs"] - asks["vds"], asks["vbs"]];
        let internal_source = -0.2 - asks["vbs"];
        let internal_drain = internal_source + asks["vds"];
        let actual_r = [
            (0.8 - internal_drain) / -asks["vd#branch"],
            internal_source / asks["vs#branch"],
        ];
        for (i, (geometry, voltage)) in prepared.junctions.into_iter().zip(measured).enumerate() {
            let point = coefficients(input.revision, 1, i == 0, true)
                .prepare(geometry, 300.15)?
                .evaluate(voltage)?;
            let label = format!("{input:?} {fields} terminal={i}");
            let [current, conductance, capacitance] = if i == 0 {
                ["ibd", "gbd", "capbd"]
            } else {
                ["ibs", "gbs", "capbs"]
            };
            close(
                &format!("{label} I"),
                1e-14f64.mul_add(voltage, point.current_a),
                asks[current],
                2e-8,
                1e-20,
            );
            close(
                &format!("{label} G"),
                point.conductance_s + 1e-14,
                asks[conductance],
                2e-8,
                1e-20,
            );
            close(
                &format!("{label} C"),
                point.capacitance_f,
                asks[capacitance],
                2e-8,
                1e-23,
            );
            close(
                &format!("{label} R"),
                prepared.nominal_resistance_ohm[i],
                actual_r[i],
                2e-6,
                1e-6,
            );
        }
        Ok(())
    }

    #[test]
    #[ignore = "requires independent ngspice 47 binary on PATH"]
    fn native_folded_geometry_and_sheet_resistance() -> TestResult {
        for revision in REVISIONS {
            for mode in 0..=10 {
                for minimize_source in [false, true] {
                    for fingers in [1., 2., 3., 4., 5.5] {
                        if mode >= 9 && fingers % 2. != 0. {
                            continue;
                        }
                        let mut input = layout(revision, mode, fingers, minimize_source);
                        // GEO5/7 with no corresponding end diffusion has a
                        // division by zero in the C resistance routine. The
                        // geometry itself is still independently testable.
                        let merged_end_absent =
                            (mode == 5 && fingers.trunc() % 2. == 0. && !minimize_source)
                                || (mode == 7 && fingers.trunc() % 2. == 0. && minimize_source);
                        if merged_end_absent {
                            input.automatic_resistance = false;
                        }
                        for (perimeter_mode, fields) in [
                            (
                                Bsim4PerimeterMode::SidewallOnly,
                                [Bsim4DiffusionOverrides::default(); 2],
                            ),
                            (
                                Bsim4PerimeterMode::IncludesGateEdge,
                                [
                                    Bsim4DiffusionOverrides {
                                        area_m2: Some(3e-12),
                                        perimeter_m: Some(15e-6),
                                        squares: Some(2.),
                                    },
                                    Bsim4DiffusionOverrides::default(),
                                ],
                            ),
                            (
                                Bsim4PerimeterMode::SidewallOnly,
                                [
                                    Bsim4DiffusionOverrides {
                                        area_m2: Some(0.),
                                        perimeter_m: Some(0.),
                                        squares: Some(0.),
                                    },
                                    Bsim4DiffusionOverrides::default(),
                                ],
                            ),
                        ] {
                            input.perimeter_mode = perimeter_mode;
                            compare_layout(input, fields)?;
                        }
                    }
                }
            }
        }
        Ok(())
    }
}

const fn layout(
    revision: Bsim4Revision,
    mode: u8,
    fingers: f64,
    minimize_source: bool,
) -> Bsim4NativeLayout {
    Bsim4NativeLayout {
        revision,
        junction_width_per_finger_m: 2e-6,
        fingers,
        geometry_mode: mode,
        minimize_source,
        perimeter_mode: Bsim4PerimeterMode::IncludesGateEdge,
        automatic_resistance: true,
        contact_gate_spacing_m: 0.3e-6,
        contact_isolation_spacing_m: 0.2e-6,
        merged_gate_spacing_m: 0.4e-6,
        test_spacing_correction_m: 0.1e-6,
        sheet_resistance_ohm: 100.,
    }
}

#[test]
fn explicit_zero_and_revision_resets_are_not_automatic_geometry() -> TestResult {
    for revision in REVISIONS {
        let input = layout(revision, 0, 4., false);
        let automatic = input.prepare([Bsim4DiffusionOverrides::default(); 2])?;
        assert!(
            automatic
                .junctions
                .iter()
                .all(|part| part.area_m2 > 0. && matches!(part.perimeter, Bsim4JunctionPerimeter::NativeSidewall(value) if value > 0.))
        );
        assert!(
            automatic
                .nominal_resistance_ohm
                .iter()
                .all(|value| *value > 0.)
        );
        let explicit = Bsim4DiffusionOverrides {
            area_m2: Some(0.),
            perimeter_m: Some(0.),
            squares: Some(0.),
        };
        let result = input.prepare([explicit, Bsim4DiffusionOverrides::default()]);
        if revision == Bsim4Revision::V450 {
            assert!(result.is_err()); // 4.5 subtracts gate edge, producing negative physical perimeter.
        } else {
            let result = result?;
            assert_eq!(result.junctions[0].area_m2, 0.);
            assert_eq!(result.junctions[0].sidewall_lengths()?.sidewall_m, 0.);
            assert_eq!(result.nominal_resistance_ohm[0], 0.);
            assert_eq!(result.junctions[1], automatic.junctions[1]);
            assert!(!result.reset_negative_perimeter[0]);
        }
        let negative = Bsim4DiffusionOverrides {
            area_m2: Some(-1e-12),
            perimeter_m: Some(-1e-6),
            squares: None,
        };
        let result = input.prepare([negative, Bsim4DiffusionOverrides::default()]);
        if revision == Bsim4Revision::V470 {
            let result = result?;
            assert!(result.reset_negative_area[0]);
            assert!(result.reset_negative_perimeter[0]);
            assert_eq!(result.junctions[0].area_m2, 0.);
            assert_eq!(result.junctions[0].sidewall_lengths()?.sidewall_m, 0.);
        } else {
            assert!(result.is_err());
        }
    }
    let input = layout(Bsim4Revision::V470, 9, 3., false);
    assert!(
        input
            .prepare([Bsim4DiffusionOverrides::default(); 2])
            .is_err()
    );
    Ok(())
}
#[test]
fn junction_taylor_chain_rule_and_distinct_guard_sites() -> TestResult {
    use model_kernel_api::taylor::{GuardRecorder, GuardTrace, arithmetic::Series};
    for revision in REVISIONS {
        for mode in 0..3 {
            for temperature in [273.15, 300.15, 358.15] {
                for empty in [false, true] {
                    let source = coefficients(revision, mode, false, true)
                        .prepare(geometry(false, 4., empty), temperature)?;
                    let drain = coefficients(revision, mode, true, true)
                        .prepare(geometry(true, 4., empty), temperature)?;
                    for voltage in [-3., -2.2, -1.7, -0.3, -1e-3, 0., 1e-3, 0.2, 0.6, 0.9] {
                        for rate in [-0.031, 0.027] {
                            let v = Series::from_coefficients([voltage, rate, -0.006, 0.001])?;
                            let mut trace = GuardTrace::default();
                            let mut recorder = GuardRecorder::new(&mut trace);
                            for (law, site) in [(source, 100), (drain, 114)] {
                                let scalar = law.evaluate(voltage)?;
                                let germ = law.evaluate_law(v, site, &mut recorder)?;
                                for (value, slope, reference, reference_slope, abs) in [
                                    (
                                        germ.current_a,
                                        germ.conductance_s,
                                        scalar.current_a,
                                        scalar.conductance_s,
                                        1e-27,
                                    ),
                                    (
                                        germ.charge_c,
                                        germ.capacitance_f,
                                        scalar.charge_c,
                                        scalar.capacitance_f,
                                        1e-30,
                                    ),
                                ] {
                                    close(
                                        "Taylor value",
                                        value.coefficient(0),
                                        reference,
                                        2e-12,
                                        abs,
                                    );
                                    close(
                                        "Taylor slope",
                                        slope.coefficient(0),
                                        reference_slope,
                                        2e-12,
                                        abs,
                                    );
                                    for degree in 0_u32..3 {
                                        let expected = (0..=degree)
                                            .map(|k| {
                                                slope.coefficient(k as usize)
                                                    * v.coefficient((degree + 1 - k) as usize)
                                                    * f64::from(degree + 1 - k)
                                            })
                                            .sum::<f64>();
                                        let actual = value.coefficient((degree + 1) as usize)
                                            * f64::from(degree + 1);
                                        close("Taylor chain rule", actual, expected, 2e-11, abs);
                                    }
                                }
                            }
                            assert!(!trace.records().is_empty());
                            let mut seen = std::collections::BTreeSet::new();
                            for guard in trace.records() {
                                assert!((100..128).contains(&guard.site));
                                assert!(seen.insert(guard.site));
                            }
                        }
                    }
                }
            }
        }
    }
    Ok(())
}
