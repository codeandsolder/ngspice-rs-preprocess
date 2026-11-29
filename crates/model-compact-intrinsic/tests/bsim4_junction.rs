use model_compact_intrinsic::{
    Bsim4DiodeLaw, Bsim4JunctionComponent, Bsim4JunctionGeometry, Bsim4JunctionModel,
    Bsim4JunctionRevision, Bsim4Tunneling, MosDepletionShape, MosDepletionTemperatureCoefficients,
    MosJunctionBandgap,
};

type TestResult<T = ()> = Result<T, Box<dyn std::error::Error>>;

const REVISIONS: [Bsim4JunctionRevision; 3] = [
    Bsim4JunctionRevision::V450,
    Bsim4JunctionRevision::V464,
    Bsim4JunctionRevision::V470,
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
    revision: Bsim4JunctionRevision,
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
    let shared_emission = !drain || revision == Bsim4JunctionRevision::V450;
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
        tunneling_width_m: if revision == Bsim4JunctionRevision::V450 {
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

fn geometry(drain: bool, fingers: f64, empty: bool) -> Bsim4JunctionGeometry {
    Bsim4JunctionGeometry {
        area_m2: if empty {
            0.
        } else if drain {
            3e-12
        } else {
            2e-12
        },
        sidewall_m: if empty {
            0.
        } else if drain {
            5e-6
        } else {
            4e-6
        },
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
        let expected = if revision == Bsim4JunctionRevision::V450 {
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

    fn model_card(
        revision: Bsim4JunctionRevision,
        mode: usize,
        polarity: &str,
        tunneling: bool,
    ) -> String {
        let version = match revision {
            Bsim4JunctionRevision::V450 => "4.5.0",
            Bsim4JunctionRevision::V464 => "4.6.4",
            Bsim4JunctionRevision::V470 => "4.7.0",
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
                if revision != Bsim4JunctionRevision::V450 && drain {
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
        if revision == Bsim4JunctionRevision::V450 {
            card.push_str("+ njts=10 njtssw=14 njtsswg=18 tnjts=0.1 tnjtssw=0.2 tnjtsswg=0.3\n");
        } else {
            // The common source coefficients use the unsuffixed names.
            card.push_str(
                "+ njts=10 njtssw=14 njtsswg=18 tnjts=0.1 tnjtssw=0.2 tnjtsswg=0.3 jtweff=1u\n",
            );
        }
        card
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
                let name = name.trim().strip_prefix("@m1[")?.strip_suffix(']')?;
                Some((name.into(), value.trim().parse().ok()?))
            })
            .collect())
    }

    fn compare(
        revision: Bsim4JunctionRevision,
        mode: usize,
        sign: f64,
        temp: f64,
        fingers: f64,
        empty: bool,
        bias: [f64; 2],
        tunneling: bool,
    ) -> TestResult {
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
            sign * (-1.),
            sign * vbs,
            2e-6 * fingers,
            drain.area_m2,
            source.area_m2,
            drain.sidewall_m,
            source.sidewall_m
        );
        let asks = observe(&deck)?;
        assert_eq!(asks.len(), 8, "{deck}\n{asks:?}");
        let measured = [asks["vbs"] - asks["vds"], asks["vbs"]];
        for (i, (geometry, voltage)) in [drain, source].into_iter().zip(measured).enumerate() {
            close("applied bias", voltage, bias[i], 1e-8, 1e-11);
            let point = coefficients(revision, mode, i == 0, tunneling)
                .prepare(geometry, temp + 273.15)?
                .evaluate(voltage)?;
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
                                    revision, mode, sign, temp, fingers, empty, bias, tunneling,
                                )?;
                            }
                        }
                    }
                }
            }
        }
        Ok(())
    }
}
