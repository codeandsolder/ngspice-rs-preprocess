//! Native physical gate-depletion and GIDL witnesses.
use super::bsim3_soi_charge_common::{close, fixture};
use model_compact_intrinsic::{ModelError, ModelVariant, MosPolarity};
use model_kernel_api::taylor::{GuardRecorder, GuardTrace, arithmetic::Series};

type TestResult = Result<(), Box<dyn std::error::Error>>;

fn compare(variant: ModelVariant, text: &str) -> TestResult {
    let (prepared, _, records) = fixture(variant, text)?;
    assert_eq!(records.lines().count(), 24);
    let polarity = match prepared.polarity() {
        MosPolarity::Nmos => 1.0,
        MosPolarity::Pmos => -1.0,
    };
    for line in records.lines() {
        let values: Vec<f64> = line.split('\t').map(str::parse).collect::<Result<_, _>>()?;
        let [
            vgs,
            vds,
            effective,
            gate_slope,
            drain,
            source,
            dg,
            sg,
            local_dd,
        ]: [f64; 9] = values.try_into().map_err(|_| "gate witness columns")?;
        let inverse = polarity * vds < 0.0;
        let drain_slopes = if inverse {
            [-dg, -sg - local_dd]
        } else {
            [local_dd, 0.0]
        };
        let expected = [(drain, dg, drain_slopes[0]), (source, sg, drain_slopes[1])];
        let point = prepared.evaluate_gate(vgs, vds, &mut GuardRecorder::disabled())?;
        close(
            point.effective_gate,
            effective,
            vgs.abs().max(vds.abs()).max(1.0),
            line,
        );
        close(point.gate_slope, gate_slope, 1.0, line);
        let gate = Series::from_coefficients([vgs, 0.13, -0.01, 0.02, 0.0, 0.0, 0.0])?;
        let ds = Series::from_coefficients([vds, -0.07, 0.01, 0.02, 0.0, 0.0, 0.0])?;
        let mut trace = GuardTrace::default();
        let germ = prepared.evaluate_gate(gate, ds, &mut GuardRecorder::new(&mut trace))?;
        let mut sites = std::collections::BTreeSet::new();
        assert!(
            trace
                .records()
                .iter()
                .all(|guard| (17..=22).contains(&guard.site) && sites.insert(guard.site))
        );
        if variant == ModelVariant::Bsim3SoiFd {
            assert!(sites.iter().all(|site| *site < 19));
        }
        let mode_gate = if inverse { gate - ds } else { gate };
        for degree in 1..=6_u32 {
            let derivative = (1..=degree)
                .map(|k| {
                    f64::from(k)
                        * mode_gate.coefficient(k as usize)
                        * germ.gate_slope.coefficient((degree - k) as usize)
                })
                .sum::<f64>();
            close(
                germ.effective_gate.coefficient(degree as usize) * f64::from(degree),
                derivative,
                1.0,
                "effective gate Taylor chain rule",
            );
        }
        for (index, (current, gate_slope, drain_slope)) in expected.into_iter().enumerate() {
            let actual = &point.leakage[index];
            let scale = gate_slope.abs().max(drain_slope.abs()).max(current.abs());
            close(actual.current, current, scale, line);
            close(actual.gate_slope, gate_slope, scale, line);
            close(actual.drain_slope, drain_slope, scale, line);
            let series = &germ.leakage[index];
            close(series.current.coefficient(0), actual.current, scale, line);
            for degree in 1..=6_u32 {
                let derivative = (1..=degree)
                    .map(|k| {
                        f64::from(k)
                            * (gate.coefficient(k as usize)
                                * series.gate_slope.coefficient((degree - k) as usize)
                                + ds.coefficient(k as usize)
                                    * series.drain_slope.coefficient((degree - k) as usize))
                    })
                    .sum::<f64>();
                close(
                    series.current.coefficient(degree as usize) * f64::from(degree),
                    derivative,
                    scale,
                    "GIDL Taylor chain rule",
                );
            }
        }
    }
    assert_eq!(
        prepared.evaluate_gate(f64::NAN, 0.0, &mut GuardRecorder::disabled()),
        Err(ModelError::InvalidPhysicalParameter("SOI gate voltage"))
    );
    Ok(())
}

#[test]
fn native_gate_depletion_and_gidl() -> TestResult {
    macro_rules! cases {
        ($($case:literal),+ $(,)?) => {{
            $(
                compare(ModelVariant::Bsim3SoiFd,include_str!(concat!("../fixtures/bsim3-soi-gate/55-",$case,".txt")))?;
                compare(ModelVariant::Bsim3SoiDd,include_str!(concat!("../fixtures/bsim3-soi-gate/56-",$case,".txt")))?;
                compare(ModelVariant::Bsim3SoiPd,include_str!(concat!("../fixtures/bsim3-soi-gate/57-",$case,".txt")))?;
            )+
        }};
    }
    cases!("default", "active", "cold-p", "tail", "upper");
    Ok(())
}
