use model_kernel_api::{
    Result,
    taylor::arithmetic::{Scalar, Series},
};
use model_kernel_mextram::{
    BaseTransport, Charge, CollectorTransport, Junctions, Model, Noise, Polarity, Prepared,
    Resistances, Substrate, Temperature, TemperatureCoefficients, Thermal,
};

const WIDTH: usize = 43;

fn custom(polarity: Polarity) -> Model {
    Model {
        polarity,
        base: BaseTransport {
            is: 35e-18,
            ik: 0.08,
            bf: 180.,
            bri: 9.,
            ibf: 8e-15,
            mlf: 1.7,
            ibr: 3e-15,
            izeb: 2e-12,
            nzeb: 19.,
            vef: 55.,
            ver: 3.1,
            deg: 0.04,
            ..BaseTransport::default()
        },
        collector: CollectorTransport {
            ihc: 0.006,
            ..CollectorTransport::default()
        },
        resistances: Resistances {
            re: 4.,
            rbc: 20.,
            rbv: 15.,
            rcc: 8.,
            rcblx: 2.,
            rcbli: 3.,
            rcv: 130.,
            scrcv: 1100.,
        },
        junctions: Junctions {
            cje: 65e-15,
            cjc: 90e-15,
            vde: 0.9,
            vdc: 0.72,
            pe: 0.36,
            pc: 0.47,
            xp: 0.22,
            ..Junctions::default()
        },
        charge: Charge {
            taue: 3e-12,
            taub: 6e-12,
            tepi: 35e-12,
            taur: 400e-12,
            ..Charge::default()
        },
        temperature: TemperatureCoefficients {
            tref: 5.,
            dta: 7.,
            aqbo: 0.43,
            ae: 0.2,
            ab: 1.3,
            aepi: 2.1,
            aex: 0.8,
            ac: 1.7,
            acbl: 1.8,
            dais: 0.15,
            dvgbf: 0.037,
            dvgbr: 0.063,
            vgb: 1.12,
            vgc: 1.24,
            vgj: 1.1,
            vgzeb: 1.08,
            avgeb: 0.0005,
            tvgeb: 500.,
            dvgte: 0.08,
        },
        noise: Noise {
            af: 1.8,
            kf: 17e-12,
            kfn: 24e-12,
            ..Noise::default()
        },
        substrate: Substrate {
            iss: 60e-18,
            icss: 7e-18,
            iks: 0.0003,
            cjs: 220e-15,
            vds: 0.66,
            ps: 0.38,
            as_: 1.3,
            asub: 1.9,
            ..Substrate::default()
        },
        thermal: Thermal {
            rth: 260.,
            cth: 4e-9,
            ath: 1.2,
        },
        ..Model::default()
    }
}

fn flatten<S: Scalar>(prepared: &Prepared, temperature: Temperature<S>) -> [S; WIDTH] {
    let junction = temperature.junction;
    let resistance = temperature.resistance;
    let transport = temperature.transport;
    let substrate = temperature.substrate;
    let storage = temperature.storage;
    [
        temperature.kelvin,
        S::constant(prepared.ambient()),
        temperature.vt,
        junction.vde,
        junction.vdc,
        junction.vds,
        junction.cje,
        junction.cjc,
        junction.cjs,
        junction.xp,
        resistance.re,
        resistance.rbc,
        resistance.rbv,
        resistance.rcc,
        resistance.rcblx,
        resistance.rcbli,
        resistance.rcv,
        transport.bf,
        transport.bri,
        transport.is,
        transport.ik,
        transport.ibf,
        transport.ibr,
        substrate.iss,
        substrate.icss,
        substrate.iks,
        transport.vef,
        transport.ver,
        storage.taue,
        storage.taub,
        storage.tepi,
        storage.taur,
        transport.bn,
        transport.deg,
        transport.nzeb,
        transport.izeb,
        S::constant(prepared.thermal_resistance()),
        S::constant(prepared.noise().kf),
        S::constant(prepared.noise().kfn),
        S::constant(prepared.thermal_capacitance()),
        resistance.scrcv,
        resistance.ihc,
        transport.vgzeb,
    ]
}

fn close(actual: f64, expected: f64, scale: f64, case: &str, name: &str) {
    // Relative error for nonzero coefficients; derivative absolute floor
    // proportional to the coefficient's physical scale (not to one ampere).
    let tolerance = 1e-14_f64.mul_add(scale, 3e-11 * expected.abs());
    assert!(
        (actual - expected).abs() <= tolerance,
        "{case} {name}: {actual:.17e} vs {expected:.17e}, tolerance {tolerance:e}"
    );
}

#[test]
fn independent_temperature_coefficients_and_derivatives()
-> std::result::Result<(), Box<dyn std::error::Error>> {
    let mut lines = include_str!("fixtures/temperature.tsv").lines();
    let header = lines.next().ok_or("missing temperature reference header")?;
    let names = header.split_whitespace().collect::<Vec<_>>();
    assert_eq!(names.len(), 5 + 2 * WIDTH);
    for line in lines {
        let row: Vec<_> = line.split_whitespace().collect();
        assert_eq!(row.len(), names.len());
        let polarity = if row[0] == "1" {
            Polarity::Npn
        } else {
            Polarity::Pnp
        };
        let ambient = row[1].parse::<f64>()? + 273.15;
        let rise = row[2].parse::<f64>()?;
        let multiplicity = row[3].parse::<f64>()?;
        let mut model = Model {
            polarity,
            ..Model::default()
        };
        match row[4] {
            "custom" => model = custom(polarity),
            "zero_substrate" => {
                model.substrate.iss = 0.;
                model.substrate.icss = 0.;
            }
            "default" => {}
            other => return Err(format!("unknown reference variant {other}").into()),
        }
        let p = model.prepare(ambient, multiplicity)?;
        let local = p.ambient() + rise;
        let actual = flatten(&p, p.at_temperature(local)?);
        let germ = Series::from_coefficients([local, 1.])?;
        let derivative = flatten(&p, p.at_temperature(germ)?);
        let case = row[..5].join(" ");
        for i in 0..WIDTH {
            let expected = row[5 + i].parse::<f64>()?;
            let slope = row[5 + WIDTH + i].parse::<f64>()?;
            close(actual[i], expected, 0., &case, names[5 + i]);
            close(derivative[i].value(), expected, 0., &case, names[5 + i]);
            close(
                derivative[i].coefficient(1),
                slope,
                expected.abs(),
                &case,
                names[5 + WIDTH + i],
            );
        }
    }
    Ok(())
}

#[test]
fn invalid_domains_fail_before_physical_evaluation() -> Result<()> {
    for ambient in [0., -1., f64::INFINITY, f64::NAN] {
        assert!(Model::default().prepare(ambient, 1.).is_err());
    }
    for copies in [0., -1., f64::INFINITY, f64::NAN] {
        assert!(Model::default().prepare(300., copies).is_err());
    }
    let mut model = Model::default();
    model.junctions.pe = 1.;
    assert!(model.prepare(300., 1.).is_err());
    model.junctions.pe = 0.5;
    model.charge.taub = 0.;
    model.charge.tepi = 0.;
    assert!(model.prepare(300., 1.).is_err());
    let p = Model::default().prepare(300., 1.)?;
    assert!(p.at_temperature(-1.).is_err());
    Ok(())
}
