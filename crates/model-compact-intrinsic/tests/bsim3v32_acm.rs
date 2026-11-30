use model_compact_intrinsic::{
    BoundParameters, ModelVariant, MosPolarity, ParameterScope,
    ParameterValue::{Integer, Real, Text},
    bsim3v32::OccurrenceState,
    bsim3v33::{ModelDefaults, ModelSetup, PreparedInstance},
};

type TestResult<T = ()> = Result<T, Box<dyn std::error::Error>>;

#[derive(Clone, Copy)]
struct Case<'a> {
    version: &'a str,
    sign: f64,
    temperature: f64,
    acm: i32,
    calcacm: i32,
    ijth: f64,
    geo: i32,
    geometry: usize,
}

impl<'a> Case<'a> {
    fn parse(fields: &mut std::str::SplitWhitespace<'a>) -> TestResult<Self> {
        Ok(Self {
            version: fields.next().ok_or("version")?,
            sign: fields.next().ok_or("polarity")?.parse()?,
            temperature: fields.next().ok_or("temperature")?.parse()?,
            acm: fields.next().ok_or("acm")?.parse()?,
            calcacm: fields.next().ok_or("calcacm")?.parse()?,
            ijth: fields.next().ok_or("ijth")?.parse()?,
            geo: fields.next().ok_or("geo")?.parse()?,
            geometry: fields.next().ok_or("geometry")?.parse()?,
        })
    }

    fn prepare(self) -> TestResult<PreparedInstance> {
        let model = BoundParameters::bind(
            ModelVariant::Bsim3V32,
            ParameterScope::Model,
            [
                ("version", Text(self.version.to_owned())),
                ("acm", Integer(self.acm)),
                ("calcacm", Integer(self.calcacm)),
                ("ijth", Real(self.ijth)),
                ("wmlt", Real(0.8)),
                ("xw", Real(1e-6)),
                ("hdif", Real(2e-6)),
                ("ld", Real(0.2e-6)),
                ("ldif", Real(0.5e-6)),
                ("rsh", Real(45.)),
                ("rd", Real(90.)),
                ("rs", Real(70.)),
                ("rdc", Real(3.)),
                ("rsc", Real(4.)),
                ("cj", Real(0.001)),
                ("cjsw", Real(2e-10)),
                ("cjswg", Real(3e-10)),
                ("js", Real(0.1)),
                ("jsw", Real(2e-8)),
                ("pb", Real(0.9)),
                ("pbsw", Real(0.8)),
                ("pbswg", Real(0.7)),
                ("mj", Real(0.5)),
                ("mjsw", Real(0.3)),
                ("mjswg", Real(0.2)),
                ("nj", Real(1.2)),
                ("xti", Real(3.)),
                ("tcj", Real(0.001)),
                ("tcjsw", Real(0.002)),
                ("tcjswg", Real(0.003)),
                ("tpb", Real(0.001)),
                ("tpbsw", Real(0.0015)),
                ("tpbswg", Real(0.002)),
            ],
        )?;
        let polarity = if self.sign > 0. {
            MosPolarity::Nmos
        } else {
            MosPolarity::Pmos
        };
        let defaults = ModelDefaults::prepare_v32(&model, polarity, 300.15)?;
        let mut setup = ModelSetup::new(defaults, self.temperature + 273.15)?;
        let mut parameters = vec![
            ("l", Real(2e-6)),
            ("w", Real(10e-6)),
            ("m", Real(2.)),
            ("geo", Integer(self.geo)),
        ];
        let geometry: &[(&str, f64)] = match self.geometry {
            0 => &[],
            1 => &[("ad", 12e-12), ("ps", 4e-6), ("nrs", 3.)],
            2 => &[
                ("ad", 0.),
                ("as", 0.),
                ("pd", 0.),
                ("ps", 0.),
                ("nrd", 0.),
                ("nrs", 0.),
            ],
            3 => &[
                ("ad", 4e-12),
                ("as", 15e-12),
                ("pd", 3e-6),
                ("ps", 20e-6),
                ("nrd", 2.),
                ("nrs", 4.),
            ],
            _ => return Err("geometry case".into()),
        };
        parameters.extend(geometry.iter().map(|(name, value)| (*name, Real(*value))));
        let bound =
            BoundParameters::bind(ModelVariant::Bsim3V32, ParameterScope::Instance, parameters)?;
        let state = OccurrenceState::from_bound(bound)?.next_setup(setup.defaults())?;
        Ok(setup.prepare_v32_instance(&state)?)
    }
}

fn close(actual: f64, expected: f64, relative: f64, absolute: f64, row: &str, field: &str) {
    let tolerance = relative.mul_add(actual.abs().max(expected.abs()), absolute);
    assert!(
        (actual - expected).abs() <= tolerance,
        "{field}: {actual:.17e} != {expected:.17e}; {row}"
    );
}

#[test]
fn native_acm_junction_geometry_and_resistance() -> TestResult {
    let mut count = 0;
    for row in include_str!("fixtures/bsim3v32-acm.tsv")
        .lines()
        .filter(|row| !row.starts_with('#'))
    {
        let mut fields = row.split_whitespace();
        let case = Case::parse(&mut fields)?;
        let values = fields
            .map(str::parse::<f64>)
            .collect::<Result<Vec<_>, _>>()?;
        let [
            body,
            cap_d,
            cap_s,
            current_d,
            current_s,
            slope_d,
            slope_s,
            vbs,
            vds,
            supply_d,
            supply_s,
        ] = values.as_slice()
        else {
            return Err("malformed ACM witness".into());
        };
        let prepared = case.prepare()?;
        let voltages = [vbs - vds, *vbs];
        let multiplier = prepared.setup().multiplier;
        for (index, junction) in prepared.setup().junctions().iter().enumerate() {
            let voltage = voltages[index];
            let point = junction.evaluate(voltage)?;
            close(
                multiplier * point.capacitance_f,
                [*cap_d, *cap_s][index],
                2e-6,
                1e-24,
                row,
                "capacitance",
            );
            close(
                multiplier * 1e-12_f64.mul_add(voltage, point.current_a),
                [*current_d, *current_s][index],
                2e-6,
                1e-19,
                row,
                "current",
            );
            close(
                multiplier * (point.conductance_s + 1e-12),
                [*slope_d, *slope_s][index],
                2e-6,
                1e-19,
                row,
                "conductance",
            );
            let intrinsic_voltage = case.sign * (body - voltage);
            let predicted = [*supply_d, *supply_s][index] * junction.resistance_ohm() / multiplier;
            close(
                predicted,
                intrinsic_voltage,
                2e-6,
                2e-12,
                row,
                "series voltage drop",
            );
        }
        count += 1;
    }
    assert_eq!(count, 16_384);
    Ok(())
}
