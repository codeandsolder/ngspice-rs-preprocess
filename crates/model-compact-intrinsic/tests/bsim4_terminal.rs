use model_compact_intrinsic::{
    Bsim4Bias, Bsim4InstanceDefaults, Bsim4ModelDefaults, Bsim4Revision, ParameterValue,
    PreparedBsim4NativeOccurrence,
};
use model_kernel_api::taylor::{GuardRecorder, arithmetic::Series};

mod bsim4_fixture;
use bsim4_fixture::{Case, TestResult};

struct Witness<'a> {
    case: &'a Case<'a>,
    normalized: [f64; 3],
    polarity: f64,
}

impl<'a> Witness<'a> {
    fn new(case: &'a Case<'a>) -> TestResult<Self> {
        let get = |name| Self::field(case, name);
        Ok(Self {
            case,
            normalized: [get("vgs")?, get("vds")?, get("vbs")?],
            polarity: get("sign")?,
        })
    }

    fn field(case: &Case<'_>, name: &str) -> TestResult<f64> {
        case.expected
            .iter()
            .find(|(key, _)| *key == name)
            .map(|(_, value)| *value)
            .ok_or_else(|| format!("missing witness {name}").into())
    }

    fn bias(&self, axis: usize) -> TestResult<Bsim4Bias<Series>> {
        let [gate, drain, bulk] = self.normalized;
        let rate = |index| if axis == index { self.polarity } else { 0. };
        Ok(Bsim4Bias {
            gate: Series::from_coefficients([gate, rate(0)])?,
            drain: Series::from_coefficients([drain, rate(1)])?,
            bulk: Series::from_coefficients([bulk, rate(2)])?,
        })
    }

    fn compare(&self, field: &str, actual: f64, absolute: f64) -> TestResult {
        let actual = actual * self.polarity * 2.;
        let expected = Self::field(self.case, field)?;
        let tolerance = 1e-7_f64.mul_add(expected.abs().max(actual.abs()), absolute);
        assert!(
            actual.is_finite() && (actual - expected).abs() <= tolerance,
            "{} {} {field}: {actual:.17e} expected {expected:.17e}",
            self.case.revision.version(),
            self.case.label
        );
        Ok(())
    }

    fn compare_point(&self, prepared: &PreparedBsim4NativeOccurrence) -> TestResult<usize> {
        let mut count = 0;
        for (axis, name) in ["g", "d", "b"].into_iter().enumerate() {
            let bias = self.bias(axis)?;
            let point =
                prepared.quasistatic_terminals(bias, 1e-18, &mut GuardRecorder::disabled())?;
            let i = point.currents;
            let currents = [i.gate, i.drain, i.source, i.bulk];
            let legacy = self.case.revision == Bsim4Revision::V450;
            let q = if legacy {
                // 4.5.0 reports intrinsic charges, not the assembled charge.
                prepared
                    .intrinsic()
                    .evaluate(bias, &mut GuardRecorder::disabled())?
                    .charges
            } else {
                point.charges
            };
            let charges = [q.gate, q.drain, q.source, q.bulk];
            let prefix = if legacy { "f" } else { "" };
            for (index, terminal) in ["g", "d", "s", "b"].into_iter().enumerate() {
                if axis == 0 {
                    self.compare(
                        &format!("i{terminal}"),
                        currents[index].coefficient(0),
                        1e-16,
                    )?;
                    count += 1;
                }
                self.compare(
                    &format!("{prefix}g{terminal}{name}"),
                    currents[index].coefficient(1),
                    1e-14,
                )?;
                self.compare(
                    &format!("{prefix}c{terminal}{name}"),
                    charges[index].coefficient(1),
                    1e-22,
                )?;
                count += 2;
            }
        }
        Ok(count)
    }
}

#[test]
fn native_terminal_values_and_physical_derivatives() -> TestResult {
    let mut compared = 0;
    for case in bsim4_fixture::cases(include_str!("fixtures/bsim4/terminal.tsv")) {
        let case = case?;
        let [length, width, nf] = case.geometry.ok_or("missing geometry")?;
        let model = Bsim4ModelDefaults::prepare(case.revision, case.model_inputs.clone(), 300.15)?;
        let instance = Bsim4InstanceDefaults::prepare(
            &model,
            [
                ("l", ParameterValue::Real(length)),
                ("w", ParameterValue::Real(width)),
                ("nf", ParameterValue::Real(nf)),
                ("ad", ParameterValue::Real(1e-12)),
                ("as", ParameterValue::Real(1.2e-12)),
                ("pd", ParameterValue::Real(10e-6)),
                ("ps", ParameterValue::Real(11e-6)),
                ("m", ParameterValue::Real(2.)),
            ]
            .into_iter()
            .chain(case.instance_inputs.iter().cloned()),
            1.,
        )?;
        let prepared = model.prepare_native_occurrences(&[instance], case.temperature)?;
        compared += Witness::new(&case)?.compare_point(&prepared[0])?;
    }
    assert_eq!(compared, 3024);
    Ok(())
}

#[test]
fn legacy_ac_conductance_is_not_the_dc_derivative() -> TestResult {
    let case = bsim4_fixture::cases(include_str!("fixtures/bsim4/terminal.tsv"))
        .nth(7)
        .ok_or("missing legacy AC witness")??;
    assert_eq!(case.revision, Bsim4Revision::V450);
    assert_eq!(case.label, "7");
    let ac = Witness::field(&case, "gdb")?;
    let dc = Witness::field(&case, "fgdb")?;
    assert!((ac - dc).abs() > 1e-5 * dc.abs());
    assert!((dc - 2.918_696_997_283_864_5e-4).abs() < 1e-12 * dc.abs());
    Ok(())
}
