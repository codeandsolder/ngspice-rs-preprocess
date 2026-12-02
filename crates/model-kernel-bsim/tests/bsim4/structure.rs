use super::{
    Bsim4Group, Bsim4ModelDefaults, Case, REVISIONS, Real, TestResult, complex_point, sample,
};
use model_kernel_api::derivative::Pattern;
use model_kernel_bsim::bsim4::{Bsim4Layout, Compiled};
use std::sync::Arc;

fn row_columns(pattern: &Pattern, row: usize) -> Vec<usize> {
    pattern
        .coordinates()
        .filter_map(|(r, c)| (r == row).then_some(c))
        .collect()
}

fn column_rows(pattern: &Pattern, column: usize) -> Vec<usize> {
    pattern
        .coordinates()
        .filter_map(|(r, c)| (c == column).then_some(r))
        .collect()
}

fn check_indices(mut actual: Vec<usize>, expected: impl IntoIterator<Item = usize>) {
    let mut expected = expected.into_iter().collect::<Vec<_>>();
    expected.sort_unstable();
    expected.dedup();
    actual.sort_unstable();
    assert_eq!(actual, expected);
}

fn check_deficit(layout: Bsim4Layout, g: &Pattern, c: &Pattern, y: &Pattern) {
    if let Some(state) = layout.deficit {
        let [drain, gate, source, _] = layout.intrinsic;
        let controls = layout.intrinsic.into_iter().chain([state]);
        check_indices(row_columns(g, state), controls.clone());
        check_indices(row_columns(c, state), controls);
        check_indices(column_rows(g, state), [drain, gate, source, state]);
        check_indices(column_rows(c, state), [state]);
        check_indices(row_columns(y, state), [state]);
        check_indices(column_rows(y, state), [state]);
    } else {
        for row in layout.intrinsic {
            for column in layout.intrinsic {
                assert!(c.slot(row, column).is_some());
            }
        }
    }
}

fn check_external(case: Case, layout: Bsim4Layout, g: &Pattern, c: &Pattern) {
    for (external, prime) in [(0, layout.intrinsic[0]), (2, layout.intrinsic[2])] {
        if external != prime {
            check_indices(
                row_columns(g, external),
                layout.intrinsic.into_iter().chain([external]),
            );
            assert_eq!(row_columns(c, external), [] as [usize; 0]);
        }
    }
    if case.gate != 0 {
        if case.gate == 2 {
            check_indices(row_columns(g, 1), layout.intrinsic.into_iter().chain([1]));
        } else {
            check_indices(row_columns(g, 1), [1, layout.overlap_gate]);
        }
        assert_eq!(row_columns(c, 1), [] as [usize; 0]);
    }
    if case.body != 0 {
        check_indices(
            row_columns(g, 3),
            [
                3,
                layout.intrinsic[3],
                layout.junction_bulk[0],
                layout.junction_bulk[1],
            ],
        );
        assert_eq!(row_columns(c, 3), [] as [usize; 0]);
    }
}

fn check_topology(case: Case) -> TestResult {
    let (artifact, prepared) = case.compile()?;
    let layout = artifact.metadata(&prepared)?.layout;
    let residual = &artifact.descriptor().residual;
    let g = residual.conductance();
    let c = residual.capacitance();
    let y = residual.admittance().ok_or("missing AC support")?;
    check_external(case, layout, g, c);
    check_deficit(layout, g, c, y);
    if layout.width == 4 {
        assert!(g.is_dense() && c.is_dense() && y.is_dense());
    } else {
        assert!(g.slots() + c.slots() < 2 * layout.width * layout.width);
    }
    // Runtime scatter rejects any nonzero contribution to an absent
    // slot, including candidate-independent branches at reverse bias.
    for reverse in [false, true] {
        let x = Case { reverse, ..case }.coordinates(&artifact);
        sample(&artifact, &prepared, &x)?;
        complex_point(&artifact, &prepared, &x, 1e9)?;
    }
    Ok(())
}

#[test]
fn all_native_topologies_preserve_independent_physical_support() -> TestResult {
    for revision in REVISIONS {
        for sign in [1., -1.] {
            for gate in 0..=3 {
                for body in 0..=2 {
                    for series in 0..=1 {
                        for nqs in [false, true] {
                            for ac_nqs in [false, true] {
                                check_topology(Case {
                                    revision,
                                    sign,
                                    gate,
                                    body,
                                    series,
                                    nqs,
                                    ac_nqs,
                                    thermal: 0,
                                    reverse: false,
                                })?;
                            }
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

fn ohmic_case(case: Case) -> TestResult<Compiled> {
    let mut fields = case.model_fields();
    for (name, value) in &mut fields {
        if *name == "rsh" {
            *value = Real(25.);
        }
    }
    let model = Bsim4ModelDefaults::prepare(case.revision, fields, 300.15)?;
    let inputs = Case::instance_fields()
        .into_iter()
        .map(|(name, value)| (name.to_owned(), value))
        .collect();
    Arc::new(Bsim4Group::new(model, vec![inputs], false)?)
        .compile(330.15, 1e-12, &[[1; 16]])?
        .pop()
        .ok_or_else(|| "missing ohmic occurrence".into())
}

#[test]
fn ohmic_prime_support_is_local_and_storage_free() -> TestResult {
    for revision in REVISIONS {
        let case = Case {
            revision,
            sign: 1.,
            gate: 1,
            body: 1,
            series: 0,
            nqs: false,
            ac_nqs: false,
            thermal: 0,
            reverse: false,
        };
        let (artifact, prepared) = ohmic_case(case)?;
        let layout = artifact.metadata(&prepared)?.layout;
        let residual = &artifact.descriptor().residual;
        for (external, prime) in [(0, layout.intrinsic[0]), (2, layout.intrinsic[2])] {
            assert_ne!(external, prime);
            check_indices(
                row_columns(residual.conductance(), external),
                [external, prime],
            );
            assert_eq!(
                row_columns(residual.capacitance(), external),
                [] as [usize; 0]
            );
        }
        let x = case.coordinates(&artifact);
        sample(&artifact, &prepared, &x)?;
        complex_point(&artifact, &prepared, &x, 1e9)?;
    }
    Ok(())
}
