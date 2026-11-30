use std::collections::{BTreeMap, BTreeSet};

use model_compact_intrinsic::{
    Bsim4AxisCorrections, Bsim4BinUnit, Bsim4EffectiveSize, Bsim4Revision, Bsim4SizeCoefficient,
    Bsim4SizeModel, Bsim4SizeTerms,
};

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

fn close(actual: f64, expected: f64) {
    let tolerance = 8e-15 * expected.abs().max(1e-30);
    assert!(
        (actual - expected).abs() <= tolerance,
        "{actual:.17e} != {expected:.17e}"
    );
}

struct Case {
    model: Bsim4SizeModel,
    geometry: [f64; 3],
    unit: Bsim4BinUnit,
}

fn cases() -> [Case; 4] {
    [
        Case {
            model: Bsim4SizeModel::default(),
            geometry: [1e-6, 8e-6, 4.],
            unit: Bsim4BinUnit::Micrometre,
        },
        Case {
            model: Bsim4SizeModel {
                xl_m: 1e-8,
                xw_m: -2e-8,
                length: Bsim4AxisCorrections {
                    dc_offset_m: 2e-8,
                    dc_terms: Bsim4SizeTerms {
                        length: 3e-15,
                        width: 5e-15,
                        cross: -1e-21,
                    },
                    ..Bsim4AxisCorrections::default()
                },
                width: Bsim4AxisCorrections {
                    dc_offset_m: -1e-8,
                    dc_terms: Bsim4SizeTerms {
                        length: 8e-15,
                        width: -4e-15,
                        cross: 3e-21,
                    },
                    ..Bsim4AxisCorrections::default()
                },
                junction_offset_m: None,
            },
            geometry: [2e-6, 7e-6, 2.],
            unit: Bsim4BinUnit::Metre,
        },
        Case {
            model: Bsim4SizeModel {
                length: Bsim4AxisCorrections {
                    dc_offset_m: 1e-8,
                    dc_terms: Bsim4SizeTerms {
                        length: 1e-12,
                        width: -1e-13,
                        cross: 1e-17,
                    },
                    length_exponent: 0.5,
                    width_exponent: 0.75,
                    cv_offset_m: Some(0.),
                    cv_terms: [Some(0.), Some(3e-13), Some(0.)],
                },
                width: Bsim4AxisCorrections {
                    dc_offset_m: 2e-8,
                    dc_terms: Bsim4SizeTerms {
                        length: 1e-17,
                        width: 2e-12,
                        cross: -2e-21,
                    },
                    length_exponent: 1.25,
                    width_exponent: 0.5,
                    cv_offset_m: Some(0.),
                    cv_terms: [Some(0.); 3],
                },
                junction_offset_m: Some(-1e-8),
                ..Bsim4SizeModel::default()
            },
            geometry: [0.18e-6, 1.6e-6, 3.],
            unit: Bsim4BinUnit::Micrometre,
        },
        Case {
            model: Bsim4SizeModel {
                length: Bsim4AxisCorrections {
                    dc_offset_m: -3e-9,
                    ..Bsim4AxisCorrections::default()
                },
                width: Bsim4AxisCorrections {
                    dc_offset_m: 8e-9,
                    cv_offset_m: Some(15e-9),
                    cv_terms: [Some(2e-15), Some(4e-15), Some(1e-21)],
                    ..Bsim4AxisCorrections::default()
                },
                ..Bsim4SizeModel::default()
            },
            geometry: [0.6e-6, 1.7e-6, 1.5],
            unit: Bsim4BinUnit::Metre,
        },
    ]
}

fn revision(version: &str) -> Result<Bsim4Revision> {
    match version {
        "5" => Ok(Bsim4Revision::V450),
        "6" => Ok(Bsim4Revision::V464),
        "7" => Ok(Bsim4Revision::V470),
        _ => Err("unknown witness release".into()),
    }
}

fn effective(case: &Case) -> Result<Bsim4EffectiveSize> {
    let [l, w, nf] = case.geometry;
    Ok(case.model.prepare(l, w, nf)?)
}

#[test]
fn all_release_geometry_and_binned_coefficients_match_c() -> Result<()> {
    let cases = cases();
    let mut seen = BTreeMap::<(&str, usize), BTreeSet<&str>>::new();
    let mut size_count = 0;
    for line in include_str!("fixtures/bsim4/size.tsv").lines() {
        let row: Vec<_> = line.split_whitespace().collect();
        let [kind, version, case_index, rest @ ..] = row.as_slice() else {
            return Err("invalid size witness".into());
        };
        let index = case_index.parse::<usize>()?;
        let case = cases.get(index).ok_or("invalid case index")?;
        let size = effective(case)?;
        let coordinates = size.bin_coordinates(case.unit)?;
        match *kind {
            "size" => {
                let actual = [
                    size.dc_length_m,
                    size.dc_width_per_finger_m,
                    size.cv_length_m,
                    size.cv_width_per_finger_m,
                    size.junction_width_per_finger_m,
                    coordinates.length,
                    coordinates.width,
                    coordinates.product,
                ];
                assert_eq!(rest.len(), actual.len());
                for (value, raw) in actual.into_iter().zip(rest) {
                    close(value, raw.parse()?);
                }
                size_count += 1;
            }
            "bin" => {
                let [name, base, length, width, cross, expected] = rest else {
                    return Err("invalid bin witness".into());
                };
                assert!(seen.entry((version, index)).or_default().insert(name));
                let coefficient = Bsim4SizeCoefficient {
                    base: base.parse()?,
                    length: length.parse()?,
                    width: width.parse()?,
                    cross: cross.parse()?,
                };
                let actual = coordinates.evaluate(coefficient)?;
                let expected: f64 = expected.parse()?;
                // Roundoff is bounded by the magnitudes of the terms,
                // not the potentially cancelled final coefficient.
                let magnitude = coefficient.base.abs()
                    + (coefficient.length * coordinates.length).abs()
                    + (coefficient.width * coordinates.width).abs()
                    + (coefficient.cross * coordinates.product).abs();
                assert!(
                    (actual - expected).abs() <= 16. * f64::EPSILON * magnitude,
                    "{version}/{index}/{name}: {actual:.17e} != {expected:.17e}"
                );
            }
            _ => return Err("invalid witness record".into()),
        }
    }
    assert_eq!(size_count, 12);
    assert_eq!(seen.len(), 12);
    for ((version, _), names) in seen {
        let expected = revision(version)?
            .binned_coefficients()
            .collect::<BTreeSet<_>>();
        assert_eq!(names, expected);
    }
    Ok(())
}

#[test]
fn effective_dimensions_reject_invalid_geometry_without_clamping() {
    let model = Bsim4SizeModel::default();
    for [length, width, fingers] in [
        [0., 1e-6, 1.],
        [1e-6, 0., 1.],
        [1e-6, 1e-6, 0.5],
        [f64::NAN, 1e-6, 1.],
        [1e-6, 1e-6, f64::INFINITY],
    ] {
        assert!(model.prepare(length, width, fingers).is_err());
    }
    let too_large = Bsim4SizeModel {
        width: Bsim4AxisCorrections {
            cv_offset_m: Some(1e-6),
            ..model.width
        },
        ..model
    };
    assert!(too_large.prepare(1e-6, 1e-6, 1.).is_err());
    let bad_junction = Bsim4SizeModel {
        junction_offset_m: Some(1e-6),
        ..model
    };
    assert!(bad_junction.prepare(1e-6, 1e-6, 1.).is_err());
    let bad_exponent = Bsim4SizeModel {
        length: Bsim4AxisCorrections {
            length_exponent: f64::NAN,
            ..model.length
        },
        ..model
    };
    assert!(bad_exponent.prepare(1e-6, 1e-6, 1.).is_err());
}
