//! Independent polynomial identities for the shared, storage-neutral
//! normalized coefficient operations.
use model_kernel_api::{
    Error, Result,
    taylor::{
        MAX_ORDER,
        arithmetic::{Scalar, Series},
        coefficients as c,
    },
};
use std::cmp::Ordering;

fn bits_equal(actual: &[f64], expected: &[f64]) {
    assert_eq!(actual.len(), expected.len());
    for (degree, (&a, &b)) in actual.iter().zip(expected).enumerate() {
        assert_eq!(a.to_bits(), b.to_bits(), "degree {degree}: {a:e} vs {b:e}");
    }
}

fn close(actual: f64, expected: f64, degree: usize) {
    // Relative to the local coefficient, with a binary64-scale absolute
    // floor for cancellation of the small bounded dyadic input polynomials.
    let bound = 16. * f64::EPSILON * expected.abs().max(1.);
    assert!(
        (actual - expected).abs() <= bound,
        "degree {degree}: {actual:e} vs {expected:e}"
    );
}

fn polynomial(len: usize, seed: u32) -> Vec<f64> {
    let mut state = seed;
    (0..len)
        .map(|_| {
            state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            (f64::from(state >> 28) - 7.) / 32.
        })
        .collect()
}

fn independent_product(lhs: &[f64], rhs: &[f64], length: usize) -> Vec<f64> {
    let mut expected = vec![0.; length];
    // Scatter contributions into their degree; dyadic inputs and the
    // bounded degree make all these sums exactly representable.
    for (i, &a) in lhs.iter().enumerate() {
        for (j, &b) in rhs.iter().enumerate() {
            if let Some(slot) = expected.get_mut(i + j) {
                *slot = a.mul_add(b, *slot);
            }
        }
    }
    expected
}

#[test]
fn products_and_fused_addition_for_every_order_and_unequal_lengths() -> Result<()> {
    for order in 0..=MAX_ORDER {
        for (left_len, right_len, add_len) in [
            (order + 1, order + 1, order + 1),
            (1, order + 1, 3),
            (order + 1, 1, 3),
            (order / 2 + 1, order / 3 + 1, 1),
            (MAX_ORDER + 1, 2, MAX_ORDER + 1),
            (2, MAX_ORDER + 1, MAX_ORDER + 1),
        ] {
            let lhs = polynomial(left_len, 13);
            let rhs = polynomial(right_len, 79);
            let add = polynomial(add_len, 173);
            let expected = independent_product(&lhs, &rhs, order + 1);
            let mut actual = vec![f64::NAN; order + 1];
            c::multiply(&lhs, &rhs, &mut actual)?;
            for (degree, (&a, &b)) in actual.iter().zip(&expected).enumerate() {
                close(a, b, degree);
            }
            c::mul_add(&lhs, &rhs, &add, &mut actual)?;
            for (degree, (&a, &b)) in actual.iter().zip(&expected).enumerate() {
                close(a, b + add.get(degree).copied().unwrap_or(0.), degree);
            }
        }
    }
    Ok(())
}

#[test]
fn formal_quotient_recovers_numerator_and_broadcasts_constants() -> Result<()> {
    for order in 0..=MAX_ORDER {
        for (num_len, den_len) in [
            (order + 1, order + 1),
            (1, order + 1),
            (order + 1, 1),
            (2, 3),
        ] {
            let numerator = polynomial(num_len, 19);
            let mut denominator = polynomial(den_len, 37);
            // Strictly diagonally dominant low-amplitude polynomial:
            // formal recurrence remains well conditioned over all orders.
            denominator[0] = 2.;
            for value in &mut denominator[1..] {
                *value *= 0.125;
            }
            let mut quotient = vec![f64::NAN; order + 1];
            c::divide(&numerator, &denominator, &mut quotient)?;
            let recovered = independent_product(&quotient, &denominator, order + 1);
            for (degree, &value) in recovered.iter().enumerate() {
                close(value, numerator.get(degree).copied().unwrap_or(0.), degree);
            }
        }
        let mut geometric = vec![f64::NAN; order + 1];
        c::divide(&[1.], &[1., -1.], &mut geometric)?;
        bits_equal(&geometric, &vec![1.; order + 1]);
    }
    Ok(())
}

#[test]
fn chain_rule_and_exponential_match_independent_analytic_coefficients() -> Result<()> {
    for order in 0..=MAX_ORDER {
        let input = polynomial(order / 2 + 1, 4);
        let slope = polynomial(order / 3 + 1, 5);
        let derivative: Vec<_> = (1_u32..)
            .zip(&input[1..])
            .map(|(k, &a)| f64::from(k) * a)
            .collect();
        let product = independent_product(&derivative, &slope, order);
        let mut output = vec![f64::NAN; order + 1];
        c::compose_derivative(&input, -0.5, &slope, &mut output)?;
        assert_eq!(output[0].to_bits(), (-0.5_f64).to_bits());
        for ((degree, n), &expected) in (1..=order).zip(1_u32..).zip(&product) {
            close(output[degree], expected / f64::from(n), degree);
        }
        // exp(a*t) has coefficients a^k/k!, even when the input only
        // stores the two affine coefficients and the output has order 64.
        c::exp_with_value(&[3., -0.5], 2., &mut output)?;
        let mut expected = 2.;
        for (degree, n) in (0..=order).zip(0_u32..) {
            if n != 0 {
                expected *= -0.5 / f64::from(n);
            }
            let actual = output[degree];
            assert!(
                (actual / expected - 1.).abs() <= 16. * f64::EPSILON,
                "degree {degree}"
            );
        }
    }
    Ok(())
}

#[test]
fn square_root_of_known_positive_germs_and_domain_errors() -> Result<()> {
    for order in 0..=MAX_ORDER {
        let mut root = polynomial(order / 2 + 1, 17);
        root[0] = 4.;
        for coefficient in &mut root[1..] {
            *coefficient *= 0.125;
        }
        let square = independent_product(&root, &root, order + 1);
        let mut recovered = vec![f64::NAN; order + 1];
        c::sqrt(&square, &mut recovered)?;
        for (degree, &value) in recovered.iter().enumerate() {
            close(value, root.get(degree).copied().unwrap_or(0.), degree);
        }
    }
    let mut output = [0.; 3];
    for input in [
        [0., 0., 1.],
        [-1., 0., 0.],
        [f64::NAN, 0., 0.],
        [f64::INFINITY, 0., 0.],
    ] {
        assert!(matches!(
            c::sqrt(&input, &mut output),
            Err(Error::Domain(_))
        ));
    }
    for denominator in [0., -0., f64::NAN, f64::INFINITY] {
        assert!(matches!(
            c::divide(&[1.], &[denominator], &mut output),
            Err(Error::Domain(_))
        ));
    }
    c::sqrt(&[-0., -0.], &mut output)?;
    bits_equal(&output, &[-0., -0., 0.]);
    Ok(())
}

#[test]
fn explicit_shape_and_ieee_constant_contract() -> Result<()> {
    let mut output = [0.; 1];
    let oversized = [0.; MAX_ORDER + 2];
    for input in [&[][..], oversized.as_slice()] {
        assert!(matches!(
            c::multiply(input, &[1.], &mut output),
            Err(Error::Shape(_))
        ));
        assert!(matches!(
            c::mul_add(&[1.], input, &[2.], &mut output),
            Err(Error::Shape(_))
        ));
        assert!(matches!(
            c::divide(&[1.], input, &mut output),
            Err(Error::Shape(_))
        ));
        assert!(matches!(
            c::compose_derivative(&[1.], 0., input, &mut output),
            Err(Error::Shape(_))
        ));
        assert!(matches!(
            c::exp_with_value(input, 1., &mut output),
            Err(Error::Shape(_))
        ));
        assert!(matches!(c::sqrt(input, &mut output), Err(Error::Shape(_))));
        assert_eq!(c::compare(input, 0.), None);
    }
    assert!(matches!(
        c::multiply(&[1.], &[2.], &mut []),
        Err(Error::Shape(_))
    ));
    assert!(matches!(
        c::multiply(&[1.], &[2.], &mut [0.; MAX_ORDER + 2]),
        Err(Error::Shape(_))
    ));
    c::multiply(&[-0., 2.], &[3., 1.], &mut output)?;
    bits_equal(&output, &[-0.]);
    c::divide(&[-0.], &[2.], &mut output)?;
    bits_equal(&output, &[-0.]);
    c::mul_add(&[-0., 1.], &[2., 3.], &[-0.], &mut output)?;
    bits_equal(&output, &[-0.]);
    c::multiply(&[f64::MAX], &[2.], &mut output)?;
    assert!(!output[0].is_finite());
    assert_eq!(
        c::compare(&[-0., -0., -f64::from_bits(1)], 0.),
        Some(Ordering::Less)
    );
    assert_eq!(
        c::compare(&[0., -0., f64::from_bits(1)], -0.),
        Some(Ordering::Greater)
    );
    assert_eq!(c::compare(&[-0., -0.], 0.), Some(Ordering::Equal));
    assert_eq!(c::compare(&[1., -1.], 0.), Some(Ordering::Greater));
    assert_eq!(c::compare(&[0., f64::NAN], 0.), None);
    Ok(())
}

#[test]
fn scalar_fast_paths_do_not_evaluate_absent_coefficients() -> Result<()> {
    for factor in [f64::INFINITY, f64::NEG_INFINITY, f64::NAN] {
        let series = [2., 0.];
        let addend = [1., 2., -0., 7.];
        for (lhs, rhs) in [(&[factor][..], &series[..]), (&series[..], &[factor][..])] {
            let mut output = [0.; 4];
            c::multiply(lhs, rhs, &mut output)?;
            assert!(!output[0].is_finite());
            assert!(output[1].is_nan());
            bits_equal(&output[2..], &[0., 0.]);
            c::mul_add(lhs, rhs, &addend, &mut output)?;
            assert!(!output[0].is_finite());
            assert!(output[1].is_nan());
            bits_equal(&output[2..], &addend[2..]);
        }
    }
    let mut output = [f64::NAN; 4];
    c::multiply(&[-2.], &[1., 0.], &mut output)?;
    bits_equal(&output, &[-2., -0., 0., 0.]);
    c::divide(&[-0., 0.], &[-2.], &mut output)?;
    bits_equal(&output, &[0., -0., 0., 0.]);
    let fused = Series::constant(-2.).mul_add(
        Series::constant(3.),
        Series::from_coefficients([1., -0., 7.])?,
    );
    bits_equal(
        &(0..=2).map(|k| fused.coefficient(k)).collect::<Vec<_>>(),
        &[-5., -0., 7.],
    );
    Ok(())
}

#[test]
fn fixed_series_uses_identical_active_coefficients() -> Result<()> {
    for order in 0..=MAX_ORDER {
        let mut lhs = polynomial(order + 1, 5);
        let mut rhs = polynomial(order / 2 + 1, 6);
        lhs[0] = 2.;
        rhs[0] = 3.;
        let a = Series::from_coefficients(lhs.iter().copied())?;
        let b = Series::from_coefficients(rhs.iter().copied())?;
        let mut output = vec![0.; order + 1];
        for (result, operation) in [
            (
                a * b,
                c::multiply as fn(&[f64], &[f64], &mut [f64]) -> Result<()>,
            ),
            (a / b, c::divide),
        ] {
            operation(&lhs, &rhs, &mut output)?;
            assert_eq!(result.order(), order);
            bits_equal(
                &(0..=order)
                    .map(|k| result.coefficient(k))
                    .collect::<Vec<_>>(),
                &output,
            );
        }
        c::exp_with_value(&lhs, lhs[0].exp(), &mut output)?;
        let exponential = a.exp();
        bits_equal(
            &(0..=order)
                .map(|k| exponential.coefficient(k))
                .collect::<Vec<_>>(),
            &output,
        );
        c::sqrt(&lhs, &mut output)?;
        let root = a.sqrt();
        bits_equal(
            &(0..=order).map(|k| root.coefficient(k)).collect::<Vec<_>>(),
            &output,
        );
        c::mul_add(&lhs, &rhs, &[0.5], &mut output)?;
        let fused = a.mul_add(b, Series::constant(0.5));
        bits_equal(
            &(0..=order)
                .map(|k| fused.coefficient(k))
                .collect::<Vec<_>>(),
            &output,
        );
    }
    Ok(())
}

#[test]
fn tangent_addition_identity_retains_saturated_derivatives() -> Result<()> {
    for primal in [-350_f64, -20., -1., -0.1, 0., 0.1, 1., 20., 350.] {
        let tangent = primal.tanh();
        // tanh(primal + atanh(t)) = (tangent+t)/(1+tangent*t).
        // Compute the first slope from sech² independently, never 1-tanh².
        let first = primal.cosh().recip().powi(2);
        for order in 0..=MAX_ORDER {
            let input: Vec<_> = (0_u32..)
                .take(order + 1)
                .map(|degree| {
                    if degree == 0 {
                        primal
                    } else if degree.is_multiple_of(2) {
                        0.
                    } else {
                        f64::from(degree).recip()
                    }
                })
                .collect();
            let mut output = vec![f64::NAN; order + 1];
            let mut slope = vec![f64::NAN; order];
            c::tanh(&input, &mut output, &mut slope)?;
            assert_eq!(output[0].to_bits(), tangent.to_bits());
            let mut expected = first;
            for (degree, &actual) in output.iter().enumerate().skip(1) {
                let tolerance = 128. * f64::EPSILON * first;
                assert!(
                    (actual - expected).abs() <= tolerance,
                    "primal {primal}, order {order}, degree {degree}: {actual:e} vs {expected:e}"
                );
                expected *= -tangent;
            }
            let fixed = Series::from_coefficients(input)?.tanh();
            bits_equal(
                &(0..=order)
                    .map(|k| fixed.coefficient(k))
                    .collect::<Vec<_>>(),
                &output,
            );
        }
    }
    // Even when exp(-2*|x|) itself rounds to zero, the slope can still
    // round to a nonzero subnormal. This is a genuinely representable
    // coefficient, not a numerically invented minimum.
    for primal in [-373_f64, 373.] {
        let expected = primal.cosh().recip().powi(2);
        assert!(expected > 0.);
        let mut output = [0.; 2];
        c::tanh(&[primal, 1.], &mut output, &mut [0.])?;
        assert_eq!(output[1].to_bits(), expected.to_bits());
    }
    assert!(matches!(
        c::tanh(&[1.], &mut [0.; 2], &mut []),
        Err(Error::Shape(_))
    ));
    assert!(matches!(
        c::tanh(&[f64::NAN], &mut [0.], &mut []),
        Err(Error::Domain(_))
    ));
    Ok(())
}
