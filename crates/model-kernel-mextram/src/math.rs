//! Regular scalar constitutive primitives shared by the epilayer and junction laws.
use model_kernel_api::taylor::arithmetic::Scalar;

/// Carrier density p satisfying p(1+p)=exp(v/VT).
pub fn density<S: Scalar>(exponential: S) -> S {
    exponential.scale(2.) / exponential.scale(4.).offset(1.).sqrt().offset(1.)
}

/// Stable positive root of y² - 2*half*y - product = 0.
pub fn positive_root<S: Scalar>(half: S, product: S) -> S {
    let radical = half.mul_add(half, product).sqrt();
    if half.value() < 0. {
        product / (radical - half)
    } else {
        radical + half
    }
}

/// Regular logarithmic quotient at x=0. The polynomial branch is only
/// needed for derivative arithmetic near zero, where quotient coefficients
/// would otherwise subtract almost identical numbers.
pub fn log1p_relative<S: Scalar>(x: S) -> S {
    if x.degree() == 0 {
        return if x.value() == 0. {
            S::constant(1.)
        } else {
            x.ln_1p() / x
        };
    }
    if x.value().abs() > 0.125 {
        return x.ln_1p() / x;
    }
    // Alternating geometric integral: ln(1+x)/x = integral_0^1 1/(1+xt) dt.
    // 32 terms retain binary64 accuracy for point and supported germ orders.
    let mut result = S::constant(0.);
    for n in (1..=32_u32).rev() {
        result = (-x).mul_add(result, S::constant(f64::from(n).recip()));
    }
    result
}

/// Smooth positive part with parameter epsilon, Eq. 4.206.
pub fn smooth_positive<S: Scalar>(x: S, epsilon: S) -> S {
    positive_root(x.scale(0.5), epsilon * epsilon)
}

/// Scaled soft minimum, Eq. 4.203. Also return the derivative with respect
/// to the input while holding the cap and width constant.
pub fn smooth_min<S: Scalar>(x: S, cap: S, width: S) -> (S, S) {
    let ratio = (x - cap) / width;
    if ratio.value() > 0. {
        let decay = (-ratio).exp();
        (cap - width * decay.ln_1p(), decay / decay.offset(1.))
    } else {
        let growth = ratio.exp();
        (x - width * growth.ln_1p(), growth.offset(1.).recip())
    }
}

/// Difference of exponentials, preserving a small bias difference.
pub fn exp_difference<S: Scalar>(left: S, right: S) -> S {
    if left.value() >= right.value() {
        -left.exp() * (right - left).exp_m1()
    } else {
        right.exp() * (left - right).exp_m1()
    }
}
