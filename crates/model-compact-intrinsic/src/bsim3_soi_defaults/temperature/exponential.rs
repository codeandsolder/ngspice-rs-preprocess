//! Bounded native PD exponential shared by ambient and local constitutive laws.
use super::{EXP_LIMIT, MAX_EXP, MIN_EXP};
use model_kernel_api::taylor::{GuardPredicate, GuardRecorder, arithmetic::Scalar};

pub(super) fn pd_exp<S: Scalar>(
    argument: S,
    site: u16,
    guards: &mut GuardRecorder<'_>,
    minus_one: bool,
) -> (S, S) {
    let shift = if minus_one { -1.0 } else { 0.0 };
    if guards.select(
        site,
        GuardPredicate::Greater,
        argument,
        S::constant(EXP_LIMIT),
        true,
    ) {
        (
            argument
                .offset(1.0 - EXP_LIMIT)
                .scale(MAX_EXP)
                .offset(shift),
            S::constant(MAX_EXP),
        )
    } else if guards.select(
        site + 1,
        GuardPredicate::Less,
        argument,
        S::constant(-EXP_LIMIT),
        true,
    ) {
        (S::constant(MIN_EXP + shift), S::constant(0.0))
    } else {
        let value = argument.exp();
        (if minus_one { argument.exp_m1() } else { value }, value)
    }
}
