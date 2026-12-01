//! Shared BSIM4 preparation checks and native bounded exponential.

use crate::ModelError;
use model_kernel_api::taylor::{GuardPredicate, GuardRecorder, arithmetic::Scalar};

type Result<T> = std::result::Result<T, ModelError>;

// Reference literals, including the native rounded logarithm floor.
pub(super) const EXP_LIMIT: f64 = 34.;
pub(super) const EXP_MIN: f64 = 1.713_908_431e-15;
pub(super) const EXP_MAX: f64 = 5.834_617_425e14;
pub(super) const MIN_LOG_ARGUMENT: f64 = 1. + EXP_MIN;

pub(super) const fn finite(value: f64, field: &'static str) -> Result<f64> {
    if value.is_finite() {
        Ok(value)
    } else {
        Err(ModelError::InvalidPhysicalParameter(field))
    }
}

pub(super) fn positive(value: f64, field: &'static str) -> Result<f64> {
    if value.is_finite() && value > 0. {
        Ok(value)
    } else {
        Err(ModelError::InvalidPhysicalParameter(field))
    }
}

pub(super) fn bounded_exp<S: Scalar>(argument: S, site: u16, guards: &mut GuardRecorder<'_>) -> S {
    if guards.select(
        site,
        GuardPredicate::Greater,
        argument,
        S::constant(EXP_LIMIT),
        true,
    ) {
        S::constant(EXP_MAX)
    } else if guards.select(
        site + 1,
        GuardPredicate::Less,
        argument,
        S::constant(-EXP_LIMIT),
        true,
    ) {
        S::constant(EXP_MIN)
    } else {
        argument.exp()
    }
}
