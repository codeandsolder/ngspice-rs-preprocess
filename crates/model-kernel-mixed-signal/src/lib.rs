//! Source-neutral mixed-signal electrical material laws.
//!
//! The consumer binds electrical rows and owns events, accepted/trial history,
//! integration and analysis policy. No source grammar or simulator-specific
//! defaults belong in these laws.

#![forbid(unsafe_code)]

pub mod driver;
pub mod ladder;
pub mod rail_divider;
mod scaled;

use model_kernel_api::{Error, Result};

fn require(condition: bool, message: &'static str) -> Result<()> {
    if condition {
        Ok(())
    } else {
        Err(Error::Domain(message.into()))
    }
}
