//! Equation-based 504.12.1 bipolar model preparation.
//!
//! The physical law is derived from the published mathematical definition
//! (Niu et al., June 30, 2017). No external simulator code is incorporated.

#![forbid(unsafe_code)]

mod depletion;
mod epilayer;
mod math;
mod parameters;
mod temperature;

pub use depletion::{Depletion, JunctionBias};
pub use epilayer::{CollectorBias, Epilayer};
pub use parameters::{
    Avalanche, BaseTransport, Charge, CollectorTransport, Junctions, Model, Noise, Polarity,
    Resistances, ReverseGain, Substrate, TemperatureCoefficients, Thermal,
};
pub use temperature::{
    JunctionState, NoiseState, Prepared, ResistanceState, StorageState, SubstrateState,
    Temperature, TransportState,
};
