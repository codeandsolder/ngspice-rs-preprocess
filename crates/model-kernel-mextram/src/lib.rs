//! Equation-based 504.12.1 bipolar model preparation.
//!
//! The physical law is derived from the published mathematical definition
//! (Niu et al., June 30, 2017). No external simulator code is incorporated.

#![forbid(unsafe_code)]

mod artifact;
mod depletion;
mod device;
mod epilayer;
mod high_field;
mod intrinsic;
mod math;
mod noise;
mod parameters;
mod reverse;
mod temperature;

pub use artifact::{DeviceKernel, Occurrence, OperatingTemperature, artifact};
pub use depletion::{Depletion, JunctionBias};
pub use device::{Device, DevicePoint, Layout, MAX_ROWS, Node, ThermalMode};
pub use epilayer::{CollectorBias, Epilayer};
pub use high_field::HighField;
pub use intrinsic::{BaseBias, Intrinsic};
pub use parameters::{
    Avalanche, BaseTransport, Charge, CollectorTransport, Junctions, Model, Noise, Polarity,
    Resistances, ReverseGain, Substrate, TemperatureCoefficients, Thermal,
};
pub use reverse::{Reverse, ReverseBias, SubstrateBias};
pub use temperature::{
    JunctionState, NoiseState, Prepared, ResistanceState, StorageState, SubstrateState,
    Temperature, TransportState,
};
