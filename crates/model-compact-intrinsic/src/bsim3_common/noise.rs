//! Shared BSIM3 independent-source density representation.

/// The bias-dependent part of every generator C's `BSIM3noise` emits, with the
/// multiplicity already applied as C applies it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NoiseDensities {
    /// Thermal conductance of the drain series resistance
    /// (C `drainConductance * m`), injected between the drain and its prime node.
    pub drain_conductance: f64,
    /// The same for the source.
    pub source_conductance: f64,
    /// The channel thermal source's conductance argument to `NevalSrc`
    /// (injected between the drain and source prime nodes).
    pub channel: f64,
    /// The flicker source's bias-dependent numerator, after the C operation
    /// `noizDens *= <factor>` in `N_GAIN`, injected between the drain and source
    /// prime nodes.
    pub flicker_numerator: f64,
    /// Three frequency-independent denominator factors after `pow(f, EF)`.
    pub flicker_factors: [f64; 3],
    /// C's `EF`.
    pub flicker_exponent: f64,
}
