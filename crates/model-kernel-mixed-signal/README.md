# Mixed-signal electrical material

Source-neutral numerical laws. The circuit consumer binds terminal identities,
tracks accepted/trial events and storage, and selects analysis-specific policies.

- The binary resistor ladder is reduced to a three-terminal conductance
  network without discarding reference current. Widths 1–64 and finite
  representable signed resistance are supported for deterministic execution.
- A disconnected ladder has explicitly supplied off shunts and isolation
  conductance. Its thermal covariance is obtained from the independent
  physical resistor generators, excluding the noiseless shunts. The covariance
  is defined for reference and output entering currents; the return current
  is their negative sum. Multiply by 4 k T for the PSD matrix.
- The complementary driver has explicit command crossover and rail-compliance
  voltage scales, conductance and rail leakage. Current evaluation and exact
  derivatives are independent of any particular simulator. An alternate
  derivative policy is explicit and must not be used for Newton iteration
  merely because a source requires it for small-signal analysis.

There are no source grammar rules, event timing defaults, global solver
tolerances, or circuit unknown indices in this crate.
