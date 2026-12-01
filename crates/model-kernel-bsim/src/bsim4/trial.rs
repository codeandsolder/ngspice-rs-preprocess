//! Native numerical trial proposals, separate from the constitutive law.
//! All three exact releases use the same initialization and limiter order.

use model_compact_intrinsic::{Bsim4Bias, Bsim4NativeSeriesLaw};
use model_kernel_api::{
    Error, Result,
    taylor::GuardRecorder,
    trial::limiting::{fetlim, limvds, pnjlim},
};

use super::{
    Bsim4Layout, Bsim4Prepared, domain,
    layout::{D, G, S},
    physical::polarity,
};

// Native DEVpnjlim uses CONSTvt0 and the fixed 1e-14 A reference,
// independent of the actual operating temperature and junction geometry.
const REFERENCE_THERMAL: f64 = 1.380_648_52e-23 * 300.15 / 1.602_176_620_8e-19;

#[derive(Clone, Copy)]
struct Voltages {
    intrinsic: Bsim4Bias<f64>,
    external_gate: f64,
    overlap_gate: f64,
    junction_bulk: [f64; 2],
    external_drain: f64,
    external_source: f64,
}

impl Voltages {
    fn read(layout: Bsim4Layout, coordinates: &[f64], sign: f64) -> Result<Self> {
        let [drain, gate, source, bulk] = layout.intrinsic;
        let relative = |row: usize| {
            let value = sign * (coordinates[row] - coordinates[source]);
            if value.is_finite() {
                Ok(value)
            } else {
                Err(Error::Domain("nonfinite BSIM4 trial voltage".into()))
            }
        };
        Ok(Self {
            intrinsic: Bsim4Bias {
                drain: relative(drain)?,
                gate: relative(gate)?,
                bulk: relative(bulk)?,
            },
            external_gate: relative(G)?,
            overlap_gate: relative(layout.overlap_gate)?,
            junction_bulk: [
                relative(layout.junction_bulk[0])?,
                relative(layout.junction_bulk[1])?,
            ],
            external_drain: relative(D)?,
            external_source: relative(S)?,
        })
    }

    fn write(self, original: Self, layout: Bsim4Layout, coordinates: &mut [f64], sign: f64) {
        let [drain, gate, source, bulk] = layout.intrinsic;
        let anchor = coordinates[source];
        // Unchanged normalized voltages retain their original bit patterns.
        // Aliased rows are written exactly once by the intrinsic mapping.
        let mut assign = |row, old: f64, new: f64| {
            if old.to_bits() != new.to_bits() {
                coordinates[row] = sign.mul_add(new, anchor);
            }
        };
        assign(drain, original.intrinsic.drain, self.intrinsic.drain);
        assign(gate, original.intrinsic.gate, self.intrinsic.gate);
        assign(bulk, original.intrinsic.bulk, self.intrinsic.bulk);
        if G != gate {
            assign(G, original.external_gate, self.external_gate);
        }
        if layout.overlap_gate != gate {
            assign(
                layout.overlap_gate,
                original.overlap_gate,
                self.overlap_gate,
            );
        }
        for (index, row) in layout.junction_bulk.into_iter().enumerate() {
            if row != bulk {
                assign(
                    row,
                    original.junction_bulk[index],
                    self.junction_bulk[index],
                );
            }
        }
        if D != drain {
            assign(D, original.external_drain, self.external_drain);
        }
        if S != source {
            assign(S, original.external_source, self.external_source);
        }
    }

    fn limit(self, old: Self, threshold: f64, nonlinear_series: bool) -> Self {
        let mut limited = self;
        let raw_drain = self.intrinsic.drain;
        let old_drain = old.intrinsic.drain;
        let forward = old_drain >= 0.;
        let limit_gate = |raw: f64, previous: f64| {
            if forward {
                fetlim(raw, previous, threshold)
            } else {
                fetlim(raw - raw_drain, previous - old_drain, threshold)
            }
        };
        let raw_gate = if forward {
            self.intrinsic.gate
        } else {
            self.intrinsic.gate - raw_drain
        };
        let gate = limit_gate(self.intrinsic.gate, old.intrinsic.gate);
        let adjusted_drain = if gate.to_bits() == raw_gate.to_bits() {
            raw_drain
        } else if forward {
            gate - (self.intrinsic.gate - raw_drain)
        } else {
            self.intrinsic.gate - gate
        };
        let drain = if forward {
            limvds(adjusted_drain, old_drain)
        } else {
            -limvds(-adjusted_drain, -old_drain)
        };
        let restore_gate = |value: f64, original: f64| {
            if forward {
                value
            } else if drain.to_bits() == raw_drain.to_bits()
                && value.to_bits() == (original - raw_drain).to_bits()
            {
                original
            } else {
                value + drain
            }
        };
        limited.intrinsic.drain = drain;
        limited.intrinsic.gate = restore_gate(gate, self.intrinsic.gate);
        limited.external_gate = restore_gate(
            limit_gate(self.external_gate, old.external_gate),
            self.external_gate,
        );
        limited.overlap_gate = restore_gate(
            limit_gate(self.overlap_gate, old.overlap_gate),
            self.overlap_gate,
        );

        if nonlinear_series {
            let direction = if forward { 1. } else { -1. };
            limited.external_drain = direction
                * limvds(
                    direction * self.external_drain,
                    direction * old.external_drain,
                );
            limited.external_source = -direction
                * limvds(
                    -direction * self.external_source,
                    -direction * old.external_source,
                );
        }

        // The PN reference switches with the newly limited drain voltage.
        let critical =
            REFERENCE_THERMAL * (REFERENCE_THERMAL / (std::f64::consts::SQRT_2 * 1e-14)).ln();
        let limit_body = |raw: f64, previous: f64, drain_reference: f64| {
            if drain >= 0. {
                pnjlim(raw, previous, REFERENCE_THERMAL, critical)
            } else {
                let difference = raw - drain_reference;
                let limited = pnjlim(
                    difference,
                    previous - old_drain,
                    REFERENCE_THERMAL,
                    critical,
                );
                if limited.to_bits() == difference.to_bits()
                    && drain.to_bits() == drain_reference.to_bits()
                {
                    raw
                } else {
                    limited + drain
                }
            }
        };
        limited.intrinsic.bulk = limit_body(self.intrinsic.bulk, old.intrinsic.bulk, raw_drain);
        limited.junction_bulk = std::array::from_fn(|i| {
            // The native source-side junction subtracts the already limited VDS.
            let reference = if i == 1 { drain } else { raw_drain };
            limit_body(self.junction_bulk[i], old.junction_bulk[i], reference)
        });
        limited
    }
}

pub(super) fn initialize(
    layout: Bsim4Layout,
    prepared: &Bsim4Prepared,
    coordinates: &mut [f64],
) -> Result<()> {
    // ColdStart is an unconstrained initial OP. Explicit constraints are
    // owned by the engine and use Exact, never the default seed.
    let sign = polarity(prepared);
    let meta = prepared.physical.metadata();
    let original = Voltages::read(layout, coordinates, sign)?;
    let (drain, gate, external_drain, external_source) = if meta.off {
        (0., 0., 0., 0.)
    } else {
        (0.1, sign.mul_add(meta.threshold_v, 0.1), 0.11, -0.01)
    };
    Voltages {
        intrinsic: Bsim4Bias {
            drain,
            gate,
            bulk: 0.,
        },
        external_gate: gate,
        overlap_gate: gate,
        junction_bulk: [0.; 2],
        external_drain,
        external_source,
    }
    .write(original, layout, coordinates, sign);
    if let Some(deficit) = layout.deficit {
        coordinates[deficit] = 0.;
    }
    Ok(())
}

pub(super) fn limit(
    layout: Bsim4Layout,
    prepared: &Bsim4Prepared,
    reference: &[f64],
    coordinates: &mut [f64],
) -> Result<()> {
    let sign = polarity(prepared);
    let old = Voltages::read(layout, reference, sign)?;
    let original = Voltages::read(layout, coordinates, sign)?;
    let point = prepared
        .physical
        .intrinsic()
        .evaluate(old.intrinsic, &mut GuardRecorder::disabled())
        .map_err(|error| domain(&error))?;
    let threshold = point.channel.saturation.transport.bias.threshold_v;
    let nonlinear_series =
        prepared.physical.metadata().series_law == Bsim4NativeSeriesLaw::BiasDependent;
    original
        .limit(old, threshold, nonlinear_series)
        .write(original, layout, coordinates, sign);
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn from_fields(values: &[f64]) -> Voltages {
        Voltages {
            intrinsic: Bsim4Bias {
                drain: values[0],
                gate: values[1],
                bulk: values[2],
            },
            external_gate: values[3],
            overlap_gate: values[4],
            junction_bulk: [values[5], values[6]],
            external_drain: values[7],
            external_source: values[8],
        }
    }

    fn fields(v: Voltages) -> [f64; 9] {
        [
            v.intrinsic.drain,
            v.intrinsic.gate,
            v.intrinsic.bulk,
            v.external_gate,
            v.overlap_gate,
            v.junction_bulk[0],
            v.junction_bulk[1],
            v.external_drain,
            v.external_source,
        ]
    }

    #[test]
    fn native_limiter_matches_all_three_c_releases() {
        let mut count = 0;
        for line in include_str!("../../tests/fixtures/bsim4/trial.tsv").lines() {
            let row = line
                .split_whitespace()
                .map(str::parse::<f64>)
                .collect::<std::result::Result<Vec<_>, _>>()
                .unwrap();
            assert_eq!(row.len(), 30);
            let actual = fields(from_fields(&row[12..21]).limit(
                from_fields(&row[3..12]),
                row[2],
                row[1] != 0.,
            ));
            for (index, (&a, &b)) in actual.iter().zip(&row[21..]).enumerate() {
                let tolerance = 32. * f64::EPSILON * a.abs().max(b.abs()).max(1.);
                assert!(
                    (a - b).abs() <= tolerance,
                    "release {}, case {count}, voltage {index}: {a} versus {b}",
                    row[0],
                );
            }
            count += 1;
        }
        assert_eq!(count, 1536);
    }
}
