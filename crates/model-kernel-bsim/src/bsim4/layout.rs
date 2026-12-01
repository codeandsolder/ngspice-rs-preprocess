//! Native terminal aliases and physical contribution identities.

use model_compact_intrinsic::{
    Bsim4NativeBody, Bsim4NativeGate, Bsim4NativeOccurrenceMetadata, Bsim4NativeSeriesConnection,
    Bsim4NativeSeriesLaw,
};
use model_kernel_api::{
    Binding, Equation, EquationKind, Result,
    derivative::{Builder, Patterns},
    residual::Incidence,
};

pub(super) const D: usize = 0;
pub(super) const G: usize = 1;
pub(super) const S: usize = 2;
pub(super) const B: usize = 3;

/// Native electrical and independent charge-deficit coordinates.
///
/// External terminals are always D/G/S/B. All other electrical coordinates
/// are hidden; equal row indices explicitly represent physical aliases.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Bsim4Layout {
    pub intrinsic: [usize; 4],
    pub overlap_gate: usize,
    pub junction_bulk: [usize; 2],
    pub deficit: Option<usize>,
    pub width: usize,
}

impl Bsim4Layout {
    pub(super) fn new(metadata: Bsim4NativeOccurrenceMetadata) -> (Self, Vec<Equation>) {
        let mut equations = ["drain", "gate", "source", "bulk"]
            .map(|name| Equation {
                name: name.into(),
                binding: Binding::Terminal,
                kind: EquationKind::Electrical,
            })
            .to_vec();
        let mut hidden = |name: &str, kind| {
            let row = equations.len();
            equations.push(Equation {
                name: name.into(),
                binding: Binding::Hidden,
                kind,
            });
            row
        };
        let mut electrical = |name| hidden(name, EquationKind::Electrical);
        let [drain, source] = [D, S].map(|row| {
            if matches!(
                metadata.series[usize::from(row == S)],
                Bsim4NativeSeriesConnection::Prime { .. }
            ) {
                electrical(if row == D {
                    "drain_prime"
                } else {
                    "source_prime"
                })
            } else {
                row
            }
        });
        let gate = if metadata.gate == Bsim4NativeGate::Direct {
            G
        } else {
            electrical("gate_prime")
        };
        let overlap_gate = if metadata.gate == Bsim4NativeGate::Midgate {
            electrical("midgate")
        } else {
            gate
        };
        let (bulk, junction_bulk) = if metadata.body == Bsim4NativeBody::Direct {
            (B, [B; 2])
        } else {
            (
                electrical("bulk_prime"),
                [electrical("drain_bulk"), electrical("source_bulk")],
            )
        };
        let deficit = metadata
            .transient_nqs
            .then(|| hidden("charge_deficit", EquationKind::Internal));
        (
            Self {
                intrinsic: [drain, gate, source, bulk],
                overlap_gate,
                junction_bulk,
                deficit,
                width: equations.len(),
            },
            equations,
        )
    }

    pub(super) const fn intrinsic_axes(self) -> [(usize, Option<usize>); 3] {
        let [d, g, s, b] = self.intrinsic;
        [(g, Some(s)), (d, Some(s)), (b, Some(s))]
    }

    pub(super) const fn body_edges(self) -> [(usize, usize); 5] {
        let [db, sb] = self.junction_bulk;
        let bp = self.intrinsic[B];
        [(B, bp), (B, db), (B, sb), (bp, db), (bp, sb)]
    }

    /// Structural dependencies after exact terminal alias reduction. These
    /// derive from the physical branches, not a sampled numerical matrix.
    pub(super) fn patterns(self, metadata: Bsim4NativeOccurrenceMetadata) -> Result<Patterns> {
        let [d, g, s, b] = self.intrinsic;
        let [db, sb] = self.junction_bulk;
        let mut current = Builder::new(self.width)?;
        let mut charge = Builder::new(self.width)?;
        // Intrinsic channel, substrate, edge and gate currents share the
        // four-terminal coordinate transform.
        for row in self.intrinsic {
            current.row(row, self.intrinsic)?;
        }
        for (outer, inner) in [(D, d), (S, s)] {
            current.branch(outer, inner, [outer, inner])?;
            if metadata.series_law == Bsim4NativeSeriesLaw::BiasDependent {
                current.branch(outer, inner, self.intrinsic)?;
            }
        }
        for (outer, inner) in [(G, self.overlap_gate), (self.overlap_gate, g)] {
            current.branch(outer, inner, [outer, inner])?;
        }
        match metadata.gate {
            Bsim4NativeGate::Distributed => current.branch(G, g, self.intrinsic)?,
            Bsim4NativeGate::Midgate => current.branch(self.overlap_gate, g, self.intrinsic)?,
            _ => {}
        }
        for (a, z) in self.body_edges() {
            current.branch(a, z, [a, z])?;
        }
        for (a, z) in [(db, d), (sb, s)] {
            current.branch(a, z, [a, z])?;
            charge.branch(a, z, [a, z])?;
        }
        for row in [d, s, b] {
            charge.branch(self.overlap_gate, row, [self.overlap_gate, row])?;
        }
        if self.deficit.is_none() {
            for row in self.intrinsic {
                charge.row(row, self.intrinsic)?;
            }
        }
        // Explicit AC always includes intrinsic storage; it never includes
        // the transient-only deficit row or column except its pinned diagonal.
        // Build its support before introducing the transient state terms.
        let current_base = current.finish();
        let charge_base = charge.finish();
        let mut ac = Builder::new(self.width)?;
        for (row, column) in current_base.coordinates().chain(charge_base.coordinates()) {
            ac.insert(row, column)?;
        }
        for row in self.intrinsic {
            ac.row(row, self.intrinsic)?;
        }
        if let Some(row) = self.deficit {
            ac.insert(row, row)?;
            let mut current = Builder::new(self.width)?;
            for (r, c) in current_base.coordinates() {
                current.insert(r, c)?;
            }
            current.row(row, self.intrinsic.into_iter().chain([row]))?;
            current.branch(d, g, [row])?;
            current.branch(s, g, [row])?;
            let mut charge = Builder::new(self.width)?;
            for (r, c) in charge_base.coordinates() {
                charge.insert(r, c)?;
            }
            charge.row(row, self.intrinsic.into_iter().chain([row]))?;
            Ok(Patterns {
                conductance: current.finish(),
                capacitance: charge.finish(),
                admittance: Some(ac.finish()),
            })
        } else {
            Ok(Patterns {
                conductance: current_base,
                capacitance: charge_base,
                admittance: Some(ac.finish()),
            })
        }
    }

    /// The fixed contribution order is shared with the physical assembler.
    /// No alias contributes a residual or an artificial convergence weight.
    pub(super) fn terms(self) -> Vec<Incidence> {
        let [d, g, s, b] = self.intrinsic;
        let [db, sb] = self.junction_bulk;
        let mut terms = vec![
            Incidence::branch(d, s),
            Incidence::branch(d, b),
            Incidence::branch(s, b),
            Incidence::branch(d, b),
            Incidence::branch(s, b),
            Incidence::branch(g, d),
            Incidence::branch(g, s),
            Incidence::branch(g, d),
            Incidence::branch(g, s),
            Incidence::branch(g, b),
            Incidence::branch(g, b),
        ];
        if let Some(row) = self.deficit {
            terms.extend([
                Incidence::Owned { row },
                Incidence::branch(d, g),
                Incidence::branch(s, g),
            ]);
        }
        terms.extend([
            Incidence::branch(D, d),
            Incidence::branch(S, s),
            Incidence::branch(G, self.overlap_gate),
            Incidence::branch(self.overlap_gate, g),
            Incidence::branch(db, d),
            Incidence::branch(sb, s),
            Incidence::branch(db, d),
            Incidence::branch(sb, s),
        ]);
        terms.extend(self.body_edges().map(|(a, b)| Incidence::branch(a, b)));
        terms.retain(|term| !matches!(term, Incidence::Branch { positive, negative } if positive == negative));
        terms
    }
}
