//! Native terminal aliases and physical contribution identities.

use model_compact_intrinsic::{
    Bsim4NativeBody, Bsim4NativeGate, Bsim4NativeOccurrenceMetadata, Bsim4NativeSeriesConnection,
};
use model_kernel_api::{Binding, Equation, EquationKind, residual::Incidence};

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
