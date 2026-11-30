//! Extrinsic base/collector and parasitic substrate transport and storage,
//! definition §§4.7.3, 4.8.8 and 4.9.

use model_kernel_api::{Error, Result, taylor::arithmetic::Scalar};

use crate::{
    Prepared, ReverseGain, Temperature,
    math::{density, exp_difference, smooth_positive},
};

/// Substrate voltage coordinates of the four-terminal bipolar topology.
#[derive(Clone, Copy, Debug)]
pub struct SubstrateBias<S> {
    pub intrinsic_collector: S,
    pub internal_buried_layer: S,
    pub external_buried_layer: S,
}

/// NPN-normalized reverse-junction voltage coordinates.
#[derive(Clone, Copy, Debug)]
pub struct ReverseBias<S> {
    /// B1-C4.
    pub internal_base: S,
    /// B-C3.
    pub external_base: S,
    /// Absent for the three-electrical-terminal device.
    pub substrate: Option<SubstrateBias<S>>,
}

/// Reverse transport currents and extrinsic diffusion storage.
#[derive(Clone, Copy, Debug)]
pub struct Reverse<S> {
    pub nonideal_base_current: S,
    pub internal_base_current: S,
    pub external_base_current: S,
    pub internal_substrate_current: S,
    pub external_substrate_current: S,
    pub substrate_collector_current: S,
    pub internal_charge: S,
    pub external_charge: S,
    pub external_attenuation: S,
}

struct Path<S> {
    base: S,
    substrate: S,
    storage: S,
}

impl<S: Scalar> Path<S> {
    fn new(
        temperature: Temperature<S>,
        voltage: S,
        substrate_voltage: Option<S>,
        reverse_substrate: bool,
    ) -> Self {
        let transport = temperature.transport;
        let substrate = temperature.substrate;
        let storage = temperature.storage;
        let normalized = voltage / temperature.vt;
        let exponential = normalized.exp();
        let base_scale = transport.is.scale(4.) / transport.ik;
        let injection = base_scale * normalized.exp_m1()
            / (base_scale * exponential).offset(1.).sqrt().offset(1.);
        let base = transport.ik.scale(0.5) * injection / transport.bri;
        let substrate_current = substrate_voltage.map_or_else(
            || S::constant(0.),
            |substrate_voltage| {
                let difference = if reverse_substrate {
                    exp_difference(normalized, substrate_voltage / temperature.vt)
                } else {
                    normalized.exp_m1()
                };
                substrate.iss.scale(2.) * difference
                    / (transport.is.scale(4.) / substrate.iks * exponential)
                        .offset(1.)
                        .sqrt()
                        .offset(1.)
            },
        );
        let collector_density =
            density(((voltage - temperature.junction.vdc) / temperature.vt).exp());
        let epi_scale = storage.tepi.scale(4.) * temperature.vt / temperature.resistance.rcv;
        let stored = storage.taur.scale(0.5)
            * (storage.taub * transport.ik * injection + epi_scale * collector_density.scale(2.))
            / (storage.taub + storage.tepi);
        Self {
            base,
            substrate: substrate_current,
            storage: stored,
        }
    }

    fn scaled(self, factor: S) -> Self {
        Self {
            base: self.base * factor,
            substrate: self.substrate * factor,
            storage: self.storage * factor,
        }
    }
}

fn attenuation<S: Scalar>(
    temperature: Temperature<S>,
    bias: ReverseBias<S>,
    path: &Path<S>,
    external_fraction: f64,
) -> S {
    let transport = temperature.transport;
    let substrate_saturation = if bias.substrate.is_some() {
        temperature.substrate.iss
    } else {
        S::constant(0.)
    };
    let contact = temperature.resistance.rcc;
    let low_current_drop =
        (transport.is / transport.bri + substrate_saturation).scale(external_fraction) * contact;
    if low_current_drop.value() == 0. {
        // With no external path or no saturation current, the physical
        // attenuation tends to unity, including the remaining stored charge.
        return S::constant(1.);
    }
    let onset = temperature.vt * (S::constant(2.) - (low_current_drop / temperature.vt).ln());
    let overdrive = smooth_positive(bias.external_base - onset, S::constant(0.055));
    let ohmic_drop = (path.base + path.substrate) * contact;
    overdrive / (low_current_drop + ohmic_drop + overdrive)
}

impl Prepared {
    /// Evaluate extrinsic reverse base current, substrate injection, and
    /// diffusion charge, preserving the three- and four-terminal topologies.
    ///
    /// # Errors
    /// Invalid conductance floor or nonrepresentable constitutive state.
    pub fn reverse<S: Scalar>(
        &self,
        temperature: Temperature<S>,
        bias: ReverseBias<S>,
        gmin: f64,
    ) -> Result<Reverse<S>> {
        if !gmin.is_finite() || gmin < 0. {
            return Err(Error::Domain("invalid 504.12.1 conductance floor".into()));
        }
        let model = self.model();
        let vt = temperature.vt;
        let normalized = bias.internal_base / vt;
        let nonideal_base_current = temperature.transport.ibr * normalized.exp_m1()
            / (normalized.scale(0.5).exp() + (S::constant(0.5 * model.base.vlr) / vt).exp())
            + bias.internal_base.scale(gmin);
        let mut internal = Path::new(
            temperature,
            bias.internal_base,
            bias.substrate.map(|sub| sub.internal_buried_layer),
            model.reverse_substrate,
        );
        let unity = S::constant(1.);
        let mut external_attenuation = S::constant(0.);
        let external = if model.reverse_gain == ReverseGain::Basic {
            Path {
                base: S::constant(0.),
                substrate: S::constant(0.),
                storage: S::constant(0.),
            }
        } else {
            internal = internal.scaled(unity.offset(-model.base.xext));
            let path = Path::new(
                temperature,
                bias.external_base,
                bias.substrate.map(|sub| sub.external_buried_layer),
                model.reverse_substrate,
            )
            .scaled(S::constant(model.base.xext));
            external_attenuation = if model.reverse_gain == ReverseGain::OhmicAsymptote {
                attenuation(temperature, bias, &path, model.base.xext)
            } else {
                unity
            };
            path.scaled(external_attenuation)
        };
        let substrate_collector_current = bias.substrate.map_or_else(
            || S::constant(0.),
            |sub| {
                let saturation = if model.substrate.icss < 0. {
                    temperature.substrate.iss
                } else {
                    temperature.substrate.icss
                };
                saturation * (sub.intrinsic_collector / vt).exp_m1()
            },
        );
        let point = Reverse {
            nonideal_base_current,
            internal_base_current: internal.base,
            external_base_current: external.base,
            internal_substrate_current: internal.substrate,
            external_substrate_current: external.substrate,
            substrate_collector_current,
            internal_charge: internal.storage,
            external_charge: external.storage,
            external_attenuation,
        };
        if [
            point.nonideal_base_current,
            point.internal_base_current,
            point.external_base_current,
            point.internal_substrate_current,
            point.external_substrate_current,
            point.substrate_collector_current,
            point.internal_charge,
            point.external_charge,
            point.external_attenuation,
        ]
        .into_iter()
        .all(Scalar::is_finite)
        {
            Ok(point)
        } else {
            Err(Error::Domain("nonfinite 504.12.1 reverse state".into()))
        }
    }
}
