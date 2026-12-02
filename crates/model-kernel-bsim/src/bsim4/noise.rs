//! Native physical noise sources on the same immutable terminal layout as
//! DC/AC. The correlated drain and gate pair is ONE coherent generator.

use super::{
    Bsim4Layout, Bsim4Prepared, domain,
    layout::{D, G, S},
    physical::polarity,
};
use model_compact_intrinsic::{
    Bsim4Bias, Bsim4NativeGateVoltages, Bsim4NoisePartials, Bsim4NoiseState, Jet,
};
use model_kernel_api::{
    Error, Result,
    noise::{Injection, Sink, Source},
    taylor::GuardRecorder,
};

/// Bias-dependent intrinsic spectrum and original extrinsic resistor
/// conductances, all before parallel multiplicity.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bsim4NoiseObservations {
    pub intrinsic: Bsim4NoiseState,
    pub series_conductances_s: [f64; 2],
    pub gate_conductance_s: f64,
    pub body_conductances_s: [f64; 5],
}

pub(super) fn observe(
    prepared: &Bsim4Prepared,
    layout: Bsim4Layout,
    coordinates: &[f64],
) -> Result<Bsim4NoiseObservations> {
    if coordinates.len() != layout.width {
        return Err(Error::Shape("BSIM4 noise coordinates"));
    }
    let sign = polarity(prepared);
    let [d, g, s, b] = layout.intrinsic;
    let drop = |a: usize, z: usize| sign * (coordinates[a] - coordinates[z]);
    let bias = Bsim4Bias {
        gate: drop(g, s),
        drain: drop(d, s),
        bulk: drop(b, s),
    };
    let law = prepared.physical.intrinsic();
    let mut guards = GuardRecorder::disabled();
    let intrinsic = law
        .evaluate(bias, &mut guards)
        .map_err(|error| domain(&error))?;
    let jet = law
        .evaluate(
            Bsim4Bias {
                gate: Jet::<f64, 3>::coordinate(bias.gate, 0),
                drain: Jet::coordinate(bias.drain, 1),
                bulk: Jet::coordinate(bias.bulk, 2),
            },
            &mut guards,
        )
        .map_err(|error| domain(&error))?;
    let [gate, drain, body] = jet.channel.drain_current_a.gradient;
    let drain = if intrinsic.channel.saturation.transport.bias.reverse {
        -(gate + drain + body)
    } else {
        drain
    };
    let intrinsic_noise = law
        .noise()
        .at_bias(&intrinsic, Bsim4NoisePartials { gate, drain, body })
        .map_err(|error| domain(&error))?;
    let series = prepared
        .physical
        .series()
        .evaluate(bias, [drop(D, d), drop(S, s)])
        .map_err(|error| domain(&error))?;
    let series = intrinsic_noise
        .series_conductances(series.map(|branch| branch.map_or(0., |p| p.conductance_s)))
        .map_err(|error| domain(&error))?;
    let gate = prepared
        .physical
        .gate()
        .evaluate(
            Bsim4NativeGateVoltages {
                external: drop(G, s),
                midgate: drop(layout.overlap_gate, s),
                intrinsic: bias.gate,
            },
            &intrinsic.channel,
        )
        .map_err(|error| domain(&error))?;
    let body = prepared.physical.body().map_or([0.; 5], |network| {
        [
            network.external_to_prime,
            network.external_to_drain,
            network.external_to_source,
            network.prime_to_drain,
            network.prime_to_source,
        ]
        .map(|branch| branch.noise_conductance_s)
    });
    Ok(Bsim4NoiseObservations {
        intrinsic: intrinsic_noise,
        series_conductances_s: series,
        gate_conductance_s: gate.noise_conductance_s,
        body_conductances_s: body,
    })
}

pub(super) fn emit(
    prepared: &Bsim4Prepared,
    layout: Bsim4Layout,
    observations: &Bsim4NoiseObservations,
    frequency: f64,
    sink: &mut dyn Sink,
) -> Result<()> {
    let metadata = prepared.physical.metadata();
    let thermal = 4. * 1.380_648_52e-23 * metadata.temperature_k * metadata.multiplier;
    let [d, g, s, b] = layout.intrinsic;
    let spectrum = observations
        .intrinsic
        .spectrum(frequency)
        .map_err(|error| domain(&error))?;
    let multiplier = metadata.multiplier;
    let branch = super::super::noise::emit;
    for (name, density, a, z) in [
        ("rd", thermal * observations.series_conductances_s[0], D, d),
        ("rs", thermal * observations.series_conductances_s[1], S, s),
        (
            "rg",
            thermal * observations.gate_conductance_s,
            G,
            layout.overlap_gate,
        ),
        ("id", multiplier * spectrum.drain_thermal, d, s),
        ("1overf", multiplier * spectrum.drain_flicker, d, s),
        ("igd", multiplier * spectrum.gate_drain_shot, g, d),
        ("igs", multiplier * spectrum.gate_source_shot, g, s),
        ("igb", multiplier * spectrum.gate_bulk_shot, g, b),
    ] {
        branch(sink, name, density, a, z)?;
    }
    for ((name, conductance), (a, z)) in ["rbpb", "rbdb", "rbsb", "rbpd", "rbps"]
        .into_iter()
        .zip(observations.body_conductances_s)
        .zip(layout.body_edges())
    {
        branch(sink, name, thermal * conductance, a, z)?;
    }
    if spectrum.correlated_drain > 0. || spectrum.correlated_gate > 0. {
        let (active_drain, active_source) = if spectrum.reverse { (s, d) } else { (d, s) };
        let density = spectrum.correlated_drain.max(spectrum.correlated_gate);
        let real = (spectrum.correlated_drain / density).sqrt();
        let imag = (spectrum.correlated_gate / density).sqrt();
        sink.push(Source {
            name: "corl",
            density: multiplier * density,
            injections: &[
                Injection {
                    row: active_drain,
                    re: real,
                    im: 0.,
                },
                Injection {
                    row: g,
                    re: 0.,
                    im: imag,
                },
                Injection {
                    row: active_source,
                    re: -real,
                    im: -imag,
                },
            ],
        })?;
    }
    Ok(())
}
