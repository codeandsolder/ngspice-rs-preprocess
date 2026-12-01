//! Native BSIM3 v3.0 adapter to the common early-release artifact.
use super::{
    bsim3_early::{self, EarlyKernel, EarlyModel, EarlyPrepared, IntrinsicMetadata},
    domain,
};
use model_compact_intrinsic::{
    ModelVariant, MosPolarity, ParameterValue,
    bsim3v0::{
        Bsim3V0Bias, Bsim3V0InstanceSetup, Bsim3V0ModelSetup, Bsim3V0TerminalSample,
        NoiseDensities, NqsPoint, TerminalPoint,
    },
};
use model_kernel_api::{
    Error, Result,
    taylor::{GuardRecorder, arithmetic::Series},
};

pub type Bsim3V0Kernel = EarlyKernel<Bsim3V0ModelSetup>;
pub type Bsim3V0Prepared = EarlyPrepared<Bsim3V0ModelSetup>;
pub type Bsim3V0Metadata = bsim3_early::EarlyMetadata;
pub type Compiled = bsim3_early::Compiled<Bsim3V0ModelSetup>;

/// Bind the ordered source assignments only after resolving the first literal
/// VERSION token. VERSION is not a v3.0 physical parameter.
/// # Errors
/// Wrong source revision or invalid model parameters.
pub fn source_model(
    level: i32,
    polarity: MosPolarity,
    nominal_kelvin: f64,
    assignments: &[(&str, ParameterValue)],
) -> Result<Bsim3V0ModelSetup> {
    let first = assignments
        .iter()
        .find(|(name, _)| name.eq_ignore_ascii_case("version"))
        .map(|(_, value)| match value {
            ParameterValue::Text(version) => Ok(version.as_str()),
            _ => Err(Error::Domain(
                "BSIM3 source VERSION must be literal text".into(),
            )),
        })
        .transpose()?;
    if ModelVariant::from_level_version(level, first).map_err(|error| domain(&error))?
        != ModelVariant::Bsim3V0
    {
        return Err(Error::Unsupported("source is not native BSIM3 v3.0"));
    }
    Bsim3V0ModelSetup::prepare(
        assignments
            .iter()
            .filter(|(name, _)| !name.eq_ignore_ascii_case("version"))
            .cloned(),
        polarity,
        nominal_kelvin,
    )
    .map_err(|error| domain(&error))
}

/// Bind an executable v3.0 artifact with frozen structural selectors.
/// # Errors
/// Invalid physical inputs or interface layout.
pub fn artifact(
    model: &Bsim3V0ModelSetup,
    template: &[(&str, ParameterValue)],
    temperature: f64,
    gmin: f64,
    fingerprint: [u8; 16],
) -> Result<Compiled> {
    bsim3_early::artifact(model, template, temperature, gmin, fingerprint)
}

impl EarlyModel for Bsim3V0ModelSetup {
    const VARIANT: ModelVariant = ModelVariant::Bsim3V0;
    const FAMILY: &'static str = "bsim3v0";
    type Physical = Bsim3V0InstanceSetup;
    type Sample = Bsim3V0TerminalSample;
    fn prepare_occurrence<'a>(
        &self,
        source: impl IntoIterator<Item = (&'a str, ParameterValue)>,
        temperature: f64,
    ) -> Result<Self::Physical> {
        self.prepare_instance(source, temperature)
            .map_err(|e| domain(&e))
    }
    fn physical_metadata(p: &Self::Physical) -> IntrinsicMetadata {
        IntrinsicMetadata {
            polarity: if p.polarity == MosPolarity::Nmos {
                1
            } else {
                -1
            },
            multiplier: p.multiplier,
            vth0: p.threshold_parameter(),
            vcrit: p.vcrit,
            series: [p.drain.series_conductance, p.source.series_conductance],
        }
    }
    fn nqs_enabled(p: &Self::Physical) -> bool {
        p.nqs_enabled()
    }
    fn terminal_sample(
        p: &Self::Physical,
        voltage: [f64; 4],
        guards: &mut GuardRecorder<'_>,
    ) -> Result<Self::Sample> {
        p.terminal_sample(voltage, guards).map_err(|e| domain(&e))
    }
    fn terminal(sample: &Self::Sample) -> &TerminalPoint {
        &sample.terminal
    }
    fn static_components(sample: &Self::Sample) -> ([f64; 5], bool) {
        let c = &sample.channel;
        (
            [
                c.ids,
                if c.reverse { c.isub } else { 0. },
                if c.reverse { 0. } else { c.isub },
                sample.junctions.drain.current_a,
                sample.junctions.source.current_a,
            ],
            c.reverse,
        )
    }
    fn nqs_sample(
        p: &Self::Physical,
        voltage: [f64; 4],
        deficit: f64,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<(NqsPoint, Self::Sample)> {
        p.nqs_sample(voltage, deficit, guards)
            .map_err(|e| domain(&e))
    }
    fn terminal_taylor(
        p: &Self::Physical,
        voltage: &[Series; 4],
        guards: &mut GuardRecorder<'_>,
        write: impl FnOnce(&TerminalPoint<Series>) -> Result<()>,
    ) -> Result<()> {
        let point = p.terminal_taylor(voltage, guards).map_err(|e| domain(&e))?;
        write(&point)
    }
    fn nqs_taylor(
        p: &Self::Physical,
        voltage: &[Series; 4],
        deficit: &Series,
        guards: &mut GuardRecorder<'_>,
        write: impl FnOnce(&NqsPoint<Series>) -> Result<()>,
    ) -> Result<()> {
        let point = p
            .nqs_taylor(voltage, deficit, guards)
            .map_err(|e| domain(&e))?;
        write(&point)
    }
    fn noise(p: &Self::Physical, [drain, gate, source, bulk]: [f64; 4]) -> Result<NoiseDensities> {
        let sign = if p.polarity == MosPolarity::Nmos {
            1.
        } else {
            -1.
        };
        p.noise_densities(Bsim3V0Bias {
            vds: sign * (drain - source),
            vgs: sign * (gate - source),
            vbs: sign * (bulk - source),
        })
        .map_err(|e| domain(&e))
    }
}
