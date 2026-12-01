//! Native BSIM3 v3.1 adapter to the common early-release artifact.
use super::{
    bsim3_early::{self, EarlyKernel, EarlyModel, EarlyPrepared, IntrinsicMetadata},
    domain,
};
use model_compact_intrinsic::{
    BoundParameters, ModelVariant, MosPolarity, ParameterScope, ParameterValue,
    bsim3v31::{
        Bias, ModelDefaults, ModelSetup, NoiseDensities, NqsPoint, PreparedInstance, TerminalSample,
    },
    bsim3v33::TerminalPoint,
};
use model_kernel_api::{
    Error, Result,
    taylor::{GuardRecorder, arithmetic::Series},
};

pub type Bsim3V31Kernel = EarlyKernel<ModelDefaults>;
pub type Bsim3V31Prepared = EarlyPrepared<ModelDefaults>;
pub type Bsim3V31Metadata = bsim3_early::EarlyMetadata;
pub type Compiled = bsim3_early::Compiled<ModelDefaults>;

fn physical_error(e: &model_compact_intrinsic::bsim3v33::Error) -> Error {
    Error::Domain(e.to_string())
}

/// Bind a source-selected v3.1 model. The first lexical VERSION token
/// selects the implementation, while ordered numeric VERSION setters
/// remain model parameters and cannot change that identity.
/// # Errors
/// Wrong source release or invalid typed model setters.
pub fn source_model(
    level: i32,
    polarity: MosPolarity,
    nominal_kelvin: f64,
    first_version: &str,
    assignments: &[(&str, ParameterValue)],
) -> Result<ModelDefaults> {
    if ModelVariant::from_level_version(level, Some(first_version)).map_err(|e| domain(&e))?
        != ModelVariant::Bsim3V1
    {
        return Err(Error::Unsupported("source is not native BSIM3 v3.1"));
    }
    let bound = BoundParameters::bind(
        ModelVariant::Bsim3V1,
        ParameterScope::Model,
        assignments.iter().cloned(),
    )
    .map_err(|e| domain(&e))?;
    ModelDefaults::prepare(&bound, polarity, nominal_kelvin, first_version)
        .map_err(|e| physical_error(&e))
}

/// Bind an executable v3.1 artifact with frozen structural selectors.
/// # Errors
/// Invalid physical inputs, unavailable charge/noise laws, or invalid layout.
pub fn artifact(
    model: &ModelDefaults,
    template: &[(&str, ParameterValue)],
    temperature: f64,
    gmin: f64,
    fingerprint: [u8; 16],
) -> Result<Compiled> {
    bsim3_early::artifact(model, template, temperature, gmin, fingerprint)
}

impl EarlyModel for ModelDefaults {
    const VARIANT: ModelVariant = ModelVariant::Bsim3V1;
    const FAMILY: &'static str = "bsim3v31";
    type Physical = PreparedInstance;
    type Sample = TerminalSample;
    fn prepare_occurrence<'a>(
        &self,
        source: impl IntoIterator<Item = (&'a str, ParameterValue)>,
        temperature: f64,
    ) -> Result<Self::Physical> {
        let bound = BoundParameters::bind(Self::VARIANT, ParameterScope::Instance, source)
            .map_err(|e| domain(&e))?;
        let mut setup =
            ModelSetup::new(self.clone(), temperature).map_err(|e| physical_error(&e))?;
        let p = setup
            .prepare_instance(&bound)
            .map_err(|e| physical_error(&e))?;
        if !p.supports_dynamic_noise() {
            return Err(Error::Unsupported(
                "unqualified BSIM3 v3.1 charge/noise selector",
            ));
        }
        Ok(p)
    }
    fn physical_metadata(p: &Self::Physical) -> IntrinsicMetadata {
        IntrinsicMetadata {
            polarity: if p.polarity() == MosPolarity::Nmos {
                1
            } else {
                -1
            },
            multiplier: p.size().instance.multiplier,
            vth0: p.threshold_parameter(),
            vcrit: p.critical_voltage(),
            series: p.series_conductances(),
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
        p.terminal_sample(voltage, guards)
            .map_err(|e| physical_error(&e))
    }
    fn terminal(sample: &Self::Sample) -> &TerminalPoint {
        &sample.terminal
    }
    fn static_components(sample: &Self::Sample) -> ([f64; 5], bool) {
        let dc = &sample.dc;
        let reverse = dc.mode < 0;
        (
            [
                if reverse { -dc.ids } else { dc.ids },
                if reverse { 0. } else { dc.isub },
                if reverse { dc.isub } else { 0. },
                dc.cbd,
                dc.cbs,
            ],
            reverse,
        )
    }
    fn nqs_sample(
        p: &Self::Physical,
        voltage: [f64; 4],
        deficit: f64,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<(NqsPoint, Self::Sample)> {
        p.nqs_sample(voltage, deficit, guards)
            .map_err(|e| physical_error(&e))
    }
    fn terminal_taylor(
        p: &Self::Physical,
        voltage: &[Series; 4],
        guards: &mut GuardRecorder<'_>,
        write: impl FnOnce(&TerminalPoint<Series>) -> Result<()>,
    ) -> Result<()> {
        let point = p
            .terminal_taylor(voltage, guards)
            .map_err(|e| physical_error(&e))?;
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
            .map_err(|e| physical_error(&e))?;
        write(&point)
    }
    fn noise(p: &Self::Physical, [drain, gate, source, bulk]: [f64; 4]) -> Result<NoiseDensities> {
        let sign = if p.polarity() == MosPolarity::Nmos {
            1.
        } else {
            -1.
        };
        p.noise_densities(Bias {
            vds: sign * (drain - source),
            vgs: sign * (gate - source),
            vbs: sign * (bulk - source),
        })
        .map_err(|e| physical_error(&e))
    }
}
