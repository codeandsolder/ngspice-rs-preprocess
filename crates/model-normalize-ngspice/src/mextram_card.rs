//! Source-selected `PSpice` level 2 model binding. Native BJT LEVEL=2 is
//! not this family. See `PSpice` Reference Guide 16.6 pp. 272, 283–287.

use anyhow::{Context, Result, bail, ensure};
use model_kernel_mextram::{Model, Occurrence, OperatingTemperature, Polarity, ReverseGain};

use crate::model_card::{ModelCard, parse_spice_constant};

/// Explicit normalized source-family tags.
pub const NPN_FAMILY: &str = "pspice_mextram50412p1_npn";
pub const PNP_FAMILY: &str = "pspice_mextram50412p1_pnp";

/// A complete physical card, with default occurrence settings resolved.
#[derive(Clone, Debug)]
pub struct MextramModel {
    model: Model,
    occurrence: Occurrence,
}

/// An independently bound physical model and occurrence. The consumer must
/// bind the fourth electrical terminal to ground when omitted by the source.
#[derive(Clone, Debug)]
pub struct BoundMextram {
    pub model: Model,
    pub occurrence: Occurrence,
}

fn positive(value: f64, name: &str) -> Result<f64> {
    ensure!(value.is_finite() && value > 0., "invalid MEXTRAM {name}");
    Ok(value)
}

fn temperature(name: &str, value: f64) -> Result<Option<OperatingTemperature>> {
    Ok(Some(match name {
        "temp" | "t_abs" => OperatingTemperature::AbsoluteKelvin(positive(value + 273.15, name)?),
        "dtemp" | "t_rel_global" => {
            ensure!(value.is_finite(), "invalid MEXTRAM temperature offset");
            OperatingTemperature::RelativeKelvin(value)
        }
        _ => return Ok(None),
    }))
}

impl MextramModel {
    /// Resolve model parameters in declaration order. Repeated assignments
    /// and aliases use last-assignment semantics (including inherited cards).
    ///
    /// # Errors
    /// Invalid or unsupported source parameter, flag or physical domain.
    pub fn compile<'a>(
        polarity: Polarity,
        parameters: impl IntoIterator<Item = (&'a str, f64)>,
        gmin: f64,
    ) -> Result<Self> {
        // The PSpice source defaults predate the official standalone VA
        // defaults; keep the distinction at this boundary.
        let mut model = Model {
            polarity,
            reverse_gain: ReverseGain::Basic,
            distributed_base: false,
            ..Model::default()
        };
        let mut occurrence = Occurrence {
            substrate: true,
            gmin,
            ..Occurrence::default()
        };
        for (name, value) in parameters {
            ensure!(value.is_finite(), "nonfinite MEXTRAM parameter {name}");
            let key = name.to_ascii_lowercase();
            if let Some(policy) = temperature(&key, value)? {
                occurrence.temperature = policy;
                continue;
            }
            match key.as_str() {
                "level" => ensure!(matches!(value, 2.), "PSpice MEXTRAM requires LEVEL=2"),
                "type" => {
                    let expected: f64 = if polarity == Polarity::Npn { 1. } else { -1. };
                    ensure!(
                        value.to_bits() == expected.to_bits(),
                        "MEXTRAM TYPE contradicts model polarity"
                    );
                }
                "mult" => occurrence.multiplicity = positive(value, name)?,
                "gmin" => occurrence.gmin = value,
                "rth" | "cth" | "ath" => bail!(
                    "PSpice MEXTRAM does not define a self-heating terminal; bind an explicit thermal artifact instead"
                ),
                _ => {
                    let canonical = match key.as_str() {
                        "br" => "bri",
                        "ikf" => "ik",
                        "vaf" => "vef",
                        "var" => "ver",
                        "rc" => "rcc",
                        "mjc" => "mc",
                        "vjc" => "pc",
                        "vje" => "pe",
                        "vjs" => "ps",
                        "xc" => "xp",
                        "tnom" | "t_measured" => "tref",
                        _ => &key,
                    };
                    model.set_parameter(canonical, value)?;
                }
            }
        }
        ensure!(
            occurrence.gmin.is_finite() && occurrence.gmin >= 0.,
            "invalid MEXTRAM GMIN"
        );
        model.validate()?;
        Ok(Self { model, occurrence })
    }

    /// Resolve one occurrence after lexical parameter expansion. Area and
    /// parallel multiplicity scale the entire physical device, not only its
    /// current sources. The model's MULT is independent of instance scaling.
    ///
    /// # Errors
    /// Invalid or unsupported occurrence parameter or effective multiplicity.
    pub fn bind<'a>(
        &self,
        parameters: impl IntoIterator<Item = (&'a str, f64)>,
    ) -> Result<BoundMextram> {
        let mut occurrence = self.occurrence;
        let mut area = 1.;
        let mut parallel = 1.;
        for (name, value) in parameters {
            let key = name.to_ascii_lowercase();
            if let Some(policy) = temperature(&key, value)? {
                occurrence.temperature = policy;
                continue;
            }
            match key.as_str() {
                "area" => area = positive(value, name)?,
                "m" | "mult" => parallel = positive(value, name)?,
                _ => bail!("unsupported MEXTRAM occurrence parameter {name}"),
            }
        }
        occurrence.multiplicity = positive(
            occurrence.multiplicity * area * parallel,
            "effective multiplicity",
        )?;
        Ok(BoundMextram {
            model: self.model,
            occurrence,
        })
    }
}

/// Compile an explicit source-family card after lexical number resolution.
///
/// # Errors
/// Invalid or unsupported parameter/flag, unresolved expression or domain.
pub fn mextram_resolved(
    card: &ModelCard,
    gmin: f64,
    mut resolve_number: impl FnMut(&str) -> Result<f64>,
) -> Result<Option<MextramModel>> {
    let polarity = if card.family.eq_ignore_ascii_case(NPN_FAMILY) {
        Polarity::Npn
    } else if card.family.eq_ignore_ascii_case(PNP_FAMILY) {
        Polarity::Pnp
    } else {
        return Ok(None);
    };
    let parameters = card
        .parameters
        .iter()
        .map(|parameter| {
            let expression = parameter.expression.as_deref().with_context(|| {
                format!(
                    "MEXTRAM parameter {} requires a scalar value",
                    parameter.name
                )
            })?;
            Ok((parameter.name.as_str(), resolve_number(expression)?))
        })
        .collect::<Result<Vec<_>>>()?;
    Ok(Some(MextramModel::compile(polarity, parameters, gmin)?))
}

/// Compile an explicit source-family card of literal scalar parameters.
///
/// # Errors
/// Invalid or unsupported physical parameter or nonliteral expression.
pub fn mextram_literals(card: &ModelCard, gmin: f64) -> Result<Option<MextramModel>> {
    mextram_resolved(card, gmin, parse_spice_constant)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{linked_source::RootKind, parameter_scope::ModelLibrary};
    use model_kernel_mextram::{Layout, ThermalMode};

    #[test]
    fn explicit_family_defaults_and_aliases() -> Result<()> {
        let cards = crate::model_card::parse_model_cards(
            b".model a npn(level=2)\n.model b pspice_mextram50412p1_pnp(level=2 br=8 ikf=.2 vaf=50 var=3 rc=7 mjc=.4 vjc=.45 vje=.3 vjs=.25 xc=.1 mult=2 tnom=20)\n",
        )?;
        assert!(mextram_literals(&cards[0], 1e-13)?.is_none());
        let bound = mextram_literals(&cards[1], 1e-13)?
            .context("missing MEXTRAM model")?
            .bind([("area", 1.5), ("m", 2.), ("temp", 70.)])?;
        assert_eq!(bound.model.polarity, Polarity::Pnp);
        assert_eq!(bound.model.reverse_gain, ReverseGain::Basic);
        assert!(!bound.model.distributed_base);
        assert_eq!(bound.occurrence.thermal, ThermalMode::Isothermal);
        assert_eq!(
            Layout::new(
                &bound.model,
                bound.occurrence.substrate,
                bound.occurrence.thermal
            )?
            .terminal_count(),
            4
        );
        for (actual, expected) in [
            (bound.model.base.bri, 8.),
            (bound.model.base.ik, 0.2),
            (bound.model.base.vef, 50.),
            (bound.model.base.ver, 3.),
            (bound.model.resistances.rcc, 7.),
            (bound.model.junctions.mc, 0.4),
            (bound.model.junctions.pc, 0.45),
            (bound.model.junctions.pe, 0.3),
            (bound.model.substrate.ps, 0.25),
            (bound.model.junctions.xp, 0.1),
            (bound.model.temperature.tref, 20.),
            (bound.occurrence.multiplicity, 6.),
            (
                bound
                    .occurrence
                    .temperature
                    .resolve(model_kernel_api::TemperatureContext::uniform(300.))?
                    .ambient_kelvin(),
                343.15,
            ),
        ] {
            assert!((actual - expected).abs() <= 1e-13 * expected.abs());
        }
        let artifact = model_kernel_mextram::artifact(&bound.model, bound.occurrence, [8; 16])?;
        assert_eq!(artifact.descriptor().family, "mextram50412p1");
        Ok(())
    }

    #[test]
    fn lexical_binding_and_invalid_fields() -> Result<()> {
        let library = ModelLibrary::parse_source(
            b".subckt cell c b e params: gain=2\n.model a pspice_mextram50412p1_npn(level=2 bf={gain*100} exphi=1 exmod=2 dta=7 dtemp=10)\n.ends cell\n",
            RootKind::Include,
        )?;
        for gain in [1_f64, 4.] {
            let model = library
                .resolve_mextram(0, &[(1, "gain", gain)], 1e-13)?
                .context("missing scoped MEXTRAM model")?;
            let bound = model.bind([])?;
            assert!((gain.mul_add(-100., bound.model.base.bf)).abs() < 1e-12);
            assert!(bound.model.distributed_base);
            assert_eq!(bound.model.reverse_gain, ReverseGain::NoOhmicAsymptote);
            assert!(
                (bound
                    .occurrence
                    .temperature
                    .resolve(model_kernel_api::TemperatureContext::uniform(300.))?
                    .ambient_kelvin()
                    - 310.)
                    .abs()
                    < 1e-12
            );
            assert!((bound.model.prepare(310., 1.)?.ambient() - 317.).abs() < 1e-12);
        }
        for (name, value) in [
            ("level", 1.),
            ("type", -1.),
            ("rcv", 0.),
            ("exphi", 0.5),
            ("rth", 100.),
            ("unknown", 1.),
        ] {
            assert!(MextramModel::compile(Polarity::Npn, [(name, value)], 1e-13).is_err());
        }
        Ok(())
    }
}
