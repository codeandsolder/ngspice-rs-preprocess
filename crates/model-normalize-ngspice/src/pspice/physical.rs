//! Model-declaration selection for `PSpice` devices. The source level
//! and target physical variant are distinct. The established level-7
//! projection targets Berkeley BSIM3v3.2.4; Cadence level 6 denotes a
//! different BSIM3 generation and has no qualified projection.
use super::{parameter, set_parameter};
use crate::model_card::{ModelCard, parse_spice_constant};
use anyhow::{Context, Result, bail, ensure};

/// Qualified physical model implementation selected by the `PSpice` frontend.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum PhysicalKind {
    Diode,
    Mos1,
    Mos2,
    Mos3,
    Ekv26,
    Mextram50412p1,
    Bsim3V324,
    Bsim4V450,
    Resistor,
    Capacitor,
    Inductor,
    NonlinearCapacitor,
    NonlinearInductor,
    ThresholdVoltageSwitch,
    ThresholdCurrentSwitch,
    ContinuousVoltageSwitch,
    ContinuousCurrentSwitch,
}

impl PhysicalKind {
    /// Target version fixed by the source physical-model selector.
    #[must_use = "the version identifies the selected implementation"]
    pub const fn version(self) -> Option<&'static str> {
        match self {
            Self::Ekv26 => Some("2.6"),
            Self::Mextram50412p1 => Some("504.12.1"),
            Self::Bsim3V324 => Some("3.2.4"),
            Self::Bsim4V450 => Some("4.5.0"),
            _ => None,
        }
    }

    /// Whether the physical model uses a nominal temperature coordinate.
    #[must_use = "nominal temperature belongs to the selected physical law"]
    pub const fn has_nominal_temperature(self) -> bool {
        !matches!(
            self,
            Self::Mextram50412p1
                | Self::ThresholdVoltageSwitch
                | Self::ThresholdCurrentSwitch
                | Self::ContinuousVoltageSwitch
                | Self::ContinuousCurrentSwitch
        )
    }

    fn apply(self, card: &mut ModelCard) -> Result<()> {
        let level = match self {
            Self::Bsim3V324 => "8",
            Self::Bsim4V450 => "14",
            _ => return Ok(()),
        };
        set_parameter(card, "level", level)?;
        set_parameter(
            card,
            "version",
            self.version().context("missing selected MOS version")?,
        )
    }
}

/// Source declaration and effective model selection, before native spelling
/// replaces its physical selector.
///
/// For AKO the selection uses the inherited
/// effective declaration, while the declared card remains the source card.
#[derive(Debug)]
pub struct PhysicalProjection {
    /// Original lexical declaration, without inherited parameters.
    pub declaration: ModelCard,
    /// Enclosing lexical subcircuit path.
    pub scope: Vec<String>,
    /// Effective source level after AKO inheritance, zero when omitted.
    pub source_level: u16,
    /// Actual selected physical implementation.
    pub kind: PhysicalKind,
}

pub(super) fn project_junction(card: &mut ModelCard) -> Result<Option<(PhysicalKind, u16)>> {
    let family = card.family.to_ascii_lowercase();
    if !matches!(family.as_str(), "d" | "nmos" | "pmos") {
        return Ok(None);
    }
    let level = parameter(card, "level")
        .map(|value| {
            parse_spice_constant(&value).context("PSpice physical model level must be constant")
        })
        .transpose()?;
    // Preserve native passthrough for variants not covered by the typed
    // mixed-dialect contract. They cannot be selected by an occurrence binder.
    let numeric = level.unwrap_or(0.);
    if !numeric.is_finite()
        || !(0. ..=f64::from(u16::MAX)).contains(&numeric)
        || numeric.fract() != 0.
    {
        bail!("invalid PSpice physical model level {numeric}");
    }
    let source_level: u16 = format!("{numeric:.0}").parse()?;
    let kind = if family == "d" {
        match source_level {
            0 | 1 => PhysicalKind::Diode,
            _ => return Ok(None),
        }
    } else {
        match source_level {
            0 | 1 => PhysicalKind::Mos1,
            2 => PhysicalKind::Mos2,
            3 => PhysicalKind::Mos3,
            5 => PhysicalKind::Ekv26,
            6 => {
                bail!("PSpice MOS LEVEL=6 selects BSIM3 version 2.0; no qualified native lowering")
            }
            7 => PhysicalKind::Bsim3V324,
            8 => PhysicalKind::Bsim4V450,
            _ => return Ok(None),
        }
    };
    if let Some(expected) = kind.version() {
        let mut versions = card
            .parameters
            .iter()
            .filter(|p| p.name.eq_ignore_ascii_case("version"));
        if let Some(field) = versions.next() {
            ensure!(
                versions.next().is_none(),
                "duplicate PSpice VERSION assignment on {}",
                card.name
            );
            let version = field
                .expression
                .as_deref()
                .context("PSpice VERSION requires a value")?;
            validate_version(kind, expected, version, &card.name)?;
        }
    }
    if kind == PhysicalKind::Ekv26 {
        let tag = if family == "nmos" {
            model_kernel_ekv::pspice::NMOS_FAMILY
        } else {
            model_kernel_ekv::pspice::PMOS_FAMILY
        };
        tag.clone_into(&mut card.family);
    } else {
        kind.apply(card)?;
    }
    Ok(Some((kind, source_level)))
}

fn validate_version(kind: PhysicalKind, expected: &str, version: &str, name: &str) -> Result<()> {
    let version = version.trim_matches(['\'', '"']);
    ensure!(
        kind != PhysicalKind::Ekv26,
        "PSpice EKV has no explicit VERSION selector"
    );
    let accepted = match kind {
        PhysicalKind::Bsim3V324 => matches!(version, "3.2.4" | "3.24"),
        PhysicalKind::Bsim4V450 => matches!(version, "4.5.0" | "4.5" | "4.50"),
        _ => false,
    };
    ensure!(
        accepted,
        "PSpice model {name} selects version {version}, not qualified version {expected}"
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model_card::parse_model_card;

    #[test]
    fn bsim3_projection_admits_only_established_release_spellings() -> Result<()> {
        for family in ["NMOS", "PMOS"] {
            for (suffix, admitted) in [
                ("", true),
                (" VERSION=3.24", true),
                (" VERSION=3.2.4", true),
                (" VERSION='3.2.4'", true),
                (" VERSION=3.2", false),
                (" VERSION=3.20", false),
                (" VERSION=3.21", false),
                (" VERSION=3.22", false),
                (" VERSION=3.23", false),
                (" VERSION=3.2.0", false),
                (" VERSION=3.2.1", false),
                (" VERSION=3.2.2", false),
                (" VERSION=3.2.3", false),
                (" VERSION=3.3", false),
                (" VERSION=3.24foo", false),
                (" VERSION", false),
                (" VERSION=3.24 VERSION=3.2.4", false),
            ] {
                let mut model = parse_model_card(
                    &format!(".model m {family} LEVEL=7{suffix} VTH0=0.6"),
                    1,
                    &[],
                )?;
                let result = project_junction(&mut model);
                if admitted {
                    assert_eq!(result?, Some((PhysicalKind::Bsim3V324, 7)));
                    assert_eq!(parameter(&model, "level").as_deref(), Some("8"));
                    assert_eq!(parameter(&model, "version").as_deref(), Some("3.2.4"));
                    assert_eq!(parameter(&model, "vth0").as_deref(), Some("0.6"));
                    assert_eq!(model.family, family);
                } else {
                    assert!(result.is_err(), "{family}{suffix}");
                }
                let mut old =
                    parse_model_card(&format!(".model m {family} LEVEL=6{suffix}"), 1, &[])?;
                assert!(
                    project_junction(&mut old).is_err(),
                    "level 6 {family}{suffix}"
                );
            }
        }
        Ok(())
    }
}
