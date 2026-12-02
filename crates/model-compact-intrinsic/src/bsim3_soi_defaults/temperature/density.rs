//! Family-specific native junction-density temperature laws.
use model_kernel_api::taylor::{GuardRecorder, arithmetic::Scalar};

use super::{
    Bsim3SoiPreparedOccurrence, Context, exponential::pd_exp, thermal::TemperatureCoordinates,
};
use crate::{ModelError, ModelVariant};

/// Local current densities before multiplication by the physical junction area.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Bsim3SoiLocalDensities<S = f64> {
    /// Bipolar injection density.
    pub bipolar: S,
    /// Diffusion density.
    pub diffusion: S,
    /// Recombination density.
    pub recombination: S,
    /// Tunnelling density.
    pub tunnelling: S,
    /// PD high-level injection coefficient.
    pub high_injection: Option<S>,
}

impl<S: Scalar> Bsim3SoiLocalDensities<S> {
    pub(super) fn is_finite(self) -> bool {
        [
            self.bipolar,
            self.diffusion,
            self.recombination,
            self.tunnelling,
        ]
        .into_iter()
        .chain(self.high_injection)
        .all(Scalar::is_finite)
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Family {
    FdDd { diode: f64, heated_tunnelling: f64 },
    Pd { high_injection: f64 },
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct DensityLaw {
    nominal: [f64; 4],
    exponents: [f64; 4],
    family: Family,
}

impl DensityLaw {
    pub(super) fn prepare(ctx: &Context<'_>) -> Result<Self, ModelError> {
        let nominal = [
            ctx.s("isbjt")?,
            ctx.s("isdif")?,
            ctx.s("isrec")?,
            ctx.s("istun")?,
        ];
        let diode = ctx.s("ndiode")?;
        let xbjt = ctx.m("xbjt")?;
        let xdif = ctx.source.diffusion_temperature_exponent();
        let xrec = ctx.m("xrec")?;
        let xtun = ctx.m("xtun")?;
        let (family, exponents) = if ctx.pd() {
            (
                Family::Pd {
                    high_injection: ctx.s("ahli")?,
                },
                [xbjt / diode, xdif / diode, xrec / ctx.s("nrecf0")?, xtun],
            )
        } else {
            // DD's self-heated load uses the unbinned model ISTUN; its
            // ambient temperature preparation and FD use the size bin.
            let heated_tunnelling = if ctx.source.parameters().variant() == ModelVariant::Bsim3SoiDd
            {
                ctx.m("istun")?
            } else {
                nominal[3]
            };
            (
                Family::FdDd {
                    diode,
                    heated_tunnelling,
                },
                [
                    xbjt / diode,
                    xdif / diode,
                    xrec / diode / 2.0,
                    xtun / ctx.s("ntun")?,
                ],
            )
        };
        super::all_finite(exponents, "SOI junction exponents")?;
        Ok(Self {
            nominal,
            exponents,
            family,
        })
    }

    fn energy<S: Scalar>(self, ratio: S, vt: S, bandgap: f64) -> S {
        let gap = match self.family {
            Family::FdDd { diode, .. } => bandgap / diode,
            Family::Pd { .. } => 1.115,
        };
        ratio.offset(-1.0) * (S::constant(gap) / vt)
    }

    fn fd_dd_factor<S: Scalar>(self, index: usize, ratio: S, exponential: S) -> S {
        let power = ratio.powf(self.exponents[index]);
        match index {
            0 | 1 => power * exponential,
            2 => power * exponential.sqrt(),
            _ => power,
        }
    }

    fn pd_factor<S: Scalar>(
        self,
        index: usize,
        argument: S,
        site: u16,
        guards: &mut GuardRecorder<'_>,
    ) -> S {
        pd_exp(argument.scale(self.exponents[index]), site, guards, false).0
    }

    pub(super) fn evaluate<S: Scalar>(
        self,
        ratio: S,
        vt: S,
        bandgap: f64,
        heated: bool,
        guards: &mut GuardRecorder<'_>,
    ) -> Bsim3SoiLocalDensities<S> {
        let energy = self.energy(ratio, vt, bandgap);
        match self.family {
            Family::FdDd {
                heated_tunnelling, ..
            } => {
                let exponential = energy.exp();
                let tunnelling = if heated {
                    heated_tunnelling
                } else {
                    self.nominal[3]
                };
                Bsim3SoiLocalDensities {
                    bipolar: self
                        .fd_dd_factor(0, ratio, exponential)
                        .scale(self.nominal[0]),
                    diffusion: self
                        .fd_dd_factor(1, ratio, exponential)
                        .scale(self.nominal[1]),
                    recombination: self
                        .fd_dd_factor(2, ratio, exponential)
                        .scale(self.nominal[2]),
                    tunnelling: self.fd_dd_factor(3, ratio, exponential).scale(tunnelling),
                    high_injection: None,
                }
            }
            Family::Pd { high_injection } => {
                let bipolar = self.pd_factor(0, energy, 23, guards);
                // Equal native temperature exponents share both the factor
                // and its branch trace, rather than evaluating it twice.
                let diffusion = if self.exponents[0].to_bits() == self.exponents[1].to_bits() {
                    bipolar
                } else {
                    self.pd_factor(1, energy, 25, guards)
                };
                Bsim3SoiLocalDensities {
                    bipolar: bipolar.scale(self.nominal[0]),
                    diffusion: diffusion.scale(self.nominal[1]),
                    recombination: self.pd_factor(2, energy, 27, guards).scale(self.nominal[2]),
                    tunnelling: self
                        .pd_factor(3, ratio.offset(-1.0), 29, guards)
                        .scale(self.nominal[3]),
                    high_injection: Some(bipolar.scale(high_injection)),
                }
            }
        }
    }

    // The intrinsic body-storage branch needs only the DD diffusion or PD
    // bipolar density. Do not evaluate unused high-field components.
    pub(super) fn storage<S: Scalar>(
        self,
        coordinates: &TemperatureCoordinates<S>,
        ambient: &super::Bsim3SoiJunction,
        guards: &mut GuardRecorder<'_>,
    ) -> (S, S) {
        let zero = S::constant(0.0);
        match self.family {
            Family::FdDd { .. } => {
                let density = if coordinates.active && self.nominal[1] != 0.0 {
                    self.fd_dd_factor(
                        1,
                        coordinates.ratio,
                        self.energy(coordinates.ratio, coordinates.voltage, 1.115)
                            .exp(),
                    )
                    .scale(self.nominal[1])
                } else {
                    S::constant(ambient.diffusion_density)
                };
                (density, zero)
            }
            Family::Pd { high_injection } => {
                if coordinates.active && self.nominal[0] != 0.0 {
                    let factor = self.pd_factor(
                        0,
                        self.energy(coordinates.ratio, coordinates.voltage, 1.115),
                        12,
                        guards,
                    );
                    (factor.scale(self.nominal[0]), factor.scale(high_injection))
                } else {
                    (
                        S::constant(ambient.bipolar_density),
                        S::constant(ambient.high_injection.unwrap_or(0.0)),
                    )
                }
            }
        }
    }
}

impl Bsim3SoiPreparedOccurrence {
    /// Evaluate intrinsic junction densities at the trial temperature rise.
    /// Inactive heating returns the original checked ambient coefficients.
    /// The PD exponential limits are recorded at guard sites 23–30.
    ///
    /// # Errors
    /// Invalid active temperature or nonrepresentable density.
    pub fn evaluate_junction_densities<S: Scalar>(
        &self,
        temperature_rise: S,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<Bsim3SoiLocalDensities<S>, ModelError> {
        let coordinates = self.temperature_coordinates(temperature_rise)?;
        let junction = &self.junction;
        let result = if coordinates.active {
            junction.density_law.evaluate(
                coordinates.ratio,
                coordinates.voltage,
                1.115,
                true,
                guards,
            )
        } else {
            Bsim3SoiLocalDensities {
                bipolar: S::constant(junction.bipolar_density),
                diffusion: S::constant(junction.diffusion_density),
                recombination: S::constant(junction.recombination_density),
                tunnelling: S::constant(junction.tunnelling_density),
                high_injection: junction.high_injection.map(S::constant),
            }
        };
        if !result.is_finite() {
            return Err(ModelError::InvalidPhysicalParameter(
                "SOI junction densities",
            ));
        }
        Ok(result)
    }
}
