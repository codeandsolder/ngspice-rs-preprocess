//! Native body-resistance network, including geometry-dependent reductions.
//!
//! The three exact releases use the same five branch identities. Reduced
//! networks retain the native regularization conductances, without inventing
//! thermal noise for artificial contacts.

use crate::{
    Bsim4EffectiveSize, Bsim4InstanceDefaults, Bsim4ModelDefaults, Bsim4NativeBody, ModelError,
};
use model_kernel_api::taylor::arithmetic::Scalar;

type Result<T> = std::result::Result<T, ModelError>;

/// Physical body conductance and its independently specified noise coefficient.
/// All values are before parallel instance multiplicity.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bsim4NativeBodyBranch {
    pub conductance_s: f64,
    pub noise_conductance_s: f64,
}

impl Bsim4NativeBodyBranch {
    fn physical(resistance: f64, gbmin: f64) -> Result<Self> {
        if !resistance.is_finite() {
            return Err(ModelError::InvalidPhysicalParameter(
                "BSIM4 body resistance",
            ));
        }
        let conductance_s = if resistance < 1e-3 {
            1e3
        } else {
            gbmin + resistance.recip()
        };
        if !conductance_s.is_finite() || conductance_s < 0. {
            return Err(ModelError::InvalidPhysicalParameter(
                "BSIM4 body conductance",
            ));
        }
        Ok(Self {
            conductance_s,
            noise_conductance_s: conductance_s,
        })
    }

    const fn artificial(conductance_s: f64) -> Self {
        Self {
            conductance_s,
            noise_conductance_s: 0.,
        }
    }

    /// Current from the branch's first node into its second node.
    ///
    /// # Errors
    /// Nonfinite voltage or current germ.
    pub fn current<S: Scalar>(self, drop: S) -> Result<S> {
        let current = drop.scale(self.conductance_s);
        if current.is_finite() {
            Ok(current)
        } else {
            Err(ModelError::InvalidPhysicalParameter(
                "BSIM4 body current germ",
            ))
        }
    }
}

/// Native body-resistance branch topology, with original drain/source sides.
///
/// External bulk, intrinsic bulk prime and both local junction contacts
/// remain distinct even in the native reduced geometry networks.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bsim4NativeBodyNetwork {
    pub external_to_prime: Bsim4NativeBodyBranch,
    pub external_to_drain: Bsim4NativeBodyBranch,
    pub external_to_source: Bsim4NativeBodyBranch,
    pub prime_to_drain: Bsim4NativeBodyBranch,
    pub prime_to_source: Bsim4NativeBodyBranch,
}

#[derive(Clone, Copy)]
struct Geometry {
    logarithms: [f64; 3],
}

impl Geometry {
    fn new(size: Bsim4EffectiveSize) -> Self {
        Self {
            logarithms: [
                (size.dc_length_m * 1e6).ln(),
                (size.dc_width_per_finger_m * 1e6).ln(),
                size.fingers.ln(),
            ],
        }
    }

    fn resistance(
        self,
        model: &Bsim4ModelDefaults,
        base: &'static str,
        slopes: [&'static str; 3],
    ) -> Result<f64> {
        let base = model.required(base)?;
        if base < 0. {
            return Err(ModelError::InvalidPhysicalParameter(
                "BSIM4 geometry body resistance",
            ));
        }
        let mut exponent = base.ln();
        for (name, logarithm) in slopes.into_iter().zip(self.logarithms) {
            exponent = model.required(name)?.mul_add(logarithm, exponent);
        }
        let value = exponent.exp();
        if value.is_finite() {
            Ok(value)
        } else {
            Err(ModelError::InvalidPhysicalParameter(
                "BSIM4 geometry body resistance",
            ))
        }
    }

    fn parallel(
        self,
        model: &Bsim4ModelDefaults,
        bases: [&'static str; 2],
        slopes: [[&'static str; 3]; 2],
    ) -> Result<f64> {
        let a = self.resistance(model, bases[0], slopes[0])?;
        let b = self.resistance(model, bases[1], slopes[1])?;
        let smaller = a.min(b);
        let larger = a.max(b);
        if larger == 0. {
            return Err(ModelError::InvalidPhysicalParameter(
                "BSIM4 parallel body resistance",
            ));
        }
        Ok(smaller / (1. + smaller / larger))
    }
}

impl Bsim4NativeBodyNetwork {
    pub(crate) fn prepare(
        instance: &Bsim4InstanceDefaults<'_>,
        mode: Bsim4NativeBody,
        size: Bsim4EffectiveSize,
    ) -> Result<Option<Self>> {
        if mode == Bsim4NativeBody::Direct {
            return Ok(None);
        }
        let model = instance.model();
        let gbmin = model.required("gbmin")?;
        if gbmin < 0. {
            return Err(ModelError::InvalidPhysicalParameter("BSIM4 GBMIN"));
        }
        let physical = |r| Bsim4NativeBodyBranch::physical(r, gbmin);
        if mode == Bsim4NativeBody::Fixed {
            return Ok(Some(Self {
                external_to_prime: physical(instance.required("rbpb")?)?,
                external_to_drain: physical(instance.required("rbdb")?)?,
                external_to_source: physical(instance.required("rbsb")?)?,
                prime_to_drain: physical(instance.required("rbpd")?)?,
                prime_to_source: physical(instance.required("rbps")?)?,
            }));
        }
        let geometry = Geometry::new(size);
        let given = |name| model.is_given(name).unwrap_or(false);
        let three = given("rbps0") && given("rbpd0");
        let five =
            three && (given("rbsbx0") || given("rbsby0")) && (given("rbdbx0") || given("rbdby0"));
        let external_to_prime = physical(geometry.parallel(
            model,
            ["rbpbx0", "rbpby0"],
            [
                ["rbpbxl", "rbpbxw", "rbpbxnf"],
                ["rbpbyl", "rbpbyw", "rbpbynf"],
            ],
        )?)?;
        let prime_to_drain = if three {
            physical(geometry.resistance(model, "rbpd0", ["rbpdl", "rbpdw", "rbpdnf"])?)?
        } else {
            Bsim4NativeBodyBranch::artificial(1e3)
        };
        let prime_to_source = if three {
            physical(geometry.resistance(model, "rbps0", ["rbpsl", "rbpsw", "rbpsnf"])?)?
        } else {
            Bsim4NativeBodyBranch::artificial(1e3)
        };
        let shared_slopes = [
            ["rbsdbxl", "rbsdbxw", "rbsdbxnf"],
            ["rbsdbyl", "rbsdbyw", "rbsdbynf"],
        ];
        let external_to_drain = if five {
            physical(geometry.parallel(model, ["rbdbx0", "rbdby0"], shared_slopes)?)?
        } else {
            Bsim4NativeBodyBranch::artificial(gbmin)
        };
        let external_to_source = if five {
            physical(geometry.parallel(model, ["rbsbx0", "rbsby0"], shared_slopes)?)?
        } else {
            Bsim4NativeBodyBranch::artificial(gbmin)
        };
        Ok(Some(Self {
            external_to_prime,
            external_to_drain,
            external_to_source,
            prime_to_drain,
            prime_to_source,
        }))
    }
}
