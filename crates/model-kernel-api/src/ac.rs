//! Optional frequency-domain constitutive law, separate from time storage.
//!
//! A dispersive model may have an exact small-signal response which is not
//! its ordinary G+jωC. Analysis selection is owned by the consumer.

use super::{Artifact, Capability, Error, Kernel, Prepared, Result, residual::Layout};

/// Borrowed complex admittance matrices in the declared AC slot order.
pub struct AcPoint<'a> {
    pub real: &'a mut [f64],
    pub imaginary: &'a mut [f64],
}

impl AcPoint<'_> {
    const fn check_shape(&self, entries: usize) -> Result<()> {
        if self.real.len() != entries || self.imaginary.len() != entries {
            return Err(Error::Shape("AC point dimensions"));
        }
        Ok(())
    }

    fn validate(&self, layout: &Layout) -> Result<()> {
        for matrix in [&*self.real, &*self.imaginary] {
            if !matrix.iter().all(|v| v.is_finite()) {
                return Err(Error::Domain("incomplete AC admittance".into()));
            }
            if !layout.balanced_admittance(matrix) {
                return Err(Error::Conservation);
            }
        }
        Ok(())
    }
}

/// Family-specific frequency-domain response at an equilibrium bias.
pub trait AcKernel: Kernel {
    /// Whether the prepared artifact supplies a frequency-domain law.
    fn ac_capability(&self) -> Capability;

    /// Fill the entire complex admittance, including hidden coordinates.
    /// # Errors
    /// Unsupported analysis, invalid equilibrium or nonfinite response.
    fn evaluate_ac(
        &self,
        prepared: &Self::Prepared,
        coordinates: &[f64],
        omega: f64,
        out: &mut AcPoint<'_>,
    ) -> Result<()>;
}

impl<K: AcKernel> Artifact<K> {
    /// Frequency-domain admission, independently of time-domain storage.
    #[must_use = "AC admission depends on this capability"]
    pub fn ac_capability(&self) -> Capability {
        self.kernel.ac_capability()
    }

    /// Evaluate complex small-signal admittance at an equilibrium bias with
    /// angular frequency in rad/s. Validates identity, shape and conservation.
    /// # Errors
    /// Foreign artifact, unsupported analysis, invalid inputs or output.
    pub fn evaluate_ac(
        &self,
        prepared: &Prepared<K>,
        coordinates: &[f64],
        omega: f64,
        out: &mut AcPoint<'_>,
    ) -> Result<()> {
        self.check(prepared)?;
        self.evaluate_ac_data(
            &prepared.data,
            prepared.reference_kelvin,
            coordinates,
            omega,
            out,
        )
    }

    pub(super) fn evaluate_ac_data(
        &self,
        data: &K::Prepared,
        reference_kelvin: f64,
        coordinates: &[f64],
        omega: f64,
        out: &mut AcPoint<'_>,
    ) -> Result<()> {
        self.check_coordinates(reference_kelvin, coordinates)?;
        let capability = self.ac_capability();
        if capability == Capability::Unavailable {
            return Err(Error::Unsupported("frequency-domain admittance"));
        }
        if !omega.is_finite() || omega < 0. {
            return Err(Error::Domain("invalid angular frequency".into()));
        }
        let entries = self
            .descriptor
            .residual
            .admittance()
            .ok_or(Error::Schema("missing explicit AC pattern"))?
            .slots();
        out.check_shape(entries)?;
        if capability == Capability::Zero {
            out.real.fill(0.);
            out.imaginary.fill(0.);
        } else {
            out.real.fill(f64::NAN);
            out.imaginary.fill(f64::NAN);
            self.kernel.evaluate_ac(data, coordinates, omega, out)?;
        }
        out.check_shape(entries)?;
        out.validate(&self.descriptor.residual)
    }
}
