//! Physical Taylor coefficients in normalized local time. No integration,
//! history or numerical trial limiting crosses this interface.
use crate::{
    Artifact, Capability, Descriptor, EquationOutput, Error, Kernel, Prepared, Result, allocate,
};

pub mod arithmetic;
pub mod coefficients;
mod guards;
pub use guards::{Guard, GuardPredicate, GuardRecorder, GuardTrace};

/// Maximum degree of a normalized local germ.
pub const MAX_ORDER: usize = 64;
/// Bound the total number of input/output scalars before allocation.
pub const MAX_SCALARS: usize = 1 << 20;

/// The exact Taylor capability is part of the immutable descriptor.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum TaylorCapability {
    Unavailable,
    Computed { max_order: usize },
}

impl TaylorCapability {
    pub(super) fn validate(self, descriptor: &Descriptor, charge: Capability) -> Result<()> {
        if let Self::Computed { max_order } = self {
            if charge == Capability::Unavailable {
                return Err(Error::Schema("Taylor storage unavailable"));
            }
            Shape::new(descriptor, max_order)?;
        }
        Ok(())
    }
}

#[derive(Clone, Copy, Debug)]
struct Shape {
    width: usize,
    g_slots: usize,
    c_slots: usize,
    rows: usize,
    g_entries: usize,
    c_entries: usize,
}

fn vector_count(width: usize, order: usize) -> Result<usize> {
    if width == 0 || order > MAX_ORDER {
        return Err(Error::Shape("Taylor width or order"));
    }
    let rows = width
        .checked_mul(order + 1)
        .ok_or(Error::Shape("Taylor vector size"))?;
    if rows > MAX_SCALARS {
        return Err(Error::Shape("Taylor buffer scalar limit"));
    }
    Ok(rows)
}

impl Shape {
    fn new(descriptor: &Descriptor, order: usize) -> Result<Self> {
        let width = descriptor.equations.len();
        if descriptor.residual.conductance().width() != width
            || descriptor.residual.capacitance().width() != width
        {
            return Err(Error::Shape("Taylor derivative layout"));
        }
        let rows = vector_count(width, order)?;
        let g_slots = descriptor.residual.conductance().slots();
        let c_slots = descriptor.residual.capacitance().slots();
        let entries = |slots: usize| {
            slots
                .checked_mul(order + 1)
                .ok_or(Error::Shape("Taylor matrix size"))
        };
        let g_entries = entries(g_slots)?;
        let c_entries = entries(c_slots)?;
        let scalars = rows
            .checked_mul(3)
            .and_then(|n| n.checked_add(g_entries))
            .and_then(|n| n.checked_add(c_entries))
            .ok_or(Error::Shape("Taylor buffer size"))?;
        if scalars > MAX_SCALARS {
            return Err(Error::Shape("Taylor buffer scalar limit"));
        }
        Ok(Self {
            width,
            g_slots,
            c_slots,
            rows,
            g_entries,
            c_entries,
        })
    }
}

/// Borrowed normalized state germ, coefficient-major then coordinate order.
///
/// Coefficient k is the k-th time derivative times scale^k / k!.
/// At a join use the right-hand germ, with the exact coefficient-zero point.
#[derive(Clone, Copy, Debug)]
pub struct TaylorInput<'a> {
    pub order: usize,
    pub coefficients: &'a [f64],
}

impl TaylorInput<'_> {
    /// Extract one physical coordinate, without allocating.
    ///
    /// # Errors
    /// Mismatched dimensions, invalid index, order or coefficient.
    pub fn coordinate(self, width: usize, index: usize) -> Result<arithmetic::Series> {
        let rows = vector_count(width, self.order)?;
        if self.coefficients.len() != rows || index >= width {
            return Err(Error::Shape("Taylor input coordinates"));
        }
        arithmetic::Series::from_coefficients(
            self.coefficients.iter().skip(index).step_by(width).copied(),
        )
    }
}

/// Coefficient-major residuals and declared derivative slots at each degree.
pub struct TaylorPoint<'a> {
    pub current: &'a mut [f64],
    pub conductance: &'a mut [f64],
    pub charge: &'a mut [f64],
    pub capacitance: &'a mut [f64],
    pub guards: &'a mut GuardTrace,
}

impl TaylorPoint<'_> {
    const fn check(&self, shape: Shape) -> Result<()> {
        if self.current.len() != shape.rows
            || self.charge.len() != shape.rows
            || self.conductance.len() != shape.g_entries
            || self.capacitance.len() != shape.c_entries
        {
            return Err(Error::Shape("Taylor output dimensions"));
        }
        Ok(())
    }

    fn point(&mut self, shape: Shape, degree: usize) -> EquationOutput<'_> {
        let row = degree * shape.width;
        let g = degree * shape.g_slots;
        let c = degree * shape.c_slots;
        EquationOutput {
            current: &mut self.current[row..row + shape.width],
            charge: &mut self.charge[row..row + shape.width],
            conductance: &mut self.conductance[g..g + shape.g_slots],
            capacitance: &mut self.capacitance[c..c + shape.c_slots],
        }
    }
}

/// Reusable coefficient arrays allocated by the caller outside evaluation.
#[derive(Debug)]
pub struct TaylorBuffer {
    current: Vec<f64>,
    conductance: Vec<f64>,
    charge: Vec<f64>,
    capacitance: Vec<f64>,
    guards: GuardTrace,
}

impl TaylorBuffer {
    /// # Errors
    /// Invalid dimensions/order, excessive buffer size, or allocation failure.
    pub fn new(descriptor: &Descriptor, order: usize) -> Result<Self> {
        let shape = Shape::new(descriptor, order)?;
        Ok(Self {
            current: allocate(shape.rows)?,
            charge: allocate(shape.rows)?,
            conductance: allocate(shape.g_entries)?,
            capacitance: allocate(shape.c_entries)?,
            guards: GuardTrace::default(),
        })
    }

    pub fn point(&mut self) -> TaylorPoint<'_> {
        TaylorPoint {
            current: &mut self.current,
            conductance: &mut self.conductance,
            charge: &mut self.charge,
            capacitance: &mut self.capacitance,
            guards: &mut self.guards,
        }
    }
}

impl<K: Kernel> Artifact<K> {
    /// Evaluate F, Q and both physical Jacobian series, without mutating the germ.
    ///
    /// # Errors
    /// Foreign instance, unsupported capability/order, shape, domain or conservation failure.
    /// Failed output is not valid for consumption.
    pub fn evaluate_taylor(
        &self,
        instance: &Prepared<K>,
        input: TaylorInput<'_>,
        out: &mut TaylorPoint<'_>,
    ) -> Result<()> {
        out.guards.reset();
        self.check(instance)?;
        self.evaluate_taylor_data(&instance.data, instance.reference_kelvin, input, out)
    }

    pub(super) fn evaluate_taylor_data(
        &self,
        data: &K::Prepared,
        reference_kelvin: f64,
        input: TaylorInput<'_>,
        out: &mut TaylorPoint<'_>,
    ) -> Result<()> {
        out.guards.reset();
        let descriptor = self.descriptor();
        let TaylorCapability::Computed { max_order } = descriptor.taylor else {
            return Err(Error::Unsupported("physical Taylor evaluation"));
        };
        if input.order > max_order {
            return Err(Error::Unsupported("physical Taylor order"));
        }
        let shape = Shape::new(descriptor, input.order)?;
        if input.coefficients.len() != shape.rows {
            return Err(Error::Shape("Taylor input dimensions"));
        }
        if input.coefficients.iter().any(|v| !v.is_finite()) {
            return Err(Error::Domain("invalid physical Taylor germ".into()));
        }
        self.check_coordinates(
            reference_kelvin,
            &input.coefficients[..descriptor.equations.len()],
        )?;
        out.check(shape)?;
        for degree in 0..=input.order {
            out.point(shape, degree).reset(descriptor.charge);
        }
        let result = self
            .kernel
            .evaluate_taylor(data, input, out)
            .and_then(|()| {
                out.check(shape)?;
                out.guards.validate(input.order)?;
                for degree in 0..=input.order {
                    out.point(shape, degree)
                        .validate(&descriptor.residual, descriptor.charge)?;
                }
                Ok(())
            });
        if result.is_err() {
            out.guards.reset();
        }
        result
    }
}
