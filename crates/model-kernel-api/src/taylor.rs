//! Physical Taylor coefficients in normalized local time. No integration,
//! history or numerical trial limiting crosses this interface.
use crate::{
    Artifact, Capability, EquationKind, Error, Kernel, Point, Prepared, Result, allocate,
    layout::OutputShape,
};

pub mod arithmetic;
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
    pub(super) fn validate(self, output: OutputShape, charge: Capability) -> Result<()> {
        if let Self::Computed { max_order } = self {
            if charge == Capability::Unavailable {
                return Err(Error::Schema("Taylor storage unavailable"));
            }
            Shape::new(output, max_order)?;
        }
        Ok(())
    }
}

#[derive(Clone, Copy, Debug)]
struct Shape {
    output: OutputShape,
    rows: usize,
    conductance: usize,
    capacitance: usize,
}

fn input_rows(width: usize, order: usize) -> Result<usize> {
    if width == 0 || order > MAX_ORDER {
        return Err(Error::Shape("Taylor width or order"));
    }
    let rows = width
        .checked_mul(order + 1)
        .ok_or(Error::Shape("Taylor vector size"))?;
    if rows > MAX_SCALARS {
        return Err(Error::Shape("Taylor input scalar limit"));
    }
    Ok(rows)
}

impl Shape {
    fn new(output: OutputShape, order: usize) -> Result<Self> {
        let rows = input_rows(output.width, order)?;
        let count = |entries: usize| {
            entries
                .checked_mul(order + 1)
                .ok_or(Error::Shape("Taylor matrix size"))
        };
        let conductance = count(output.conductance)?;
        let capacitance = count(output.capacitance)?;
        let scalars = rows
            .checked_mul(3)
            .and_then(|n| n.checked_add(conductance))
            .and_then(|n| n.checked_add(capacitance))
            .ok_or(Error::Shape("Taylor buffer size"))?;
        if scalars > MAX_SCALARS {
            return Err(Error::Shape("Taylor buffer scalar limit"));
        }
        Ok(Self {
            output,
            rows,
            conductance,
            capacitance,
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
        let rows = input_rows(width, self.order)?;
        if self.coefficients.len() != rows || index >= width {
            return Err(Error::Shape("Taylor input coordinates"));
        }
        arithmetic::Series::from_coefficients(
            self.coefficients.iter().skip(index).step_by(width).copied(),
        )
    }
}

/// Coefficient-major residuals and row-major Jacobian matrices at each degree.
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
            || self.conductance.len() != shape.conductance
            || self.capacitance.len() != shape.capacitance
        {
            return Err(Error::Shape("Taylor output dimensions"));
        }
        Ok(())
    }

    fn point(&mut self, shape: Shape, degree: usize) -> Point<'_> {
        let slice = |entries: usize| degree * entries..(degree + 1) * entries;
        Point {
            current: &mut self.current[slice(shape.output.width)],
            charge: &mut self.charge[slice(shape.output.width)],
            conductance: &mut self.conductance[slice(shape.output.conductance)],
            capacitance: &mut self.capacitance[slice(shape.output.capacitance)],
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
    pub fn new(output: OutputShape, order: usize) -> Result<Self> {
        let shape = Shape::new(output, order)?;
        Ok(Self {
            current: allocate(shape.rows)?,
            charge: allocate(shape.rows)?,
            conductance: allocate(shape.conductance)?,
            capacitance: allocate(shape.capacitance)?,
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
        self.evaluate_taylor_data(&instance.data, input, out)
    }

    pub(super) fn evaluate_taylor_data(
        &self,
        data: &K::Prepared,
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
        let shape = Shape::new(self.layout().shape(), input.order)?;
        if input.coefficients.len() != shape.rows {
            return Err(Error::Shape("Taylor input dimensions"));
        }
        if input.coefficients.iter().any(|v| !v.is_finite())
            || descriptor
                .equations
                .iter()
                .zip(input.coefficients)
                .any(|(eq, value)| eq.kind == EquationKind::Thermal && *value <= 0.)
        {
            return Err(Error::Domain("invalid physical Taylor germ".into()));
        }
        out.check(shape)?;
        for degree in 0..=input.order {
            out.point(shape, degree).reset(descriptor.charge);
        }
        let result = self
            .kernel
            .evaluate_taylor(data, input, out)
            .and_then(|()| {
                out.guards.validate(input.order)?;
                for degree in 0..=input.order {
                    out.point(shape, degree).validate(self.layout())?;
                }
                Ok(())
            });
        if result.is_err() {
            out.guards.reset();
        }
        result
    }
}
