//! Run with an optimized build to compare fixed-capacity and borrowed
//! coefficient storage. Setup and output allocation are outside timing.
use model_kernel_api::{
    Error, Result,
    taylor::{
        MAX_ORDER,
        arithmetic::{Scalar, Series},
    },
};
use std::{hint::black_box, time::Instant};

fn measure(
    storage: &str,
    name: &str,
    order: usize,
    iterations: u32,
    mut operation: impl FnMut() -> Result<()>,
) -> Result<()> {
    for _ in 0..100 {
        operation()?;
    }
    let start = Instant::now();
    for _ in 0..iterations {
        operation()?;
    }
    let ns = start.elapsed().as_secs_f64() * 1e9 / f64::from(iterations);
    println!("{storage},{name},{order},{iterations},{ns:.3}");
    Ok(())
}

fn fixed(order: usize, iterations: u32, left: &[f64], right: &[f64]) -> Result<()> {
    let a = Series::from_coefficients(left.iter().copied())?;
    let b = Series::from_coefficients(right.iter().copied())?;
    macro_rules! time {
        ($name:literal,$operation:expr) => {
            measure("fixed", $name, order, iterations, || {
                black_box($operation);
                Ok(())
            })?;
        };
    }
    time!("multiply", black_box(a) * black_box(b));
    time!(
        "scalar_multiply",
        black_box(a) * black_box(Series::constant(2.))
    );
    time!("divide", black_box(a) / black_box(b));
    time!("exp", black_box(a).exp());
    time!("sqrt", black_box(a).sqrt());
    time!("fma", black_box(a).mul_add(black_box(b), black_box(a)));
    time!("tanh", black_box(a).tanh());
    Ok(())
}

// BEGIN BORROWED
fn borrowed(order: usize, iterations: u32, left: &[f64], right: &[f64]) -> Result<()> {
    use model_kernel_api::taylor::coefficients as c;
    let mut output = vec![0.; order + 1];
    let mut slope = vec![0.; order];
    macro_rules! time {
        ($name:literal,$operation:expr) => {
            measure("borrowed", $name, order, iterations, || {
                $operation?;
                black_box(&output);
                Ok(())
            })?;
        };
    }
    time!(
        "multiply",
        c::multiply(black_box(left), black_box(right), &mut output)
    );
    time!(
        "scalar_multiply",
        c::multiply(black_box(left), black_box(&[2.]), &mut output)
    );
    time!(
        "divide",
        c::divide(black_box(left), black_box(right), &mut output)
    );
    time!(
        "exp",
        c::exp_with_value(black_box(left), black_box(left[0]).exp(), &mut output)
    );
    time!("sqrt", c::sqrt(black_box(left), &mut output));
    time!(
        "fma",
        c::mul_add(
            black_box(left),
            black_box(right),
            black_box(left),
            &mut output
        )
    );
    time!("tanh", c::tanh(black_box(left), &mut output, &mut slope));
    Ok(())
}
// END BORROWED

fn main() -> Result<()> {
    let mut args = std::env::args().skip(1);
    let work = args
        .next()
        .map_or(Ok(5_000_000_u32), |s| s.parse::<u32>())
        .map_err(|_| Error::Shape("benchmark work count"))?;
    if work == 0 || args.next().is_some() {
        return Err(Error::Shape("benchmark work count"));
    }
    println!("storage,operation,order,iterations,ns_per_operation");
    for order in [0_u32, 1, 3, 7, 15, 32, 64] {
        let n = usize::try_from(order + 1).map_err(|_| Error::Shape("benchmark order"))?;
        if n > MAX_ORDER + 1 {
            return Err(Error::Shape("benchmark order"));
        }
        let left: Vec<_> = (0_u32..)
            .take(n)
            .map(|k| if k == 0 { 0.8 } else { 0.125 / f64::from(k) })
            .collect();
        let right: Vec<_> = (0_u32..)
            .take(n)
            .map(|k| if k == 0 { 1.2 } else { -0.0625 / f64::from(k) })
            .collect();
        let iterations = (work / (order + 1).pow(2)).max(1_000);
        fixed(n - 1, iterations, &left, &right)?;
        borrowed(n - 1, iterations, &left, &right)?; // BORROWED CALL
    }
    Ok(())
}
