//! Expand structural values only at the independent dense test oracle boundary.
use model_kernel_api::derivative::Pattern;

pub fn dense(pattern: &Pattern, values: &[f64]) -> Vec<f64> {
    let width = pattern.width();
    assert_eq!(values.len(), pattern.slots());
    let mut result = vec![0.; width * width];
    for ((row, column), &value) in pattern.coordinates().zip(values) {
        result[row * width + column] = value;
    }
    result
}

pub fn coefficients(pattern: &Pattern, values: &[f64], order: usize) -> Vec<f64> {
    let slots = pattern.slots();
    assert_eq!(values.len(), slots * (order + 1));
    (0..=order)
        .flat_map(|degree| dense(pattern, &values[degree * slots..(degree + 1) * slots]))
        .collect()
}
