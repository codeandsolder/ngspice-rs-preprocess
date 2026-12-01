use model_kernel_api::derivative::Pattern;

pub fn dense(pattern: &Pattern, values: &[f64]) -> Vec<f64> {
    let n = pattern.width();
    assert_eq!(values.len(), pattern.slots());
    let mut result = vec![0.; n * n];
    for ((row, col), &value) in pattern.coordinates().zip(values) {
        result[row * n + col] = value;
    }
    result
}
