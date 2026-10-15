//! musl's `exp`, `log`, `pow` and `hypot` (placeholder: the platform's, until
//! the port lands).

#![forbid(unsafe_code)]

/// `e^x`.
pub fn exp(x: f64) -> f64 {
    x.exp()
}

/// The natural logarithm.
pub fn log(x: f64) -> f64 {
    x.ln()
}

/// `x^y`.
pub fn pow(x: f64, y: f64) -> f64 {
    x.powf(y)
}

/// `sqrt(x² + y²)`.
pub fn hypot(x: f64, y: f64) -> f64 {
    x.hypot(y)
}
