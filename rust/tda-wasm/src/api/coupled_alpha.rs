//! Shared native-Python and WebAssembly entry for chromatic constructions.
use super::{status, Failure, Out, Simplices};
use tda_core::chromatic_alpha::chromatic_alpha_complex;

/// Construct the requested skeleton in dimension two or three.
pub fn chromatic_alpha(
    coords: &[f64],
    dimension: u32,
    colors: &[f64],
    cutoff: f64,
    cap: i32,
) -> Out<Simplices> {
    let colors: Vec<u32> = colors
        .iter()
        .map(|&c| {
            if c != f64::from(c as u32) {
                Err(Failure::range("colours must be unsigned 32-bit integers"))
            } else {
                Ok(c as u32)
            }
        })
        .collect::<Result<_, _>>()?;
    let cap = usize::try_from(cap).map_err(|_| Failure::range("negative simplex dimension"))?;
    chromatic_alpha_complex(coords, dimension as usize, &colors, cutoff, Some(cap))
        .map(Simplices::of_flat)
        .map_err(status)
}
