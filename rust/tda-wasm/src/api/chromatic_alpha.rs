//! Shared native-Python and WebAssembly entry for chromatic constructions.
use super::{too_large, Failure, Out, Simplices};
use tda_core::alpha::FlatSimplices;
use tda_core::chromatic_alpha::{chromatic_alpha_complex, coupled_alpha_survivors_and_all_points};

/// Construct the requested skeleton in dimension two or three.
pub fn chromatic_alpha(
    coords: &[f64],
    dimension: u32,
    colors: &[f64],
    cutoff: f64,
    cap: i32,
    survivors_and_all_points: bool,
) -> Out<Simplices> {
    chromatic_alpha_flat(
        coords,
        dimension,
        colors,
        cutoff,
        cap,
        survivors_and_all_points,
    )
    .map(Simplices::of_flat)
}

/// The owned CSR lanes for callers that can transfer the native vectors.
pub fn chromatic_alpha_flat(
    coords: &[f64],
    dimension: u32,
    colors: &[f64],
    cutoff: f64,
    cap: i32,
    survivors_and_all_points: bool,
) -> Out<FlatSimplices> {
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
    let build = if survivors_and_all_points {
        coupled_alpha_survivors_and_all_points
    } else {
        chromatic_alpha_complex
    };
    build(coords, dimension as usize, &colors, cutoff, Some(cap)).map_err(|e| {
        e.map_message(
            |message| Failure::range(format!("chromatic_alpha_complex: {message}")),
            too_large,
        )
    })
}
