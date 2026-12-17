use topolab_tda::alpha::alpha_persistence;
use topolab_tda::chromatic_alpha::{chromatic_alpha_complex, chromatic_subcomplex_indices};
use topolab_tda::persistence::complex_persistence;
use topolab_tda::Pair;

fn cloud(n: usize, dim: usize, grid: bool) -> Vec<f64> {
    let mut seed = 237u64;
    let width: usize = if dim == 2 { 20 } else { 6 };
    (0..n)
        .flat_map(|i| (0..dim).map(move |j| (i, j)))
        .map(|(i, j)| {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            if grid {
                ((i / width.pow(j as u32)) % width) as f64
            } else {
                (seed >> 11) as f64 / (1u64 << 53) as f64
            }
        })
        .collect()
}

fn close(a: f64, b: f64) -> bool {
    a == b || (a.is_finite() && b.is_finite() && (a - b).abs() <= 2e-13 * a.abs().max(b.abs()))
}

fn compare(actual: Vec<Pair>, mut expected: Vec<Pair>) {
    // Different binary64 evaluations of an exact tie can straddle the diagonal.
    let off_diagonal = |p: &Pair| p.death - p.birth > 32. * f64::EPSILON * p.birth;
    expected.retain(off_diagonal);
    for p in actual.iter().filter(|p| off_diagonal(p)) {
        let at = expected
            .iter()
            .position(|q| q.dim == p.dim && close(q.birth, p.birth) && close(q.death, p.death))
            .unwrap_or_else(|| panic!("unmatched chromatic interval {p:?}"));
        expected.swap_remove(at);
    }
    assert!(
        expected.is_empty(),
        "unmatched ordinary intervals: {expected:?}"
    );
}

#[test]
fn every_colour_subset_has_the_ordinary_alpha_diagram() {
    for (dim, n) in [(2, 400), (3, 150)] {
        for grid in [false, true] {
            let points = cloud(n, dim, grid);
            for count in 1..=6 - dim {
                let colors: Vec<_> = (0..n).map(|i| (i % count) as u32).collect();
                let full =
                    chromatic_alpha_complex(&points, dim, &colors, f64::INFINITY, None).unwrap();
                assert!(chromatic_subcomplex_indices(&full, &colors, &[])
                    .unwrap()
                    .is_empty());
                for mask in 1..1 << count {
                    let subset: Vec<_> =
                        (0..count as u32).filter(|c| mask & (1 << c) != 0).collect();
                    let ordinary: Vec<_> = points
                        .chunks_exact(dim)
                        .zip(&colors)
                        .filter(|(_, c)| subset.contains(c))
                        .flat_map(|(p, _)| [p[0], p[1], p.get(2).copied().unwrap_or(0.), 0.])
                        .collect();
                    let (expected, _) =
                        alpha_persistence(&ordinary, f64::INFINITY, None, 2).unwrap();
                    let mut vertices = Vec::new();
                    let mut offsets = vec![0];
                    let mut values = Vec::new();
                    for i in chromatic_subcomplex_indices(&full, &colors, &subset).unwrap() {
                        let i = i as usize;
                        vertices.extend_from_slice(
                            &full.vertices[full.offsets[i] as usize..full.offsets[i + 1] as usize],
                        );
                        offsets.push(vertices.len() as u32);
                        values.push(full.values[i]);
                    }
                    compare(
                        complex_persistence(&vertices, &offsets, &values, 2).unwrap(),
                        expected,
                    );
                }
            }
        }
    }
}

#[test]
fn extreme_scales_preserve_simplices_within_the_time_bound() {
    use std::time::{Duration, Instant};
    let points = cloud(240, 3, false);
    let colors: Vec<_> = (0..240).map(|i| i % 3).collect();
    let run = |factor| {
        let coords = points.iter().map(|p| p * factor).collect::<Vec<_>>();
        let start = Instant::now();
        let k = chromatic_alpha_complex(&coords, 3, &colors, f64::INFINITY, None).unwrap();
        let elapsed = start.elapsed();
        let mut cells: Vec<_> = k
            .offsets
            .windows(2)
            .map(|w| k.vertices[w[0] as usize..w[1] as usize].to_vec())
            .collect();
        cells.sort_unstable();
        (cells, elapsed)
    };
    let (cells, base) = run(1.);
    for factor in [1e-150, 1e-40, 1e40, 1e100] {
        let (scaled, elapsed) = run(factor);
        assert_eq!(cells, scaled);
        assert!(
            elapsed < 8 * base + Duration::from_secs(2),
            "{factor}: {elapsed:?}, unit scale {base:?}"
        );
    }
}

#[test]
fn scaling_restores_squared_radii_and_inclusive_cutoffs() {
    for unit in [-498, 332] {
        let x = 2f64.powi(unit);
        let coords = [0., 0., 2. * x, 0., 0., 2. * x];
        let build = |cutoff| chromatic_alpha_complex(&coords, 2, &[0, 1, 2], cutoff, None).unwrap();
        let r = x * x;
        assert_eq!(
            build(f64::INFINITY).values,
            [0., 0., 0., r, r, 2. * r, 2. * r]
        );
        assert_eq!(build(r).values, [0., 0., 0., r, r]);
        assert_eq!(build(f64::from_bits(r.to_bits() - 1)).values, [0.; 3]);
    }
}
