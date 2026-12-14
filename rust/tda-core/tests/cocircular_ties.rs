//! Public (non-test library) predicate dispatch for cocircular inputs.
use topolab_tda::triangulation::{regular_triangulation_2d, Options2};

#[test]
fn thin_rectangles_keep_the_perturbed_diagonal() {
    // Only the product of coordinate and height differences is too
    // small for binary64 in the second and third rectangles. The first
    // exercises the floating expansion path on the same combinatorics.
    for h in [1., 2f64.powi(-800), 2f64.powi(-950)] {
        for (w, h) in [(1., h), (h, 1.)] {
            let corners = [[0., 0., 0.], [w, 0., 0.], [0., h, 0.], [w, h, 0.]];
            for code in 0..24 {
                let mut ids = [0, 1, 2, 3];
                let mut rank = code;
                for i in (1..4).rev() {
                    ids.swap(i, rank % (i + 1));
                    rank /= i + 1;
                }
                let coords = ids.map(|i| corners[i]).concat();
                for deterministic_order in [false, true] {
                    let t = regular_triangulation_2d(
                        &coords,
                        Options2 {
                            deterministic_order,
                        },
                    )
                    .unwrap();
                    assert_eq!(t.hidden, [false; 4]);
                    assert_eq!(t.tris.len(), 2);
                    let mut degrees = [0; 4];
                    for vertex in t.tris.iter().flatten() {
                        degrees[ids[*vertex as usize]] += 1;
                    }
                    // Raising the lexicographically greatest corner excludes
                    // it from the diagonal. Lowering the first Morton corner
                    // includes the origin in the diagonal.
                    assert_eq!(
                        degrees,
                        if deterministic_order {
                            [2, 1, 1, 2]
                        } else {
                            [1, 2, 2, 1]
                        }
                    );
                }
            }
        }
    }
}
