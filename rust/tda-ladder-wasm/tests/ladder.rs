//! Round trips through the same owned handles as the JavaScript ladder API.
use tda_ladder_wasm::*;

#[test]
fn thinning_a_pair_preserves_one_component_and_merges_the_extra_one() {
    let f = rips_thinning_ladder(&[0., 2.], 1, &[1, 0], &[1., 2.], 1).unwrap();
    assert_eq!(f.n(), 2);
    let (offsets, vertices, lower, upper) = (f.offsets(), f.vertices(), f.lower(), f.upper());
    assert_eq!(offsets, [0, 1, 2, 4]);
    assert_eq!(vertices, [0, 1, 0, 1]);
    assert_eq!(lower, [1, 0, 0]);
    assert_eq!(upper, [1, 1, 2]);
    for p in [2, 3] {
        let approx = interval_approximation(2, &offsets, &vertices, &lower, &upper, 0, p).unwrap();
        let delta = approx.delta();
        let iv = approx.intervals();
        let mut bars: Vec<_> = iv
            .chunks_exact(4)
            .zip(&delta)
            .filter(|(_, m)| **m != 0)
            .collect();
        bars.sort();
        assert_eq!(bars, vec![(&[1, 1, 0, 0][..], &1), (&[1, 2, 1, 2][..], &1)]);
        // The two-row summand contributes once to each row's barcode.
        let mut expected = delta.clone();
        for row in [[0, 0, 1, 2], [1, 2, 0, 0]] {
            expected[iv.chunks_exact(4).position(|x| x == row).unwrap()] += 1;
        }
        assert_eq!(approx.delta_tilde(), expected);
        assert_eq!(
            approx.compressed()[iv.chunks_exact(4).position(|x| x == [1, 1, 0, 0]).unwrap()],
            2
        );
        let exact = decompose_cl4(2, &offsets, &vertices, &lower, &upper, 0, p).unwrap();
        let mult = exact.multiplicities();
        assert_eq!(mult.iter().sum::<u32>(), 2);
        let cat = cln_catalogue(2).unwrap();
        let dims = cat.dimension_vectors();
        let indices = cat.cl4_indices();
        assert_eq!(cat.names().lines().count(), indices.len());
        let mut recovered = [0; 4];
        for (v, &i) in dims.chunks_exact(4).zip(&indices) {
            for j in 0..4 {
                recovered[j] += mult[i as usize] * v[j];
            }
        }
        assert_eq!(recovered, [1, 1, 2, 1]);
    }
}

#[test]
fn catalogue_courses_reproduce_the_ranks_of_the_constant_module() {
    let cat = cl4_catalogue();
    let (o, v, l, u) = (&[0, 1][..], &[0][..], &[1][..], &[1][..]);
    let d = decompose_cl4(4, o, v, l, u, 0, 2).unwrap();
    let position = d.multiplicities().iter().position(|&m| m == 1).unwrap();
    assert_eq!(
        &cat.dimension_vectors()[8 * position..8 * position + 8],
        &[1; 8]
    );
    let short = cln_catalogue(4).unwrap();
    assert_eq!(cat.names(), short.names());
    let labels = cat.course_labels();
    let ids = cat.course_ids();
    assert_eq!(ids.lines().count(), 76);
    assert_eq!(cat.course_remarks().split('\n').count(), 76);
    let ranks = d.course_ranks();
    for (i, pair) in cat.course_offsets().windows(2).enumerate() {
        let course = &labels[2 * pair[0] as usize..2 * pair[1] as usize];
        let rank = course_rank(4, o, v, l, u, course, 0, 2).unwrap();
        assert_eq!(rank, 1, "{}", ids.lines().nth(i).unwrap());
        assert_eq!(ranks[i], rank);
    }
}

#[test]
fn malformed_courses_and_degrees_are_refused_before_reduction() {
    for (labels, degree, message) in [
        (&[1][..], 0, "column, row"),
        (&[1, 3], 0, "neither 1 nor 2"),
        (&[1, 256], 0, "row 256"),
        (&[1, 1], 62, "dimension 62"),
    ] {
        let err =
            api::course_function(1, &[0, 1], &[0], &[1], &[1], labels, degree, 2).unwrap_err();
        assert!(err.to_string().contains(message), "{err}");
    }
    assert!(api::cl4_decompose(5, &[0, 1], &[0], &[1], &[1], 0, 2).is_err());
}
