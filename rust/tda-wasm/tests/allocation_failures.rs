//! Exercise the fallible native stages used by the bindings. A failure
//! must preserve both the JavaScript error class and the core diagnostic.
#[path = "../../tda-core/tests/support/allocation.rs"]
mod allocation;
use allocation::REQUEST;
use tda_wasm::api::{self, Failure, Out, Prepared};

fn refused<T>(bytes: usize, align: usize, run: impl FnOnce() -> Out<T>) -> Failure {
    refused_at(bytes, align, 1, run)
}

fn refused_at<T>(bytes: usize, align: usize, nth: usize, run: impl FnOnce() -> Out<T>) -> Failure {
    REQUEST.set((bytes, align, nth));
    let result = run();
    let (_, _, left) = REQUEST.replace((0, 0, 0));
    assert_eq!(left, 0);
    result.err().expect("the binding lost the core refusal")
}

#[test]
fn simplex_dimensions_are_fallible_even_after_input_validation() {
    // A 13-byte buffer of u8 dimensions is the first layout of that
    // size, after the 13 vertices have been validated and sorted.
    let vertices: Vec<_> = (0..13).collect();
    let offsets: Vec<_> = (0..=13).collect();
    let f = [0.; 13];
    let prepared = || Prepared::new(&vertices, &offsets, &f);
    let persistence = || api::persistence(&vertices, &offsets, &f, 2);
    let pts: Vec<f64> = (0..13).map(f64::from).collect();
    let flag = || api::rips_complex(&pts, 1, 0., 1);
    let vines = || api::vineyard(&vertices, &offsets, &f, 1, 0., 2, &[], false, &[], false);
    let expected = Failure::range("input too large: out of memory allocating 13 elements");
    assert_eq!(refused(13, 1, prepared), expected);
    assert_eq!(refused(13, 1, persistence), expected);
    assert_eq!(refused(13, 1, flag), expected);
    assert_eq!(refused(13, 1, vines), expected);
    assert_eq!(flag().unwrap().len(), 13);
    assert_eq!(
        prepared().unwrap().persistence(2).unwrap(),
        persistence().unwrap()
    );
    assert_eq!(persistence().unwrap().len(), 39);
    assert!(vines().is_ok());
}

#[test]
fn empty_box_output_still_reserves_the_ten_statistics() {
    // Nonempty outputs already include this capacity in the core.
    let boxes = || api::boxes::box_complex(&[], 2, 0.5, 0.5, 3, 1, true);
    assert_eq!(refused(80,8,boxes),Failure::range("input too large: box_filtration: the boxes of 0 points at 1 steps do not fit in memory; use a larger stepSize or a smaller maxSteps"));
    let (simplices, extras) = boxes().unwrap();
    assert_eq!(simplices.len(), 0);
    let extents = extras.box_extents.unwrap();
    assert!(extents.is_empty());
    assert!(extents.capacity() >= 10);
}

#[test]
fn pair_output_propagates_all_three_storage_failures() {
    let ids: Vec<_> = (0..12).chain([170]).collect();
    let offsets: Vec<_> = (0..=13).collect();
    for p in [2, 3] {
        let pairs = || api::pairs::persistent_pairs(&ids, &offsets, &[0.; 13], p);
        for (size, align, nth, len) in [(171 * 4, 4, 1, 171), (13, 1, 1, 13), (13, 1, 2, 13)] {
            assert_eq!(
                refused_at(size, align, nth, pairs),
                Failure::range(format!(
                    "input too large: out of memory allocating {len} elements"
                ))
            );
        }
        assert_eq!(pairs().unwrap().pairs, [0., 0., f64::INFINITY].repeat(13));
    }
}

#[test]
fn builder_outputs_propagate_allocation_failures() {
    // Thirteen distinct boxes at step zero, with no positive-dimensional cells.
    let points: Vec<f64> = (0..13).flat_map(|i| [f64::from(i) * 10., 0.]).collect();
    let boxes = || api::boxes::box_complex(&points, 2, 0.5, 0.5, 1, 0, false);
    let fused = || api::boxes::box_pipeline(&points, 2, 0.5, 0.5, 1, 0, false, 2, true);
    let msg = Failure::range("input too large: out of memory allocating 13 elements");
    assert_eq!(boxes().unwrap().0.len(), 13);
    assert_eq!(refused(13, 1, boxes), msg);
    assert_eq!(refused(13, 1, fused), msg);
    assert_eq!(fused().unwrap().1.simplices.unwrap(), boxes().unwrap().0);
}

#[test]
fn mosaic_coordinates_can_outlive_a_failed_simplex_conversion() {
    let sites = [0., 0., 0., 1., 0., 0., 0., 1., 0., 0., 0., 1., 1., 1., 1.1];
    let run = || api::kfold::kfold_complex(&sites, 2, 0., 3);
    let (s, extras) = run().unwrap();
    assert_eq!(extras.mosaic_width, 2);
    assert_eq!(
        extras.mosaic_vertices.len(),
        2 * extras.mosaic_count as usize
    );
    let n = s.len();
    assert_eq!(
        refused(n, 1, run),
        Failure::range(format!(
            "input too large: out of memory allocating {n} elements"
        ))
    );
    assert_eq!(run().unwrap(), (s, extras));
}
