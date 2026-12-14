//! Exercise the fallible native stages used by the bindings. A failure
//! must preserve both the JavaScript error class and the core diagnostic.
#[path = "../../tda-core/tests/support/allocation.rs"]
mod allocation;
use allocation::REQUEST;
use tda_wasm::api::{self, Failure, Out, Prepared};

fn refused<T>(bytes: usize, align: usize, run: impl FnOnce() -> Out<T>) -> Failure {
    REQUEST.set((bytes, align, 1));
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
