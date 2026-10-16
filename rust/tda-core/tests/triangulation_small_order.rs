#[path = "support/small_inputs.rs"]
mod small_inputs;

/// Recorded on bd46b276 before small-input optimizations. No canonicalization:
/// changing tetrahedron order, flags, simplex order or a value bit must fail.
#[test]
fn small_outputs_are_unchanged() {
    assert_eq!(
        small_inputs::snapshot(),
        include_str!("fixtures/triangulation/small_order.txt")
    );
}
