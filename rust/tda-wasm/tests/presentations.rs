use tda_wasm::api::two_parameter::*;

#[test]
fn the_chain_complex_and_both_filtrations_present_the_same_edge() {
    let grades = [0., 0., 0., 1., 2., 1.];
    let b = bifiltration(&[0, 0, 1], &grades, &[0, 0, 0, 2], &[0, 1], 0).unwrap();
    let m = multicritical(
        &[0, 0, 1],
        &[0, 1, 2, 3],
        &grades,
        &[0, 0, 0, 2],
        &[0, 1],
        0,
    )
    .unwrap();
    let f = firep(
        &grades[4..],
        &[0, 2],
        &[0, 1],
        &grades[..4],
        &[0, 0, 0],
        &[],
        0,
    )
    .unwrap();
    assert_eq!(b, m);
    assert_eq!(b, f);
    assert_eq!(b.xs, [0., 2.]);
    assert_eq!(b.ys, [0., 1.]);
    assert_eq!(b.generators, [0, 0, 0, 1]);
    assert_eq!(b.relations, [1, 1]);
    assert_eq!(b.rows, [0, 1]);
    let direct = function_rips_points(&[0., 2.], 1, &[0., 1.], 2., 0).unwrap();
    let matrix = [0., 2., 2., 0.];
    assert_eq!(
        direct,
        function_rips_matrix(&matrix, 2, &[0., 1.], 2., 0).unwrap()
    );
    assert_eq!(
        degree_rips_points(&[0., 2.], 1, 2., 0).unwrap(),
        degree_rips_matrix(&matrix, 2, 2., 0).unwrap()
    );
}

#[test]
fn array_length_errors_name_the_corresponding_input() {
    for (result, why) in [
        (function_rips_matrix(&[0.], 2, &[0., 1.], 2., 0), "2 x 2"),
        (degree_rips_matrix(&[0.], 2, 2., 0), "2 x 2"),
        (bifiltration(&[0], &[1.], &[0, 0], &[], 0), "grades"),
        (
            multicritical(&[0], &[0, 1], &[1.], &[0, 0], &[], 0),
            "grades",
        ),
        (firep(&[1.], &[0], &[], &[], &[0], &[], 0), "high.grades"),
        (firep(&[], &[0], &[], &[1.], &[0], &[], 0), "low.grades"),
    ] {
        let e = result.unwrap_err();
        assert!(e.range && e.message.contains(why), "{e:?}");
    }
    let invalid = |g: &[u32], r: &[u32]| invariants(&[0.], &[0.], g, r, &[0], &[]).err().unwrap();
    assert!(invalid(&[0], &[]).message.contains("generators"));
    assert!(invalid(&[], &[0]).message.contains("relations"));
}
