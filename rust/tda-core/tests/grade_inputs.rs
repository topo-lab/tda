//! Check the two coordinate inequalities and boundary indices separately.
use topolab_tda::two_parameter::{
    function_rips_matrix, function_rips_points, minimal_presentation, Bifiltration, Firep,
    GradedMatrix, MulticriticalBifiltration,
};
use topolab_tda::Error;

fn invalid<T: std::fmt::Debug>(r: Result<T, Error>, why: &str) {
    let err = r.unwrap_err();
    assert!(
        matches!(&err,Error::InvalidInput(msg) if msg.contains(why)),
        "{err:?} should report {why}"
    );
}

#[test]
fn facet_dimension_comparison_handles_the_largest_byte() {
    invalid(
        Bifiltration::new(vec![255, 1], vec![[0., 0.]; 2], vec![0, 0, 1], vec![0]),
        "not a cell of dimension 0",
    );
    invalid(
        MulticriticalBifiltration::new(
            vec![255, 1],
            vec![0, 1, 2],
            vec![[0., 0.]; 2],
            vec![0, 0, 1],
            vec![0],
        ),
        "not a cell of dimension 0",
    );
}

#[test]
fn each_facet_must_be_present_below_every_grade() {
    let pair = vec![[0., 0.]; 2];
    for (dims, offsets, facets, why) in [
        (vec![0, 1], vec![0, 0], vec![], "offsets"),
        (vec![0, 1], vec![0, 1, 0], vec![], "offsets"),
        (vec![0, 1], vec![0, 0, 1], vec![], "offsets"),
        (
            vec![0, 1],
            vec![0, 1, 1],
            vec![0],
            "dimension 0 lists facets",
        ),
        (
            vec![0, 1],
            vec![0, 0, 1],
            vec![2],
            "not a cell of dimension 0",
        ),
        (
            vec![0, 2],
            vec![0, 0, 1],
            vec![0],
            "not a cell of dimension 1",
        ),
        (vec![0, 1], vec![0, 0, 2], vec![0, 0], "more than once"),
    ] {
        invalid(
            Bifiltration::new(dims.clone(), pair.clone(), offsets.clone(), facets.clone()),
            why,
        );
        invalid(
            MulticriticalBifiltration::new(dims, vec![0, 1, 2], pair.clone(), offsets, facets),
            why,
        );
    }
    for (grade, why, multi) in [
        ([1., 0.], "larger grade", "absent at a grade"),
        ([0., 1.], "larger grade", "absent at a grade"),
        ([0., f64::NEG_INFINITY], "not finite", "not finite"),
        ([f64::NAN, 0.], "not finite", "not finite"),
    ] {
        let grades = vec![grade, [0., 0.]];
        invalid(
            Bifiltration::new(vec![0, 1], grades.clone(), vec![0, 0, 1], vec![0]),
            why,
        );
        invalid(
            MulticriticalBifiltration::new(
                vec![0, 1],
                vec![0, 1, 2],
                grades,
                vec![0, 0, 1],
                vec![0],
            ),
            multi,
        );
    }
    invalid(
        MulticriticalBifiltration::new(vec![0], vec![0, 0], vec![], vec![0, 0], vec![]),
        "cell 0 has no grade",
    );
    let m = MulticriticalBifiltration::new(
        vec![0, 1],
        vec![0, 4, 6],
        vec![[2., 1.], [1., 2.], [2., 1.], [3., 4.], [2., 2.], [1., 4.]],
        vec![0, 0, 1],
        vec![0],
    )
    .unwrap();
    assert!(!m.is_empty());
    assert_eq!(m.grades_of(0), &[[1., 2.], [2., 1.]]);
    assert_eq!(m.facets_of(1), &[0]);
    assert!(Bifiltration::new(vec![], vec![], vec![0], vec![])
        .unwrap()
        .is_empty());
}

#[test]
fn graded_boundaries_check_columns_before_reduction() {
    let empty = GradedMatrix {
        offsets: vec![0],
        ..Default::default()
    };
    assert!(empty.is_empty());
    let mut f = Firep {
        high: empty.clone(),
        low: empty,
        low_rank: 1,
    };
    assert!(minimal_presentation(&f).is_ok());
    f.low_rank = u32::MAX as usize;
    assert!(matches!(minimal_presentation(&f), Err(Error::TooLarge(_))));
    f.low_rank = 1;
    for (offsets, rows, g, why) in [
        (vec![1, 1], vec![0], [0., 1.], "start at 0"),
        (vec![0, 0], vec![0], [0., 1.], "end at the number of rows"),
        (vec![0, 1], vec![0], [0., f64::INFINITY], "not finite"),
        (vec![0, 1], vec![1], [0., 1.], "row 1 is out of range"),
        (
            vec![0, 2],
            vec![0, 0],
            [0., 1.],
            "lists a row more than once",
        ),
    ] {
        f.low = GradedMatrix {
            grades: vec![g],
            offsets,
            rows,
        };
        invalid(minimal_presentation(&f), why);
    }
    f.low = GradedMatrix {
        grades: vec![[0., 1.]],
        offsets: vec![0, 1],
        rows: vec![0],
    };
    f.high = GradedMatrix {
        grades: vec![[1., 0.]],
        offsets: vec![0, 1],
        rows: vec![0],
    };
    invalid(minimal_presentation(&f), "larger grade");
}

#[test]
fn function_rips_uses_the_vertex_maximum_and_diameter() {
    let a = [1., 3.];
    let b = [0., 2., 2., 0.];
    let values = [4., -2.];
    let p = function_rips_points(&a, 1, &values, 2., 1).unwrap();
    assert_eq!(p, function_rips_matrix(&b, 2, &values, 2., 1).unwrap());
    assert_eq!(p.grades(), &[[4., 0.], [-2., 0.], [4., 2.]]);
    invalid(
        function_rips_points(&a, 1, &[4.], 2., 1),
        "1 function values for 2 points",
    );
    invalid(
        function_rips_matrix(&b, 2, &[4.], 2., 1),
        "1 function values for 2 points",
    );
    invalid(
        function_rips_matrix(&b, 2, &[4., f64::NAN], 2., 1),
        "point 1 is not finite",
    );
}
