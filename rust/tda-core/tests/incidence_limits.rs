//! Exercise both overflow paths without allocating a four-billion-entry
//! complex. A cellular view can share an identical boundary across cells.
use topolab_tda::{
    persistence::{persistence_diagram_cohomology, FilteredCells},
    Error,
};

const SIDE: u32 = 1 << 16;
struct RepeatedBoundary(Vec<u32>);
impl FilteredCells for RepeatedBoundary {
    fn num_cells(&self) -> u32 {
        2 * SIDE + 2
    }
    fn dimension(&self, k: u32) -> u32 {
        if k < 2 {
            0
        } else if k < SIDE + 2 {
            1
        } else {
            2
        }
    }
    fn value(&self, k: u32) -> f64 {
        self.dimension(k) as f64
    }
    fn facets<'a>(&'a self, k: u32, _: &'a mut Vec<u32>) -> &'a [u32] {
        if k < 2 {
            &[]
        } else if k < SIDE + 2 {
            &[0, 1]
        } else {
            &self.0
        }
    }
    fn is_cell_complex(&self) -> bool {
        true
    }
}

#[test]
fn a_single_degree_and_the_sum_of_degrees_are_checked_before_storage() {
    // 2^16 two-cells on 2^16 edges. Distinct edges overflow the
    // cumulative offset. Repeating edge 2 overflows its own degree
    // before the duplicate check, which follows the incidence pass.
    for boundary in [(2..SIDE + 2).collect(), vec![2; SIDE as usize]] {
        let cx = RepeatedBoundary(boundary);
        assert_eq!(cx.value(SIDE + 2), 2.);
        assert_eq!(
            persistence_diagram_cohomology(&cx, 2).unwrap_err(),
            Error::TooLarge("the complex has more than 4294967295 facet incidences".into())
        );
    }
}

#[test]
fn degree_rips_rejects_the_full_graph_before_allocating_grades() {
    use topolab_tda::{complex::Complex, two_parameter::degree_rips};
    // n + n(n-1)/2 cells, each with n grades, is just above 2^32.
    let pts = [0.; 2048];
    let mut c = Complex::flag_from_points(&pts, 1, 0., 1).unwrap();
    assert_eq!(c.len(), 2_098_176);
    assert_eq!(
        degree_rips(&mut c).unwrap_err(),
        Error::TooLarge("degree-Rips: 2^32 grades or more; use fewer points or a threshold".into())
    );
}
