//! Check the public decomposition independently of the simplicial builder.
use topolab_tda::persistence::FilteredCells;
use topolab_tda::vineyard::{Decomposition, Role};
use topolab_tda::Error;

struct Cells<'a>(&'a [(u32, &'a [u32])]);
impl FilteredCells for Cells<'_> {
    fn num_cells(&self) -> u32 {
        self.0.len() as u32
    }
    fn dimension(&self, k: u32) -> u32 {
        self.0[k as usize].0
    }
    fn value(&self, k: u32) -> f64 {
        k as f64
    }
    fn facets<'a>(&'a self, k: u32, _: &'a mut Vec<u32>) -> &'a [u32] {
        self.0[k as usize].1
    }
    fn is_cell_complex(&self) -> bool {
        true
    }
}

#[test]
fn the_essential_triangle_and_self_loop_survive_edge_exchanges() {
    let graph = Cells(&[
        (0, &[]),
        (0, &[]),
        (0, &[]),
        (1, &[0, 2]),
        (1, &[1, 2]),
        (1, &[0, 1]),
        (1, &[0, 0]),
    ]);
    for p in [2, 3, 5] {
        let mut d = Decomposition::new(&graph, p).unwrap();
        assert_eq!(d.coeff(), p as u32);
        assert_eq!(d.boundary(6), &[]);
        assert_eq!(d.boundary(3), &[0, 2]);
        if p == 2 {
            assert_eq!(d.boundary_coefs(3), None);
            assert_eq!(d.r_coefs(3), None);
        } else {
            assert_eq!(d.boundary_coefs(3).unwrap(), &[1, p as u32 - 1]);
            assert_eq!(d.r_coefs(3), d.boundary_coefs(3));
        }
        let original = d.order();
        for step in [None, Some(4), Some(3), Some(4), Some(4), Some(3), Some(4)] {
            if let Some(i) = step {
                let mut checked = d.clone();
                assert_eq!(d.transpose_valid(i), checked.transpose(i).unwrap());
                assert_eq!(d.order(), checked.order());
            }
            d.validate().unwrap();
            for i in 0..d.num_cells() {
                assert_eq!(d.position(d.cell_at(i)), i);
            }
            let creator = d.cell_at(5);
            assert_eq!(d.role(creator), Role::Creator { death: None });
            let (offsets, edges, coeffs) = d
                .extract_cycles(&[(creator, u32::MAX), (6, u32::MAX)])
                .unwrap();
            assert_eq!(offsets, [0, 3, 4]);
            assert_eq!(edges, [3, 4, 5, 6]);
            let mut boundary = [0_i32; 3];
            for (&edge, &c) in edges[..3].iter().zip(&coeffs) {
                let vertices = graph.0[edge as usize].1;
                boundary[vertices[0] as usize] += c;
                boundary[vertices[1] as usize] -= c;
                assert_ne!(c.rem_euclid(p), 0);
            }
            assert_eq!(boundary.map(|x| x.rem_euclid(p)), [0; 3]);
            assert_eq!(coeffs[3], 1);
        }
        assert_eq!(d.order(), original);
        for i in [2, 6] {
            assert!(matches!(d.transpose(i), Err(Error::InvalidInput(_))));
            assert_eq!(d.order(), original);
        }
    }
}

#[test]
fn malformed_user_boundaries_are_rejected_over_both_fields() {
    type BadBoundary = (&'static [(u32, &'static [u32])], &'static str);
    let cases: &[BadBoundary] = &[
        (&[(1, &[])], "lists 0 facets"),
        (&[(0, &[]), (1, &[0, 1])], "does not precede"),
        (&[(0, &[]), (2, &[0])], "dimension 0"),
        (&[(0, &[]), (1, &[0, 0]), (2, &[1, 1])], "more than once"),
    ];
    for p in [2, 3] {
        for &(cells, reason) in cases {
            let err = Decomposition::new(&Cells(cells), p).unwrap_err();
            assert!(
                matches!(err,Error::InvalidInput(ref s) if s.contains(reason)),
                "{err:?}"
            );
        }
    }
}
