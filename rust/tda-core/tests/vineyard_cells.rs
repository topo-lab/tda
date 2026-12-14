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

// A filled triangle with an extra two-edge path between its endpoints.
// One loop dies at the triangle and one remains essential. Preserve the
// orientation of every boundary when renumbering cells for a fresh reduction.
#[test]
fn swaps_match_fresh_reductions_and_all_representatives_are_cycles() {
    let base = Cells(&[
        (0, &[]),
        (0, &[]),
        (0, &[]),
        (0, &[]),
        (1, &[0, 1]),
        (1, &[1, 2]),
        (1, &[0, 2]),
        (1, &[0, 3]),
        (1, &[2, 3]),
        (2, &[5, 6, 4]),
    ]);
    for prime in [2, 3, 7] {
        let mut d = Decomposition::new(&base, prime).unwrap();
        let mut order: Vec<_> = (0..10).collect();
        let mut seed = 47u32;
        let mut swaps = 0;
        for _ in 0..512 {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            let i = (seed >> 8) as usize % 9;
            if base.0[order[i + 1] as usize].1.contains(&order[i]) {
                continue;
            }
            let mut checked = d.clone();
            assert_eq!(
                d.transpose_valid(i as u32),
                checked.transpose(i as u32).unwrap()
            );
            order.swap(i, i + 1);
            swaps += 1;
            assert_eq!(d.order(), order);
            d.validate().unwrap();
            let mut pos = [0; 10];
            for (p, &cell) in order.iter().enumerate() {
                pos[cell as usize] = p as u32;
                assert_eq!(d.cell_at(p as u32), cell);
                assert_eq!(d.position(cell), p as u32);
            }
            let facets: Vec<Vec<_>> = order
                .iter()
                .map(|&cell| {
                    base.0[cell as usize]
                        .1
                        .iter()
                        .map(|&v| pos[v as usize])
                        .collect()
                })
                .collect();
            let renamed: Vec<_> = order
                .iter()
                .zip(&facets)
                .map(|(&cell, fs)| (base.0[cell as usize].0, fs.as_slice()))
                .collect();
            let fresh = Decomposition::new(&Cells(&renamed), prime).unwrap();
            let mut requests = vec![];
            for (p, &cell) in order.iter().enumerate() {
                let original = |v: u32| order[v as usize];
                let role = match fresh.role(p as u32) {
                    Role::Creator { death } => {
                        let death = death.map(original);
                        requests.push((cell, death.unwrap_or(u32::MAX)));
                        Role::Creator { death }
                    }
                    Role::Destroyer { birth } => Role::Destroyer {
                        birth: original(birth),
                    },
                };
                assert_eq!(d.role(cell), role);
                assert_eq!(checked.role(cell), role);
            }
            assert_eq!(requests.len(), 6);
            assert_eq!(requests.iter().filter(|r| r.1 == u32::MAX).count(), 2);
            let (offs, cells, coeffs) = d.extract_cycles(&requests).unwrap();
            assert_eq!(offs.len(), requests.len() + 1);
            assert_eq!(offs[0], 0);
            assert_eq!(offs.last().copied(), Some(cells.len() as u32));
            assert_eq!(cells.len(), coeffs.len());
            for (&(birth, _), range) in requests.iter().zip(offs.windows(2)) {
                let ids = range[0] as usize..range[1] as usize;
                assert!(cells[ids.clone()].contains(&birth));
                let mut boundary = [0i32; 10];
                for k in ids {
                    let cell = cells[k];
                    assert_eq!(d.dimension(cell), d.dimension(birth));
                    assert!(d.position(cell) <= d.position(birth));
                    assert_ne!(coeffs[k].rem_euclid(prime), 0);
                    for (j, &v) in base.0[cell as usize].1.iter().enumerate() {
                        boundary[v as usize] += if j % 2 == 0 { coeffs[k] } else { -coeffs[k] };
                    }
                }
                assert_eq!(boundary.map(|v| v.rem_euclid(prime)), [0; 10]);
            }
        }
        assert!(swaps > 300);
    }
}

#[test]
fn the_reserved_cell_index_and_unencodable_dimension_fail_before_allocating() {
    struct TooMany;
    impl FilteredCells for TooMany {
        fn num_cells(&self) -> u32 {
            u32::MAX
        }
        fn dimension(&self, _: u32) -> u32 {
            panic!("read a cell before checking the count")
        }
        fn value(&self, _: u32) -> f64 {
            panic!("read a value before checking the count")
        }
        fn facets<'a>(&'a self, _: u32, _: &'a mut Vec<u32>) -> &'a [u32] {
            panic!("read a facet before checking the count")
        }
    }
    for prime in [2, 5] {
        assert_eq!(
            Decomposition::new(&TooMany, prime).unwrap_err(),
            Error::TooLarge(
                "vineyard: 4294967295 cells; fewer than 4294967295 are supported".into()
            )
        );
        let cells = Cells(&[(1 << 31, &[])]);
        assert_eq!(
            Decomposition::new(&cells, prime).unwrap_err(),
            Error::TooLarge(
                "vineyard: cell 0 has dimension 2147483648; at most 2147483647 is supported".into()
            )
        );
    }
}
