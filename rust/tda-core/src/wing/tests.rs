use super::*;

fn supplied(x: f64, y: f64, nx: f64, ny: f64) -> NormalFit {
    let mut f = NormalFit::at(x, y);
    (f.nx, f.ny) = normalized(nx, ny);
    f
}

fn invalid(r: Result<impl core::fmt::Debug, Error>) -> String {
    match r {
        Err(Error::InvalidInput(m)) => m,
        other => panic!("expected an invalid input, got {other:?}"),
    }
}

#[test]
fn circle_samples_meet_where_the_closed_form_says() {
    // Eq. 4.3 against the general solve: points on a circle of radius r with
    // outward radial normals, angular separation phi.
    for &(r, phi, q, theta) in &[
        (1.0, 0.4, 0.0, PI / 2.0),
        (2.0, 0.3, 0.25, PI / 3.0),
        (1.5, 0.2, 0.5, PI / 4.0),
        (3.0, 0.5, 1.0, 0.3),
    ] {
        let (c, s) = (libm::cos(phi), libm::sin(phi));
        let a = supplied(r, 0.0, 1.0, 0.0);
        let b = supplied(r * c, r * s, c, s);
        let got = wing_pair_birth(&a, &b, q, theta).unwrap();
        let want = circle_closed_form(r, phi, q, theta);
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "r {r} phi {phi} q {q} theta {theta}: {got} vs {want}"
        );
    }
    // q = 0, theta = pi/2: r tan(phi / 2) (tangent lines).
    let r = 2.0;
    let want = r * libm::tan(0.2);
    assert!((circle_closed_form(r, 0.4, 0.0, PI / 2.0) - want).abs() < 1e-14);
}

#[test]
fn coincident_points_are_born_at_zero_and_births_are_symmetric() {
    let a = supplied(0.3, 0.4, 0.0, 1.0);
    let b = supplied(0.3, 0.4, 1.0, 0.0);
    assert_eq!(wing_pair_birth(&a, &b, 0.5, 1.0).unwrap(), 0.0);
    let c = supplied(1.1, -0.2, 0.6, 0.8);
    for q in [0.0, 0.2, 1.0] {
        let ab = wing_pair_birth(&a, &c, q, 1.0).unwrap();
        let ba = wing_pair_birth(&c, &a, q, 1.0).unwrap();
        assert!((ab - ba).abs() <= 1e-12 * ab.abs().max(1.0), "{ab} {ba}");
    }
}

#[test]
fn tied_neighbours_are_taken_by_lowest_index() {
    // The 3 x 3 grid with k = 2 (#39): the centre (index 4) and (1, 2) get
    // (1, 1)/sqrt 2.
    let mut pts = Vec::new();
    for i in 0..3 {
        for j in 0..3 {
            pts.extend_from_slice(&[f64::from(i), f64::from(j)]);
        }
    }
    let fits = resolve_normals(&pts, &[2.0]).unwrap();
    let h = core::f64::consts::FRAC_1_SQRT_2;
    for i in [4usize, 5] {
        assert!(
            (fits[i].nx - h).abs() < 1e-15 && (fits[i].ny - h).abs() < 1e-15,
            "{:?}",
            fits[i]
        );
    }
}

#[test]
fn the_checks_come_in_the_cpp_order_with_its_texts() {
    let two = [0.0, 0.0, 1.0, 0.0];
    assert_eq!(
        invalid(complex(&[0.0, 0.0, 1.0], 0.5, 1.0, &[2.0], 2, INF)),
        "Wing complex is 2D only: points2d length must be even, got 3"
    );
    assert_eq!(
        invalid(complex(
            &[0.0, f64::NAN, 1.0, 0.0],
            0.5,
            1.0,
            &[2.0],
            2,
            INF
        )),
        "Wing complex: points2d coordinates must be finite"
    );
    assert_eq!(
        invalid(geometry(&[0.0, 0.0], 0.5, 1.0, &[2.0])),
        "Need at least 2 points for wing complex, got 1"
    );
    assert_eq!(
        invalid(complex(&two, 0.5, 1.0, &[2.0], -1, INF)),
        "max_simplex_dimension must be non-negative, got -1"
    );
    assert_eq!(
        invalid(complex(&two, 0.5, 1.0, &[2.0], 2, f64::NAN)),
        "max_eps must be positive"
    );
    assert_eq!(
        invalid(complex(&two, 0.5, 1.0, &[2.5], 2, INF)),
        "resolve_wing_normals: k must be an integer >= 2"
    );
    assert_eq!(
        invalid(complex(&two, 0.5, 1.0, &[1.0, 0.0], 2, INF)),
        "resolve_wing_normals: normals must be length 1 (k) or 2n (supplied unit normals)"
    );
    assert_eq!(
        invalid(complex(&two, 0.5, 1.0, &[0.0, 0.0, 1.0, 0.0], 2, INF)),
        "resolve_wing_normals: normal must be a finite nonzero vector"
    );
    // The builder resolves the normals before it checks (q, theta); the
    // geometry checks (q, theta) first.
    assert_eq!(
        invalid(complex(&two, 1.5, 1.0, &[0.0, 0.0, 1.0, 0.0], 2, INF)),
        "resolve_wing_normals: normal must be a finite nonzero vector"
    );
    assert_eq!(
        invalid(complex(&two, 1.5, 1.0, &[2.0], 0, INF)),
        "wing_pair_birth: q must lie in [0, 1]"
    );
    assert_eq!(
        invalid(complex(&two, 0.5, 2.0, &[2.0], 2, INF)),
        "wing_pair_birth: theta must lie in (0, pi/2]"
    );
    assert_eq!(
        invalid(geometry(&two, 1.5, 1.0, &[0.0, 0.0, 1.0, 0.0])),
        "wing_geometry: q must lie in [0, 1]"
    );
}

#[test]
fn geometry_feeds_back_into_the_same_complex() {
    let mut pts = Vec::new();
    for i in 0..12 {
        let a = f64::from(i) * 0.5;
        pts.extend_from_slice(&[libm::cos(a) * (1.0 + 0.1 * a), libm::sin(a)]);
    }
    let g = geometry(&pts, 0.3, 1.0, &[4.0]).unwrap();
    let normals: Vec<f64> = g
        .chunks_exact(GEOMETRY_STRIDE)
        .flat_map(|r| [r[2], r[3]])
        .collect();
    let estimated = complex(&pts, 0.3, 1.0, &[4.0], 2, INF).unwrap();
    let fed = complex(&pts, 0.3, 1.0, &normals, 2, INF).unwrap();
    assert_eq!(format!("{estimated:?}"), format!("{fed:?}"));
}

#[test]
fn the_builder_takes_sin_and_cos_from_the_libm_crate() {
    // f64::sin, cos and hypot are the platform's on native targets (Apple's
    // differ from musl's in about 3% of values); the module linked musl's.
    let src = include_str!("mod.rs");
    for bad in [".sin(", ".cos(", ".hypot(", ".tan(", ".atan2("] {
        assert!(!src.contains(bad), "wing/mod.rs calls {bad}");
    }
}

#[test]
fn an_edge_born_exactly_at_the_cutoff_is_kept() {
    // `b <= max_eps`, inclusive, as the C++.
    let pts = [0.0, 0.0, 1.0, 0.25, 0.4, 1.3];
    let normals = [0.0, -1.0, 0.6, -0.8, -0.3, 1.0];
    let fits = resolve_normals(&pts, &normals).unwrap();
    for q in [0.0, 0.4] {
        let b = wing_pair_birth(&fits[0], &fits[1], q, 1.2).unwrap();
        assert!(b.is_finite() && b > 0.0, "{b}");
        let mut c = complex(&pts, q, 1.2, &normals, 1, b).unwrap();
        c.prepare(true, false).unwrap();
        let o = c.offsets();
        let has_edge =
            (0..c.len()).any(|k| c.vertices()[o[k] as usize..o[k + 1] as usize] == [0, 1]);
        assert!(
            has_edge,
            "q {q}: the edge born at the cutoff {b} is missing"
        );
    }
}

#[test]
fn only_points_within_1e_14_count_as_coincident() {
    // Distinct points 1e-12 apart get the solved birth, not 0.
    let fits = resolve_normals(&[0.0, 0.0, 1e-12, 0.0], &[0.0, 1.0, 0.0, -1.0]).unwrap();
    for q in [0.0, 0.5] {
        let b = wing_pair_birth(&fits[0], &fits[1], q, 1.0).unwrap();
        assert!(b > 0.0, "q {q}: {b}");
    }
    let close = resolve_normals(&[0.0, 0.0, 9e-15, 0.0], &[0.0, 1.0, 0.0, -1.0]).unwrap();
    assert_eq!(
        wing_pair_birth(&close[0], &close[1], 0.5, 1.0).unwrap(),
        0.0
    );
}

#[test]
fn edges_that_do_not_fit_in_memory_are_a_refusal_not_an_abort() {
    // The C++ threw std::bad_alloc (an Error in JavaScript) when the pair
    // births did not fit; the Rust builder reserves fallibly and refuses
    // with Error::TooLarge instead of aborting the module. A reservation that
    // cannot succeed takes the same path as one the allocator turns down.
    let mut edges: Vec<(u32, u32, f64)> = Vec::new();
    let err = reserve_edges(&mut edges, usize::MAX, 12_000).unwrap_err();
    assert_eq!(
        err,
        Error::TooLarge(
            "wing_complex: the pair births of 12000 points do not fit in memory \
             (0 kept so far); set maxEpsilon or use fewer points"
                .into()
        )
    );
    assert_eq!(
        err.to_string(),
        "input too large: wing_complex: the pair births of 12000 points do not fit in memory \
         (0 kept so far); set maxEpsilon or use fewer points"
    );
    // A reservation that fits leaves room.
    reserve_edges(&mut edges, 8, 4).unwrap();
    assert!(edges.capacity() >= 8);
}
