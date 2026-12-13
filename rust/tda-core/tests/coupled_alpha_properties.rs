//! Property tests of `topolab_tda::coupled_alpha` (recorded-output comparisons
//! are in `coupled_alpha.rs`):
//!
//! * analytic births (a square around its deleted centre, an equilateral
//!   triangle), with F2 inclusion-image ranks of the layers;
//! * an independent birth oracle: equal-radius disks intersected with the
//!   raw nearest-same-colour-site inequalities, feasibility decided at the
//!   vertices of the arrangement (circle/circle, circle/line, line/line),
//!   bisected 45 times; no helper of the builder is used;
//! * the coupled complex against the Čech complex: homology ranks of each
//!   layer and of the inclusions lower → upper and scale → scale, in F2
//!   chain algebra on the original labels;
//! * one colour = the ordinary alpha complex; restriction to one colour =
//!   that colour's coupled complex; swapping the colours changes nothing;
//! * labels, coincident points, the dimension cap and cutoff closure;
//! * rigid motion, scaling and relabelling;
//! * the refusals and the 24-point bound.

use std::collections::{BTreeMap, BTreeSet};

use topolab_tda::alpha::weighted::weighted_alpha_filtration;
use topolab_tda::coupled_alpha::{coupled_alpha_complex_2d, CoupledAlphaError};
use topolab_tda::geometry::cech::cech_complex;

type Cloud = Vec<[f64; 2]>;
/// Simplex (bit mask of its vertices) to value.
type Complex = BTreeMap<u32, f64>;

fn flat(p: &[[f64; 2]]) -> Vec<f64> {
    p.iter().flat_map(|a| [a[0], a[1]]).collect()
}

fn mask(ids: impl IntoIterator<Item = u32>) -> u32 {
    ids.into_iter().fold(0, |m, i| m | 1 << i)
}

fn coupled_raw(
    p: &[[f64; 2]],
    colors: &[i32],
    d: i32,
    cap: f64,
) -> Result<Complex, CoupledAlphaError> {
    let colors: Vec<f64> = colors.iter().map(|&c| f64::from(c)).collect();
    let s = coupled_alpha_complex_2d(&flat(p), &colors, cap, d)?;
    Ok((0..s.values.len())
        .map(|k| {
            let ids = &s.vertices[s.offsets[k] as usize..s.offsets[k + 1] as usize];
            (mask(ids.iter().map(|&v| v as u32)), s.values[k])
        })
        .collect())
}

fn coupled(p: &[[f64; 2]], colors: &[i32], d: i32, cap: f64) -> Complex {
    coupled_raw(p, colors, d, cap).unwrap()
}

/// The Čech complex (radius up to 100, triangles), values squared.
fn cech(p: &[[f64; 2]]) -> Complex {
    let nerve = cech_complex(&flat(p), 2, 100.0, 2, usize::MAX).unwrap();
    let mut c = Complex::new();
    for level in &nerve.levels {
        for (ids, &v) in level.vertices.chunks_exact(level.width).zip(&level.values) {
            c.insert(mask(ids.iter().copied()), v * v);
        }
    }
    c
}

fn below(c: &Complex, t: f64) -> Complex {
    c.iter()
        .filter(|(_, &v)| v <= t)
        .map(|(&m, &v)| (m, v))
        .collect()
}

fn restrict_to(c: &Complex, labels: u32) -> Complex {
    c.iter()
        .filter(|(&m, _)| m & labels == m)
        .map(|(&m, &v)| (m, v))
        .collect()
}

fn relabel(c: &Complex, labels: &[u32]) -> Complex {
    c.iter()
        .map(|(&m, &v)| {
            let to = (0..labels.len())
                .filter(|&i| m & (1 << i) != 0)
                .fold(0, |acc, i| acc | 1 << labels[i]);
            (to, v)
        })
        .collect()
}

fn same(a: &Complex, b: &Complex, tol: f64) {
    assert_eq!(a.len(), b.len(), "{a:?}\n{b:?}");
    for (m, &v) in a {
        let w = *b.get(m).unwrap_or_else(|| panic!("simplex {m:#b} missing"));
        assert!(
            (v - w).abs() <= tol * (1.0 + v.abs()),
            "simplex {m:#b}: {v} vs {w}"
        );
    }
}

fn close(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol, "{a} vs {b} (tol {tol})");
}

fn closed(c: &Complex) {
    for (&m, &v) in c {
        if m.count_ones() > 1 {
            for bit in (0..32).map(|i| 1u32 << i).filter(|b| m & b != 0) {
                let f = *c
                    .get(&(m ^ bit))
                    .unwrap_or_else(|| panic!("face of {m:#b} missing"));
                assert!(f <= v, "face of {m:#b} valued {f} > {v}");
            }
        }
    }
}

// ---- the independent feasibility oracle (disks and bisectors) -------------

fn d2(p: [f64; 2], q: [f64; 2]) -> f64 {
    (p[0] - q[0]) * (p[0] - q[0]) + (p[1] - q[1]) * (p[1] - q[1])
}

fn disk_feasible(p: &[[f64; 2]], colors: &[i32], selected: u32, r2: f64) -> bool {
    let ids: Vec<usize> = (0..p.len()).filter(|&i| selected & (1 << i) != 0).collect();
    let mut lines: Vec<[f64; 3]> = Vec::new();
    for &i in &ids {
        for j in 0..p.len() {
            if colors[i] == colors[j] && p[i] != p[j] {
                lines.push([
                    p[j][0] - p[i][0],
                    p[j][1] - p[i][1],
                    (p[j][0] * p[j][0] + p[j][1] * p[j][1] - p[i][0] * p[i][0] - p[i][1] * p[i][1])
                        / 2.0,
                ]);
            }
        }
    }
    let valid = |x: [f64; 2]| {
        if !x[0].is_finite() || !x[1].is_finite() {
            return false;
        }
        for &i in &ids {
            let own = d2(x, p[i]);
            if own > r2 + 1e-11 * (1.0 + r2) {
                return false;
            }
            for j in 0..p.len() {
                if colors[i] == colors[j] && own > d2(x, p[j]) + 1e-11 * (1.0 + own) {
                    return false;
                }
            }
        }
        true
    };
    if ids.iter().any(|&i| valid(p[i])) {
        return true;
    }
    for i in 0..ids.len() {
        for j in i + 1..ids.len() {
            let (a, b) = (p[ids[i]], p[ids[j]]);
            let dd = d2(a, b);
            if dd == 0.0 {
                continue;
            }
            let h2 = r2 - dd / 4.0;
            if h2 < -1e-12 {
                continue;
            }
            let h = (h2.max(0.0) / dd).sqrt();
            let m = [(a[0] + b[0]) / 2.0, (a[1] + b[1]) / 2.0];
            if valid([m[0] + h * (b[1] - a[1]), m[1] - h * (b[0] - a[0])])
                || valid([m[0] - h * (b[1] - a[1]), m[1] + h * (b[0] - a[0])])
            {
                return true;
            }
        }
    }
    for l in &lines {
        let norm2 = l[0] * l[0] + l[1] * l[1];
        for &i in &ids {
            let a = p[i];
            let signed_d = (l[0] * a[0] + l[1] * a[1] - l[2]) / norm2;
            let foot = [a[0] - signed_d * l[0], a[1] - signed_d * l[1]];
            let h2 = r2 - signed_d * signed_d * norm2;
            if h2 < -1e-12 {
                continue;
            }
            let h = (h2.max(0.0) / norm2).sqrt();
            if valid([foot[0] + h * l[1], foot[1] - h * l[0]])
                || valid([foot[0] - h * l[1], foot[1] + h * l[0]])
            {
                return true;
            }
        }
    }
    for i in 0..lines.len() {
        for j in i + 1..lines.len() {
            let (a, b) = (lines[i], lines[j]);
            let det = a[0] * b[1] - a[1] * b[0];
            if det != 0.0
                && valid([
                    (a[2] * b[1] - a[1] * b[2]) / det,
                    (a[0] * b[2] - a[2] * b[0]) / det,
                ])
            {
                return true;
            }
        }
    }
    false
}

fn disk_birth(p: &[[f64; 2]], colors: &[i32], m: u32) -> f64 {
    if !disk_feasible(p, colors, m, 64.0) {
        return f64::INFINITY;
    }
    let (mut lo, mut hi) = (0.0, 64.0);
    for _ in 0..45 {
        let mid = (lo + hi) / 2.0;
        if disk_feasible(p, colors, m, mid) {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    hi
}

// ---- F2 chain algebra in the original labels -----------------------------

fn edge_index(i: usize, j: usize, n: usize) -> usize {
    let (i, j) = if i > j { (j, i) } else { (i, j) };
    i * n - i * (i + 1) / 2 + j - i - 1
}

fn rank(columns: &[u64]) -> usize {
    let mut piv = [0u64; 64];
    let mut r = 0;
    for &c in columns {
        let mut v = c;
        for i in (0..64).rev() {
            if v & (1 << i) != 0 {
                if piv[i] != 0 {
                    v ^= piv[i];
                } else {
                    piv[i] = v;
                    r += 1;
                    break;
                }
            }
        }
    }
    r
}

fn bits_of(m: u32) -> Vec<usize> {
    (0..32).filter(|&i| m & (1 << i) != 0).collect()
}

fn cycles(c: &Complex, n: usize) -> Vec<u64> {
    let (mut piv, mut chain) = ([0u64; 24], [0u64; 24]);
    let mut z = Vec::new();
    for &m in c.keys().filter(|m| m.count_ones() == 2) {
        let v_ids = bits_of(m);
        let mut v = u64::from(m);
        let mut a = 1u64 << edge_index(v_ids[0], v_ids[1], n);
        for k in (0..n).rev() {
            if v & (1 << k) != 0 {
                if piv[k] != 0 {
                    v ^= piv[k];
                    a ^= chain[k];
                } else {
                    piv[k] = v;
                    chain[k] = a;
                    break;
                }
            }
        }
        if v == 0 {
            z.push(a);
        }
    }
    z
}

fn boundaries(c: &Complex, n: usize) -> Vec<u64> {
    c.keys()
        .filter(|m| m.count_ones() == 3)
        .map(|&m| {
            let v = bits_of(m);
            (1u64 << edge_index(v[0], v[1], n))
                ^ (1u64 << edge_index(v[0], v[2], n))
                ^ (1u64 << edge_index(v[1], v[2], n))
        })
        .collect()
}

/// The ranks of H0 and H1 of the inclusion lower → upper.
fn image(lower: &Complex, upper: &Complex, n: usize) -> [usize; 2] {
    for m in lower.keys() {
        assert!(upper.contains_key(m), "{m:#b} not in the larger complex");
    }
    let mut parent: Vec<usize> = (0..n).collect();
    fn find(parent: &mut [usize], i: usize) -> usize {
        if parent[i] == i {
            i
        } else {
            let r = find(parent, parent[i]);
            parent[i] = r;
            r
        }
    }
    for &m in upper.keys().filter(|m| m.count_ones() == 2) {
        let v = bits_of(m);
        let (a, b) = (find(&mut parent, v[0]), find(&mut parent, v[1]));
        parent[a] = b;
    }
    let mut hit = BTreeSet::new();
    for &m in lower.keys().filter(|m| m.count_ones() == 1) {
        hit.insert(find(&mut parent, m.trailing_zeros() as usize));
    }
    let mut b = boundaries(upper, n);
    let rb = rank(&b);
    b.extend(cycles(lower, n));
    [hit.len(), rank(&b) - rb]
}

fn compare_cech_diagram(p: &[[f64; 2]], colors: &[i32]) {
    let n = p.len();
    let upper = coupled(p, colors, 2, f64::INFINITY);
    let ball_upper = cech(p);
    let ids: Vec<u32> = (0..n as u32).filter(|&i| colors[i as usize] == 0).collect();
    let q: Cloud = ids.iter().map(|&i| p[i as usize]).collect();
    let survivors = mask(ids.iter().copied());
    let lower = restrict_to(&upper, survivors);
    let ball_lower = relabel(&cech(&q), &ids);
    let scales = [0.03, 0.19, 0.37, 0.61, 0.91, 1.27, 2.11, 4.31];
    for (i, &t) in scales.iter().enumerate() {
        let (a, b) = (below(&lower, t), below(&upper, t));
        let (x, y) = (below(&ball_lower, t), below(&ball_upper, t));
        assert_eq!(image(&a, &a, n), image(&x, &x, n), "lower at {t}");
        assert_eq!(image(&b, &b, n), image(&y, &y, n), "upper at {t}");
        assert_eq!(image(&a, &b, n), image(&x, &y, n), "lower → upper at {t}");
        if let Some(&u) = scales.get(i + 1) {
            assert_eq!(
                image(&a, &below(&lower, u), n),
                image(&x, &below(&ball_lower, u), n)
            );
            assert_eq!(
                image(&b, &below(&upper, u), n),
                image(&y, &below(&ball_upper, u), n)
            );
            assert_eq!(
                image(&a, &below(&upper, u), n),
                image(&x, &below(&ball_upper, u), n)
            );
        }
    }
}

fn six() -> Cloud {
    vec![
        [-0.91, 0.13],
        [-0.41, -0.83],
        [0.37, -0.69],
        [1.07, 0.19],
        [0.21, 0.94],
        [-0.23, 0.22],
    ]
}

fn ring() -> Cloud {
    vec![[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0], [0.0, 0.0]]
}

#[test]
fn analytic_births_not_flag_or_parent_alpha_restriction() {
    let c = coupled(&ring(), &[0, 0, 0, 0, 1], 3, f64::INFINITY);
    close(c[&3], 0.5, 1e-12);
    close(c[&7], 1.0, 1e-12);
    close(c[&17], 0.25, 1e-12);
    close(c[&19], 0.5, 1e-12);
    let layer = below(&c, 0.75);
    let lower = restrict_to(&layer, 15);
    assert_eq!(image(&lower, &lower, 5), [1, 1]);
    assert_eq!(image(&layer, &layer, 5), [1, 0]);
    assert_eq!(image(&lower, &layer, 5), [1, 0]);
    let triangle = vec![[0.0, 0.0], [1.0, 0.0], [0.5, 3.0f64.sqrt() / 2.0]];
    let t = coupled(&triangle, &[0, 0, 0], 2, f64::INFINITY);
    close(t[&3], 0.25, 1e-12);
    close(t[&7], 1.0 / 3.0, 1e-12);
    assert_eq!(image(&below(&t, 0.3), &below(&t, 0.3), 3), [1, 1]);
}

#[test]
fn independent_disk_arrangement_birth_oracle() {
    let clouds: Vec<Cloud> = vec![
        six(),
        ring(),
        vec![[0.0, 0.0], [0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [0.2, 0.3]],
        vec![[-1.0, 0.0], [-0.3, 0.0], [0.4, 0.0], [1.2, 0.0]],
    ];
    let mut compared = 0;
    for p in &clouds {
        let colors: Vec<i32> = (0..p.len() as i32).map(|i| i % 2).collect();
        let c = coupled(p, &colors, 3, f64::INFINITY);
        closed(&c);
        for m in 1u32..1 << p.len() {
            if m.count_ones() > 4 {
                continue;
            }
            let b = disk_birth(p, &colors, m);
            let s = c.get(&m);
            assert_eq!(
                s.is_some(),
                b.is_finite(),
                "simplex {m:#b}: oracle birth {b}"
            );
            if let Some(&v) = s {
                close(v, b, 2e-7 * (1.0 + b));
                compared += 1;
            }
        }
    }
    assert!(compared > 50, "{compared}");
}

#[test]
fn cech_homology_and_natural_inclusion_ranks() {
    compare_cech_diagram(&ring(), &[0, 0, 0, 0, 1]);
    compare_cech_diagram(&six(), &[0, 1, 0, 1, 0, 1]);
    compare_cech_diagram(
        &[[0.0, 0.0], [0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [0.2, 0.3]],
        &[0, 1, 0, 1, 0],
    );
    compare_cech_diagram(
        &[[-1.0, 0.0], [-0.3, 0.0], [0.4, 0.0], [1.2, 0.0]],
        &[0, 1, 0, 1],
    );
}

#[test]
fn monochromatic_restriction_and_ordinary_alpha_generic_match() {
    let p = six();
    let all = coupled(&p, &[0; 6], 2, f64::INFINITY);
    let xyzw: Vec<f64> = p.iter().flat_map(|a| [a[0], a[1], 0.0, 0.0]).collect();
    let f = weighted_alpha_filtration(&xyzw).unwrap();
    let mut alpha = Complex::new();
    for d in 0..4 {
        for (ids, &v) in f.simplices[d].chunks_exact(d + 1).zip(&f.values[d]) {
            alpha.insert(mask(ids.iter().copied()), v);
        }
    }
    same(&all, &alpha, 1e-9);
    let binary = coupled(&p, &[0, 1, 0, 1, 0, 1], 3, f64::INFINITY);
    same(
        &restrict_to(&binary, 21),
        &relabel(
            &coupled(&[p[0], p[2], p[4]], &[0, 0, 0], 2, f64::INFINITY),
            &[0, 2, 4],
        ),
        1e-9,
    );
    same(
        &binary,
        &coupled(&p, &[1, 0, 1, 0, 1, 0], 3, f64::INFINITY),
        1e-9,
    );
}

#[test]
fn labels_degeneracies_skeleton_and_cutoff_closure() {
    let p: Cloud = vec![[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0]];
    let tetra = coupled(&p, &[0, 1, 0, 1], 3, f64::INFINITY);
    close(tetra[&15], 1.0, 1e-12);
    let two = coupled(&p, &[0, 1, 0, 1], 2, f64::INFINITY);
    assert!(!two.contains_key(&15));
    assert_eq!(tetra.len(), two.len() + 1);
    closed(&two);
    closed(&tetra);
    let duplicates = coupled(&[[0.0, 0.0]; 5], &[0; 5], 2, 0.0);
    assert_eq!(duplicates.len(), 25);
    assert!(duplicates.values().all(|&v| v == 0.0));
    closed(&duplicates);
    assert_eq!(coupled(&p, &[0, 1, 0, 1], 3, 0.0).len(), 4);
    same(&coupled(&p, &[0, 1, 0, 1], 2, 0.5), &below(&two, 0.5), 1e-9);
    closed(&coupled(&p, &[0, 1, 0, 1], 3, 0.5));
    assert!(coupled(&[], &[], 2, f64::INFINITY).is_empty());
}

#[test]
fn rigid_motion_scale_and_label_permutation() {
    let p = six();
    let c = coupled(&p, &[0, 1, 0, 1, 0, 1], 3, f64::INFINITY);
    let moved: Cloud = p
        .iter()
        .map(|a| [3.0 * a[1] + 1234.0, -3.0 * a[0] - 537.0])
        .collect();
    let mut b = coupled(&moved, &[0, 1, 0, 1, 0, 1], 3, f64::INFINITY);
    b.values_mut().for_each(|v| *v /= 9.0);
    same(&c, &b, 1e-9);
    let perm = [5u32, 2, 0, 4, 1, 3];
    let reordered: Cloud = perm.iter().map(|&i| p[i as usize]).collect();
    let colors: Vec<i32> = perm.iter().map(|&i| i as i32 % 2).collect();
    same(
        &c,
        &relabel(&coupled(&reordered, &colors, 3, f64::INFINITY), &perm),
        1e-9,
    );
}

#[test]
fn validation_and_bounded_enumeration() {
    let inf = f64::INFINITY;
    let raw = |coords: &[f64], colors: &[f64], cap: f64, d: i32| {
        coupled_alpha_complex_2d(coords, colors, cap, d)
    };
    assert!(raw(&[0.0, 0.0, 1.0], &[0.0], inf, 2).is_err());
    assert!(raw(&[0.0, 0.0], &[0.0, 1.0], inf, 2).is_err());
    assert!(raw(&[f64::NAN, 0.0], &[0.0], inf, 2).is_err());
    assert!(raw(&[0.0, inf], &[0.0], inf, 2).is_err());
    assert!(raw(&[0.0, 0.0], &[2.0], inf, 2).is_err());
    assert!(raw(&[0.0, 0.0], &[0.0], -1.0, 2).is_err());
    assert!(raw(&[0.0, 0.0], &[0.0], f64::NAN, 2).is_err());
    assert!(raw(&[0.0, 0.0], &[0.0], inf, 4).is_err());
    assert!(raw(&[0.0; 50], &[0.0; 25], inf, 2).is_err());
    assert_eq!(
        raw(&[0.0; 48], &[0.0; 24], 0.0, 0).unwrap().values.len(),
        24
    );
    assert!(raw(&[-1e308, 0.0, 1e308, 0.0], &[0.0, 1.0], inf, 2).is_err());
}

#[test]
fn coupled_cutoff_equals_sublevel() {
    let points = [[0., 0.], [1., 0.], [5., 0.]];
    let build = |cap| coupled(&points, &[0, 0, 1], 3, cap);
    let full = build(f64::INFINITY);
    // The closed cells meet at x=1/2. The third site is four units away.
    assert_eq!(full[&0b011], 0.25);
    for (cap, components) in [
        (0.25_f64.next_down(), 3),
        (0.25, 2),
        (0.25_f64.next_up(), 2),
    ] {
        let cut = build(cap);
        let expected: Complex = full
            .clone()
            .into_iter()
            .filter(|(_, v)| *v <= cap)
            .collect();
        assert_eq!(cut, expected);
        // At these cutoffs the graph is a forest.
        assert_eq!(
            3 - cut.keys().filter(|m| m.count_ones() == 2).count(),
            components
        );
    }
}
