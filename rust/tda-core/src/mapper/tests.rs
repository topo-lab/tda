//! Unit tests of the Mapper engine: the cover formulas and their exact
//! endpoints, the toys of test/mapper_nerve.test.mjs, and every stage
//! against a brute force of its definition on random clouds. The port is
//! held to the TypeScript it replaced bit for bit by the API oracle
//! (test/mapper_oracle.test.mjs) and the differential
//! (test/mapper_differential.test.mjs).

use super::*;

/// splitmix64.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn f64(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
}

fn graph_of(
    points: &[f64],
    d: usize,
    values: &[f64],
    n: usize,
    g: f64,
    eps: f64,
) -> (Cover, Graph) {
    mapper(points, d, values, n, g, eps)
        .unwrap()
        .result
        .unwrap()
}

fn node_members(graph: &Graph, node: usize) -> &[u32] {
    &graph.members[graph.member_offsets[node] as usize..graph.member_offsets[node + 1] as usize]
}

#[test]
fn cover_endpoints_by_hand() {
    // L = 10, l = 10 / 3.25, s = 0.75 l
    let c = interval_cover(0.0, 10.0, 4, 0.25);
    let l = 10.0 / (1.0 + 3.0 * 0.75);
    let s = l * 0.75;
    assert_eq!(c.lows, vec![0.0, s, 2.0 * s, 3.0 * s]);
    assert_eq!(
        c.highs,
        vec![s + 0.25 * l, 2.0 * s + 0.25 * l, 3.0 * s + 0.25 * l, 10.0]
    );
    // one interval is the whole range whatever the overlap
    for g in [0.0, 0.3, 0.9] {
        assert_eq!(
            interval_cover(-2.0, 3.0, 1, g),
            Cover {
                lows: vec![-2.0],
                highs: vec![3.0]
            }
        );
    }
}

#[test]
fn cover_has_no_gap_and_shares_endpoints_at_zero_overlap() {
    for (min, max) in [
        (0.0, 1.0),
        (-1.0, 1.0),
        (0.1, 0.7),
        (-3.25, 12.5),
        (1e-3, 1e-3 + 1e-9),
        (-1e6, 1e6),
    ] {
        for n in [1, 2, 3, 5, 8, 13, 50] {
            for g in [0.0, 0.1, 0.25, 0.5, 0.999] {
                let c = interval_cover(min, max, n, g);
                assert_eq!((c.lows[0], c.highs[n - 1]), (min, max));
                for i in 0..n - 1 {
                    assert!(c.lows[i + 1] > c.lows[i] && c.lows[i + 1] <= c.highs[i]);
                    if g == 0.0 {
                        assert_eq!(c.highs[i], c.lows[i + 1]);
                    }
                }
            }
        }
    }
}

#[test]
fn lens_range_keeps_the_first_of_equal_extremes() {
    assert_eq!(lens_range(&[3.0, -1.0, 2.5]), (-1.0, 3.0));
    let (min, max) = lens_range(&[0.0, -0.0, 1.0]);
    assert_eq!((min.to_bits(), max), (0.0f64.to_bits(), 1.0));
    let (min, _) = lens_range(&[-0.0, 0.0, 1.0]);
    assert_eq!(min.to_bits(), (-0.0f64).to_bits());
    assert!(mapper(&[0.0, 1.0], 1, &[2.0, 2.0], 3, 0.3, 1.0)
        .unwrap()
        .result
        .is_none());
}

#[test]
fn a_line_is_a_path() {
    let points: Vec<f64> = (0..=100).map(|i| i as f64 / 10.0).collect();
    let (_, graph) = graph_of(&points, 1, &points, 5, 0.3, 0.15);
    assert_eq!(graph.cover_set, vec![0, 1, 2, 3, 4]);
    assert_eq!(graph.source, vec![0, 1, 2, 3]);
    assert_eq!(graph.target, vec![1, 2, 3, 4]);
    assert!(graph.weight.iter().all(|&w| w >= 7));
}

#[test]
fn a_circle_under_the_height_lens_is_a_cycle() {
    let n = 64;
    let mut points = Vec::new();
    for i in 0..n {
        let a = 2.0 * core::f64::consts::PI * i as f64 / n as f64;
        points.extend_from_slice(&[a.cos(), a.sin()]);
    }
    let values: Vec<f64> = (0..n).map(|i| points[2 * i + 1]).collect();
    let (_, graph) = graph_of(&points, 2, &values, 6, 0.3, 0.2);
    assert_eq!(graph.cover_set, vec![0, 1, 1, 2, 2, 3, 3, 4, 4, 5]);
    assert_eq!(graph.source.len(), 10);
    let mut degree = [0; 10];
    for (&s, &t) in graph.source.iter().zip(&graph.target) {
        degree[s as usize] += 1;
        degree[t as usize] += 1;
    }
    assert_eq!(degree, [2; 10]);
}

#[test]
fn overlap_points_join_and_the_threshold_is_inclusive() {
    let (_, shared) = graph_of(&[0.0, 1.0, 2.0], 1, &[0.0, 1.0, 2.0], 2, 0.5, 1.5);
    assert_eq!(shared.members, vec![0, 1, 1, 2]);
    assert_eq!(
        (
            shared.source.clone(),
            shared.target.clone(),
            shared.weight.clone()
        ),
        (vec![0], vec![1], vec![1])
    );
    let (_, apart) = graph_of(&[0.0, 0.4, 1.6, 2.0], 1, &[0.0, 0.4, 1.6, 2.0], 2, 0.5, 1.5);
    assert!(apart.source.is_empty());
    // distance exactly epsilon joins, a hair below does not
    let pts = [0.0, 1.0, 2.0, 5.0, 6.0, 9.0];
    let values = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0];
    let (_, g1) = graph_of(&pts, 1, &values, 1, 0.0, 1.0);
    assert_eq!(g1.member_offsets, vec![0, 3, 5, 6]);
    let (_, g2) = graph_of(&pts, 1, &values, 1, 0.0, 0.999);
    assert_eq!(g2.nodes(), 6);
}

/// Components by breadth-first search over every pair: the definition.
fn brute_clusters(points: &[f64], d: usize, members: &[u32], eps: f64) -> Vec<Vec<u32>> {
    let m = members.len();
    let eps2 = eps * eps;
    let mut seen = vec![false; m];
    let mut out = Vec::new();
    for s in 0..m {
        if seen[s] {
            continue;
        }
        seen[s] = true;
        let mut queue = vec![s];
        let mut comp = Vec::new();
        while let Some(a) = queue.pop() {
            comp.push(members[a]);
            for b in 0..m {
                if !seen[b] {
                    let (pa, pb) = (members[a] as usize, members[b] as usize);
                    let mut acc = 0.0;
                    for k in 0..d {
                        let t = points[pa * d + k] - points[pb * d + k];
                        acc += t * t;
                    }
                    if acc <= eps2 {
                        seen[b] = true;
                        queue.push(b);
                    }
                }
            }
        }
        comp.sort_unstable();
        out.push(comp);
    }
    out.sort_unstable_by_key(|c| c[0]);
    out
}

#[test]
fn every_stage_matches_its_definition_on_random_clouds() {
    let mut rng = Rng(20_261_015);
    let mut graphs = 0;
    for round in 0..400 {
        let n = 2 + rng.below(120) as usize;
        let d = 1 + rng.below(4) as usize;
        let grid = round % 3 == 0; // integer coordinates: distances equal to epsilon
        let points: Vec<f64> = (0..n * d)
            .map(|_| if grid { rng.below(6) as f64 } else { rng.f64() })
            .collect();
        let values: Vec<f64> = (0..n)
            .map(|p| {
                if round % 2 == 0 {
                    points[p * d]
                } else {
                    (rng.below(9) as f64) / 4.0
                }
            })
            .collect();
        let intervals = 1 + rng.below(12) as usize;
        let overlap = [0.0, 0.2, 0.5, 0.8][rng.below(4) as usize];
        let eps = if grid {
            [1.0, 2f64.sqrt(), 1.5][rng.below(3) as usize]
        } else {
            0.05 + rng.f64() * 0.4
        };
        let Some((cover, graph)) = mapper(&points, d, &values, intervals, overlap, eps)
            .unwrap()
            .result
        else {
            continue;
        };
        graphs += 1;
        // nodes: the clusters of each set's pull-back, in set order
        let mut node = 0;
        for set in 0..intervals {
            let pulled: Vec<u32> = (0..n as u32)
                .filter(|&p| {
                    values[p as usize] >= cover.lows[set] && values[p as usize] <= cover.highs[set]
                })
                .collect();
            for cluster in brute_clusters(&points, d, &pulled, eps) {
                assert_eq!(graph.cover_set[node], set as u32);
                assert_eq!(node_members(&graph, node), &cluster[..], "round {round}");
                node += 1;
            }
        }
        assert_eq!(node, graph.nodes());
        // edges: every pair of nodes sharing points, by (source, target)
        let mut want = Vec::new();
        for a in 0..graph.nodes() {
            for b in a + 1..graph.nodes() {
                let shared = node_members(&graph, a)
                    .iter()
                    .filter(|p| node_members(&graph, b).contains(p))
                    .count();
                if shared > 0 {
                    want.push((a as u32, b as u32, shared as u32));
                }
            }
        }
        let got: Vec<(u32, u32, u32)> = (0..graph.source.len())
            .map(|e| (graph.source[e], graph.target[e], graph.weight[e]))
            .collect();
        assert_eq!(got, want, "round {round}");
    }
    assert!(graphs > 300, "{graphs}");
}

#[test]
fn shapes_are_checked() {
    assert!(mapper(&[0.0; 3], 2, &[0.0], 1, 0.0, 1.0).is_err());
    assert!(mapper(&[0.0; 4], 2, &[0.0], 1, 0.0, 1.0).is_err());
    assert!(mapper(&[0.0; 4], 2, &[0.0, 1.0], 0, 0.0, 1.0).is_err());
    assert!(mapper(&[], 0, &[], 1, 0.0, 1.0).is_err());
}
