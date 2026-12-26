#[path = "support/small_inputs.rs"]
mod small_inputs;

mod exact_reference;

const SNAPSHOT: &str = include_str!("fixtures/triangulation/small_order.txt");
const TETRAHEDRA: &str = include_str!("fixtures/triangulation/tetrahedra_order.tsv");

/// The fixture's `# before` lines. Alpha values are checked against the
/// power sphere's accuracy contract ([`alpha_values_are_within_the_contract`]);
/// triangulations are regular for the input in exact arithmetic
/// ([`triangulations_are_regular`]).
const DELIBERATE_LINES: usize = 381;

/// A line of the snapshot with its tetrahedra, if it has any, sorted, and the
/// vertices of each ascending but for the last two, which keep its
/// orientation. Their order is that of [`the_tetrahedra_keep_their_order`].
fn sorted(line: &str) -> String {
    let Some((input, rest)) = line.split_once(": [[") else {
        return line.to_string();
    };
    let (tets, flags) = rest.split_once("]] ").unwrap();
    let mut tets: Vec<[u32; 4]> = tets
        .split("], [")
        .map(|t| {
            let ids: Vec<u32> = t.split(", ").map(|v| v.parse().unwrap()).collect();
            let mut t: [u32; 4] = ids.try_into().unwrap();
            let odd = (0..4).fold(false, |odd, i| {
                (i + 1..4).fold(odd, |odd, j| odd ^ (t[i] > t[j]))
            });
            t.sort_unstable();
            if odd {
                t.swap(2, 3);
            }
            t
        })
        .collect();
    tets.sort_unstable();
    format!("{input}: {tets:?} {flags}")
}

/// Recorded on bd46b276 before small-input optimizations. Only the
/// tetrahedra are sorted: changing one of them or its orientation, a flag,
/// the simplex order or a value bit must fail.
#[test]
fn small_outputs_are_unchanged() {
    let recorded = SNAPSHOT.lines().filter(|l| !l.starts_with("# before "));
    let computed = small_inputs::snapshot();
    assert!(computed.lines().map(sorted).eq(recorded.map(sorted)));
    assert_eq!(
        SNAPSHOT
            .lines()
            .filter(|l| l.starts_with("# before "))
            .count(),
        DELIBERATE_LINES
    );
}

/// The order in which the tetrahedra are returned, on two calls. It was
/// recorded later than the snapshot, from other code.
#[test]
fn the_tetrahedra_keep_their_order() {
    let line = TETRAHEDRA.lines().find_map(|l| l.strip_prefix("small\t\t"));
    let recorded = u64::from_str_radix(line.unwrap(), 16).unwrap();
    assert_eq!(
        [(); 2].map(|()| small_inputs::order_digest()),
        [recorded; 2]
    );
}

/// Every triangulation of the
/// snapshot is a regular triangulation of its input in exact arithmetic.
#[test]
fn triangulations_are_regular() {
    use topolab_tda::triangulation::{regular_triangulation_3d, Options3};
    for n in 4..=64 {
        for family in 0..5 {
            let c = small_inputs::input(n, family);
            for deterministic_order in [false, true] {
                let r = regular_triangulation_3d(
                    &c,
                    Options3 {
                        require_non_negative_weights: true,
                        deterministic_order,
                    },
                )
                .unwrap();
                let cells: Vec<u32> = r.tets.iter().flatten().copied().collect();
                if !cells.is_empty() {
                    exact_reference::check_regular(&c, 3, &cells, &r.hidden)
                        .unwrap_or_else(|e| panic!("{n} {family} {deterministic_order}: {e}"));
                }
            }
        }
    }
}

/// The evidence of the re-records: every alpha value of the snapshot's
/// inputs within the contract of the exact reference, and the exact sweep
/// monotone (no value raised by the repair).
#[test]
fn alpha_values_are_within_the_contract() {
    for c in small_inputs::alpha_inputs() {
        let f = topolab_tda::alpha::weighted::weighted_alpha_filtration(&c).unwrap();
        let cx = exact_reference::Complex {
            top: f.dimension as usize,
            simplices: [
                &f.simplices[0],
                &f.simplices[1],
                &f.simplices[2],
                &f.simplices[3],
            ],
            facets: [&f.facets[0], &f.facets[1], &f.facets[2], &f.facets[3]],
        };
        let repairs = exact_reference::check_alpha_values(
            &c,
            &cx,
            [&f.values[0], &f.values[1], &f.values[2], &f.values[3]],
        )
        .unwrap();
        assert_eq!(repairs, 0);
    }
}

#[test]
#[ignore = "re-record helper: prints the snapshot"]
fn print_snapshot() {
    print!("{}", small_inputs::snapshot());
}
