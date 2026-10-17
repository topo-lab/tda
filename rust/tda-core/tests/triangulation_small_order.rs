#[path = "support/small_inputs.rs"]
mod small_inputs;

mod exact_reference;

const SNAPSHOT: &str = include_str!("fixtures/triangulation/small_order.txt");

/// The lines re-recorded deliberately, each new line after the old one
/// kept as a `# before` line:
///
/// * 245 `alpha:` lines on 2026-10-17 (report 33): the alpha values have the
///   power sphere's accuracy contract since, so their value bits changed
///   ([`alpha_values_are_within_the_contract`] is the evidence);
/// * 136 lines the same day (report 34), all of family 1 (cube corners with
///   repeats, exactly cospherical): 75 triangulation lines and 61 `alpha:`
///   lines. The triangulations were regular for coordinates centred on a
///   rounded centroid and heights rounded to doubles, and on the alpha path
///   broke ties by the input index; now they are regular for the input in
///   exact arithmetic ([`triangulations_are_regular`]) and the alpha path
///   breaks ties by CGAL's rule. Every other line (families 0, 2, 3 and 4:
///   uniform, coplanar, repeated and collinear points) is unchanged, cell
///   order and value bits included.
const DELIBERATE_LINES: usize = 381;

/// Recorded on bd46b276 before small-input optimizations. No canonicalization:
/// changing tetrahedron order, flags, simplex order or a value bit must fail.
#[test]
fn small_outputs_are_unchanged() {
    let recorded: String = SNAPSHOT
        .lines()
        .filter(|l| !l.starts_with("# before "))
        .map(|l| format!("{l}\n"))
        .collect();
    assert_eq!(small_inputs::snapshot(), recorded);
    assert_eq!(
        SNAPSHOT
            .lines()
            .filter(|l| l.starts_with("# before "))
            .count(),
        DELIBERATE_LINES
    );
}

/// The evidence of the re-record of report 34: every triangulation of the
/// snapshot is a regular triangulation of its input in exact arithmetic.
#[test]
fn triangulations_are_regular() {
    use tda_core::triangulation::{regular_triangulation_3d, Options3};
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
        let f = tda_core::alpha::weighted::weighted_alpha_filtration(&c).unwrap();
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
