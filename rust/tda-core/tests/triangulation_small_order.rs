#[path = "support/small_inputs.rs"]
mod small_inputs;

mod exact_reference;

const SNAPSHOT: &str = include_str!("fixtures/triangulation/small_order.txt");

/// The `alpha:` lines re-recorded deliberately on 2026-10-17 (report 33):
/// the alpha values have the power sphere's accuracy contract since, so the
/// value bits of those lines changed; each new line follows the old one,
/// kept as a `# before` line ([`alpha_values_are_within_the_contract`] is
/// the evidence). The triangulation lines are unchanged.
const DELIBERATE_LINES: usize = 245;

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

/// The evidence of the re-record: every alpha value of the snapshot's
/// inputs within the contract of the exact reference.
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
        exact_reference::check_alpha_values(
            &c,
            &cx,
            [&f.values[0], &f.values[1], &f.values[2], &f.values[3]],
        )
        .unwrap();
    }
}

#[test]
#[ignore = "re-record helper: prints the snapshot"]
fn print_snapshot() {
    print!("{}", small_inputs::snapshot());
}
