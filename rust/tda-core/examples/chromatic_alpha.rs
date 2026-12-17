//! Four chromatic alpha constructions. All geometric thresholds are squared radii.
use serde_json::{json, Value};
use topolab_tda::alpha::FlatSimplices;
use topolab_tda::chromatic_alpha::{
    chromatic_alpha_complex, chromatic_alpha_layers, chromatic_subcomplex_indices,
    coupled_alpha_complex, coupled_alpha_subset_x_and_all_points,
};
use topolab_tda::persistence::complex_persistence;
use topolab_tda::Pair;

fn diagram(k: &FlatSimplices, cells: impl Iterator<Item = (usize, f64)>) -> Vec<Pair> {
    let mut vertices = Vec::new();
    let mut offsets = vec![0];
    let mut values = Vec::new();
    for (i, birth) in cells {
        vertices.extend_from_slice(&k.vertices[k.offsets[i] as usize..k.offsets[i + 1] as usize]);
        offsets.push(vertices.len() as u32);
        values.push(birth);
    }
    complex_persistence(&vertices, &offsets, &values, 2).unwrap()
}

// The source at time 0 and its target at time 1. Infinite bars born at
// zero count the ranks of the inclusion in H0 and H1.
fn image_ranks(k: &FlatSimplices, row: &[u32], r: f64, upper: f64) -> [usize; 2] {
    let steps = k
        .values
        .iter()
        .enumerate()
        .take_while(|(_, v)| **v <= upper)
        .map(|(i, &v)| {
            let inside = v <= r && row.binary_search(&(i as u32)).is_ok();
            (i, if inside { 0. } else { 1. })
        });
    let bars = diagram(k, steps);
    [0, 1].map(|d| {
        bars.iter()
            .filter(|p| p.dim == d && p.birth == 0. && p.death.is_infinite())
            .count()
    })
}

fn examples() -> Value {
    let data: Value = serde_json::from_str(include_str!(
        "../../../examples/chromatic-alpha/points.json"
    ))
    .unwrap();
    let cloud = |name: &str| {
        let points: Vec<Vec<f64>> = serde_json::from_value(data[name].clone()).unwrap();
        points.into_iter().flatten().collect::<Vec<_>>()
    };
    let p = cloud("circles");
    let colors: Vec<_> = (0..p.len() as u32 / 2).map(|i| i % 2).collect();
    let k = chromatic_alpha_complex(&p, 2, &colors, f64::INFINITY, None).unwrap();
    let mono = chromatic_alpha_complex(&p, 2, &vec![0; colors.len()], f64::INFINITY, None).unwrap();
    let red = chromatic_subcomplex_indices(&k, &colors, &[0]).unwrap();
    let blue = chromatic_subcomplex_indices(&k, &colors, &[1]).unwrap();
    let ranks =
        [(0., 0.), (0.2, 0.5), (0.2, 1.5)].map(|(r, upper)| image_ranks(&k, &red, r, upper));
    let circles = json!({
        "monochromatic":mono.values.len(),"chromatic":k.values.len(),"red":red.len(),"blue":blue.len(),
        "ranks":ranks
    });

    // Keep every second site of the inner circle as S.
    let inner: Vec<_> = p.chunks_exact(2).step_by(2).flatten().copied().collect();
    let colors: Vec<_> = (0..inner.len() as u32 / 2).map(|i| i % 2).collect();
    let complement = coupled_alpha_complex(&inner, 2, &colors, f64::INFINITY, None).unwrap();
    let all_points =
        coupled_alpha_subset_x_and_all_points(&inner, 2, &colors, f64::INFINITY, None).unwrap();
    let mut labels: Vec<_> = colors.iter().copied().filter(|&c| c == 0).collect();
    labels.resize(labels.len() + colors.len(), 1);
    let inclusion = |k: &FlatSimplices, labels: &[u32]| {
        let row = chromatic_subcomplex_indices(k, labels, &[0]).unwrap();
        json!({"simplices":k.values.len(),"source":row.len(),"ranks":image_ranks(k,&row,0.6,0.7)})
    };
    let coupled = json!({"subset-x-and-complement":inclusion(&complement,&colors),"subset-x-and-all-points":inclusion(&all_points,&labels)});

    let nested =
        chromatic_alpha_layers(&cloud("sphere"), 3, &[0, 0, 1, 1, 2, 2], 3, 0.5, None).unwrap();
    let colors = [0, 0, 1, 2];
    let tetra =
        chromatic_alpha_complex(&cloud("tetrahedron"), 3, &colors, f64::INFINITY, None).unwrap();
    let selections: [&[u32]; 4] = [&[0, 1], &[0, 2], &[1, 2], &[0, 1, 2]];
    let h2 = selections.map(|selection| {
        let row = chromatic_subcomplex_indices(&tetra, &colors, selection).unwrap();
        let bars = diagram(
            &tetra,
            row.iter().map(|&i| (i as usize, tetra.values[i as usize])),
        );
        [2.8, 3.].map(|r| {
            bars.iter()
                .filter(|p| p.dim == 2 && p.birth <= r && r < p.death)
                .count()
        })
    });
    json!({"circles":circles,"coupled":coupled,"rows":nested.rows,"h2":h2})
}

fn main() {
    println!("{}", examples());
}

#[test]
fn published_example_results() {
    let expected: Value = serde_json::from_str(include_str!(
        "../../../test/fixtures/chromatic_alpha/examples.json"
    ))
    .unwrap();
    assert_eq!(examples(), expected);
}
