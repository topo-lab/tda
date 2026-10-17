//! Report 36 re-record evidence: for the k-fold builds whose complex changed, whether
//! the builder's output equals the perturbed exact enumeration (complex and
//! value bits) and, at k = 1, whether its tetrahedra are a regular
//! triangulation of the input in exact arithmetic.
mod exact_reference;
use std::collections::HashMap;
use tda_core::kfold::{kfold_cover_complex_3d_brute_force, kfold_cover_complex_3d_with_cap};

#[test]
fn kfold_evidence() {
    let path = format!(
        "{}/tests/fixtures/kfold/cpp_builder.tsv",
        env!("CARGO_MANIFEST_DIR")
    );
    let text = std::fs::read_to_string(&path).unwrap();
    let mut clouds: HashMap<usize, Vec<f64>> = HashMap::new();
    for line in text.lines().filter(|l| !l.starts_with('#')) {
        let f: Vec<&str> = line.splitn(10, '\t').collect();
        if f[0] == "cloud" {
            let coords: Vec<f64> = f
                .get(3)
                .map_or("", |s| s)
                .split(' ')
                .filter(|s| !s.is_empty())
                .map(|s| f64::from_bits(u64::from_str_radix(s, 16).unwrap()))
                .collect();
            clouds.insert(f[1].parse().unwrap(), coords);
        }
    }
    for (cloud, k, cap) in [
        (29usize, 1, 128),
        (44, 1, 128),
        (44, 2, 128),
        (44, 3, 128),
        (45, 3, 128),
        (46, 1, 128),
        (63, 1, 128),
        (62, 2, 128),
        (63, 2, 128),
        (62, 3, 128),
        (63, 3, 128),
        (70, 1, 128),
        (70, 2, 128),
        (70, 3, 128),
        (70, 4, 128),
        (71, 1, 128),
        (71, 2, 128),
        (71, 3, 128),
        (71, 4, 128),
        (436, 2, 128),
        (436, 3, 128),
        (437, 2, 128),
        (437, 3, 128),
        (438, 2, 128),
        (438, 3, 128),
        (439, 2, 128),
        (439, 3, 128),
    ] {
        let c = &clouds[&cloud];
        let built = kfold_cover_complex_3d_with_cap(c, k, f64::INFINITY, 3, cap).unwrap();
        let brute = kfold_cover_complex_3d_brute_force(c, k, f64::INFINITY, 3).unwrap();
        let same = built.offsets == brute.offsets
            && built.vertices == brute.vertices
            && built.mosaic_vertices == brute.mosaic_vertices
            && built
                .values
                .iter()
                .map(|x| x.to_bits())
                .eq(brute.values.iter().map(|x| x.to_bits()));
        let mut regular = String::from("-");
        if k == 1 {
            let n = c.len() / 3;
            let rows: Vec<f64> = c
                .chunks_exact(3)
                .flat_map(|p| [p[0], p[1], p[2], 0.0])
                .collect();
            let mut cells = Vec::new();
            for s in 0..built.len() {
                let vs = &built.vertices[built.offsets[s] as usize..built.offsets[s + 1] as usize];
                if vs.len() == 4 {
                    let mut t: Vec<u32> = vs
                        .iter()
                        .map(|&v| built.mosaic_vertices[v as usize] as u32)
                        .collect();
                    // orient positively
                    let p = |i: u32| {
                        [
                            c[3 * i as usize],
                            c[3 * i as usize + 1],
                            c[3 * i as usize + 2],
                        ]
                    };
                    let o = tda_core::triangulation::predicates::orient3d(
                        &p(t[0]),
                        &p(t[1]),
                        &p(t[2]),
                        &p(t[3]),
                    );
                    if o < 0 {
                        t.swap(0, 1);
                    }
                    cells.extend(t);
                }
            }
            let mut hidden = vec![true; n];
            for &v in &cells {
                hidden[v as usize] = false;
            }
            regular = match exact_reference::check_regular(&rows, 3, &cells, &hidden) {
                Ok(()) => "regular".into(),
                Err(e) => format!("NOT regular: {}", &e[..e.len().min(80)]),
            };
        }
        assert!(
            same || (k == 1 && regular == "regular"),
            "cloud {cloud} k={k} neither the exact enumeration nor certified regular"
        );
        println!("EVID cloud {cloud} k {k} cap {cap}: equals the exact enumeration {same}; k=1 tetrahedra {regular}");
    }
}
