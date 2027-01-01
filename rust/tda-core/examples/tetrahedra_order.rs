//! The order of the tetrahedra on wasm32-unknown-unknown:
//! `test/tetrahedra_order.test.mjs` builds this module and compares it with
//! the digests that the Rust tests compare with theirs.
#[path = "../tests/alpha_native_common/mod.rs"]
mod alpha_native_common;
#[path = "../tests/support/small_inputs.rs"]
mod small_inputs;

use alpha_native_common::*;
use topolab_tda::alpha::weighted::alpha_cells;

const TETRAHEDRA: &str = include_str!("../tests/fixtures/triangulation/tetrahedra_order.tsv");
const RECORDED: &str = include_str!("../tests/fixtures/alpha_native/recorded_alpha_native.tsv");

/// The digest of line `line` of the fixture, computed.
#[no_mangle]
pub extern "C" fn tetrahedra_order(line: usize) -> u64 {
    let lines = rows(TETRAHEDRA);
    let (tag, name) = (lines[line][0], lines[line][1]);
    if tag == "small" {
        return small_inputs::order_digest();
    }
    let recorded = rows(RECORDED);
    let sphere = recorded.iter().find(|r| r[0] == "sphere").expect("a line");
    let mut inputs: Vec<(&str, Vec<f64>)> = clouds().into();
    inputs.extend(
        fast_inputs(&bits_list(sphere[1]))
            .into_iter()
            .map(|i| (i.name, i.coords)),
    );
    let (_, coords) = inputs.iter().find(|i| i.0 == name).expect("an input");
    cells_digests(&match tag {
        "cells" => alpha_cells(coords).expect("cells"),
        _ => duplicate_cells(coords),
    })
    .0
}
