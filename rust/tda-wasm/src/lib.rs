//! wasm-bindgen module over [`tda_core`] and [`ot_diagram`]: the shadow of
//! the Emscripten module (see README.md). Not shipped.

#![forbid(unsafe_code)]

use wasm_bindgen::prelude::*;

/// The package version this module was built as (package.json's).
#[wasm_bindgen]
pub fn version() -> String {
    env!("TDA_WASM_VERSION").to_string()
}
