//! The package version (package.json's), returned by `version()`, as
//! scripts/build_ph.sh passes it to the Emscripten module (TDA_WASM_VERSION).
fn main() {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../../package.json");
    println!("cargo:rerun-if-changed={path}");
    let json = std::fs::read_to_string(path).expect("package.json two levels above rust/tda-wasm");
    let version = json
        .lines()
        .find_map(|l| l.strip_prefix("  \"version\": \""))
        .and_then(|rest| rest.split('"').next())
        .expect("a top-level \"version\" in package.json");
    println!("cargo:rustc-env=TDA_WASM_VERSION={version}");
}
