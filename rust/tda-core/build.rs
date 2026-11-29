//! `tda_repository_tests` for the crate's own tests, in a checkout of the
//! repository only: the unit tests that also run the repository's recorded
//! corpora (`triangulation::geogram_recorded`) need files outside the
//! published crate. This script is not in the crate's `include` list, so the
//! published crate has no build script and never sets the cfg (Cargo.toml
//! declares it for `unexpected_cfgs`).
fn main() {
    println!("cargo::rerun-if-changed=build.rs");
    let corpus = std::path::Path::new("tests/triangulation_geogram.rs");
    if corpus.exists() {
        println!("cargo::rerun-if-changed=tests/triangulation_geogram.rs");
        println!("cargo::rustc-cfg=tda_repository_tests");
    }
}
