//! The shipped Rust (tda-core, tda-core-c, ot-diagram, tda-wasm) calls no
//! libm function whose results differ between the targets: `exp`, `ln`,
//! `log`, `powf`, `hypot`, `cbrt`, `exp2`, `log2` and `cosh` of `f64` are
//! the platform's libm natively and compiler_builtins' libm on
//! wasm32-unknown-unknown, and those differ from Emscripten's musl (the
//! shipped module's) by an ulp on 0.1% to 13% of arguments (measured
//! 2026-10-16; research/rust-port-2026-10/18-musl-math.md). The engines call
//! musl-math instead. sin, cos, tan, atan2, log10, log1p, expm1, sinh, tanh,
//! asin, acos, atan and powi gave musl's bits on wasm32-unknown-unknown on
//! every argument tried and are not listed.
//!
//! Test code (`#[cfg(test)] mod … { … }` blocks and `tests.rs` files) is not
//! scanned.

use std::fs;
use std::path::{Path, PathBuf};

const CRATES: [&str; 4] = ["tda-core", "tda-core-c", "ot-diagram", "tda-wasm"];

const METHODS: [&str; 9] = [
    "exp", "ln", "log", "powf", "hypot", "cbrt", "exp2", "log2", "cosh",
];

/// Calls that stay, with the reason (the scan is textual and cannot see
/// types).
const ALLOWED: [(&str, &str, &str); 2] = [
    (
        "ot-diagram/src/util.rs",
        "x.ln()",
        "safe_ln, a verbatim copy of ot-core's; nothing in tda-wasm calls it",
    ),
    (
        "tda-core/src/coupled_alpha/mod.rs",
        "x.hypot(y)",
        "F128::hypot, the crate's software binary128 hypot (musl's hypotl), not f64's",
    ),
];

fn rust_files(dir: &Path, out: &mut Vec<PathBuf>) {
    for entry in fs::read_dir(dir).unwrap() {
        let path = entry.unwrap().path();
        if path.is_dir() {
            rust_files(&path, out);
        } else if path.extension().is_some_and(|e| e == "rs")
            && path.file_name().is_some_and(|n| n != "tests.rs")
        {
            out.push(path);
        }
    }
}

/// `text` without the bodies of `#[cfg(test)] mod name { … }` (braces
/// counted outside string literals and line comments).
fn without_test_modules(text: &str) -> String {
    let lines: Vec<&str> = text.lines().collect();
    let mut out = String::new();
    let mut i = 0;
    while i < lines.len() {
        let next = lines.get(i + 1).map(|l| l.trim_start()).unwrap_or("");
        if lines[i].trim() == "#[cfg(test)]"
            && next.starts_with("mod ")
            && next.trim_end().ends_with('{')
        {
            let mut depth = 0i64;
            i += 1;
            loop {
                depth += brace_balance(lines[i]);
                i += 1;
                if depth <= 0 || i >= lines.len() {
                    break;
                }
            }
            continue;
        }
        out.push_str(lines[i]);
        out.push('\n');
        i += 1;
    }
    out
}

fn brace_balance(line: &str) -> i64 {
    let (mut depth, mut in_str, mut esc) = (0, false, false);
    let bytes = line.as_bytes();
    for (k, &c) in bytes.iter().enumerate() {
        if in_str {
            match (esc, c) {
                (true, _) => esc = false,
                (false, b'\\') => esc = true,
                (false, b'"') => in_str = false,
                _ => {}
            }
            continue;
        }
        match c {
            b'/' if bytes.get(k + 1) == Some(&b'/') => break,
            b'"' => in_str = true,
            b'{' => depth += 1,
            b'}' => depth -= 1,
            _ => {}
        }
    }
    depth
}

#[test]
fn the_shipped_rust_takes_these_functions_from_musl_math() {
    let rust = Path::new(env!("CARGO_MANIFEST_DIR")).parent().unwrap();
    let mut found = Vec::new();
    let mut scanned = 0;
    for krate in CRATES {
        let mut files = Vec::new();
        rust_files(&rust.join(krate).join("src"), &mut files);
        for path in files {
            let rel = path
                .strip_prefix(rust)
                .unwrap()
                .to_string_lossy()
                .replace('\\', "/");
            let text = without_test_modules(&fs::read_to_string(&path).unwrap());
            scanned += 1;
            for (n, line) in text.lines().enumerate() {
                let code = line.split("//").next().unwrap();
                for m in METHODS {
                    let hit =
                        code.contains(&format!(".{m}(")) || code.contains(&format!("f64::{m}("));
                    let allowed = ALLOWED
                        .iter()
                        .any(|(f, l, _)| *f == rel && code.contains(l));
                    if hit && !allowed {
                        found.push(format!(
                            "{rel} (line {} of the non-test text): {}",
                            n + 1,
                            line.trim()
                        ));
                    }
                }
            }
        }
    }
    assert!(scanned > 50, "scanned {scanned} files");
    assert!(
        found.is_empty(),
        "platform libm calls; use musl_math:\n{}",
        found.join("\n")
    );
}

#[test]
fn the_scanner_skips_test_modules_only() {
    let text = "fn a() { x.exp() }\n#[cfg(test)]\nmod tests {\n    fn b() { let s = \"}\"; y.exp() }\n    mod inner {\n    }\n}\nfn c() { z.powf(2.0) }\n";
    let kept = without_test_modules(text);
    assert!(
        kept.contains("x.exp()") && kept.contains("z.powf(2.0)"),
        "{kept}"
    );
    assert!(!kept.contains("y.exp()"), "{kept}");
}
