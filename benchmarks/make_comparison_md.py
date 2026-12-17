"""
Generate RESULTS_COMPARISON.md from the three benchmark result JSONs.
Run after the three benchmark scripts, in whatever environment produced them
— the container (see run_in_container.sh) or the host directly. All three must
come from the same machine and the same session for the ratios to mean
anything; the header records the platform they were taken on.
"""

import json
import multiprocessing
import platform


def load(name):
    with open(name) as f:
        return json.load(f)


def ratio(wasm_ms, other_ms):
    """topolab TDA time as a multiple of the other package's time."""
    if other_ms <= 0:
        return 'n/a'
    return f'{wasm_ms / other_ms:.2f}x'


def fmt(ms):
    return f'{ms:,.2f}'


def main():
    wasm = load('benchmark_results_wasm.json')
    native = load('benchmark_results_native.json')
    ripser = load('benchmark_results_ripser.json')

    lines = []
    add = lines.append

    add('# topolab TDA vs native packages — comparative benchmark')
    add('')
    add(f'- Environment: {platform.platform()}, '
        f'{multiprocessing.cpu_count()} CPUs (all three packages ran here, '
        'back to back, in one session — identical hardware, kernel and libc)')
    add(f'- Date: {wasm["metadata"].get("date", "?")}')
    add(f'- topolab TDA: Node {wasm["metadata"].get("node", "?")}')
    build = wasm['metadata'].get('build')
    if build and build.get('engine') == 'wasm-bindgen':
        add(f'- topolab TDA build: {build.get("rust", "?")}, wasm-bindgen '
            f'{build.get("wasm_bindgen", "?")}, {build.get("wasm_opt", "?")}; '
            f'{build.get("sources", "?")}')
    elif build:
        # Builds before 2026-10-16 (Emscripten, scripts/build_ph.sh).
        add(f'- topolab TDA build: emsdk {build.get("emscripten", "?")}, '
            f'BUILD_MODE={build.get("build_mode", "?")}, '
            f'{build.get("cxx_standard", "?")}; GUDHI headers from '
            f'GUDHI {build.get("gudhi_version", build.get("gudhi_include_dir", "?"))}; '
            f'{build.get("geometry", "?")}')
    add(f'- Native: {native["metadata"]["package"]}, '
        f'Python {native["metadata"]["python"]}, '
        f'numpy {native["metadata"]["numpy"]}')
    add(f'- {ripser["metadata"]["package"]}')
    add(f'- Methodology: {wasm["metadata"]["warmup"]} warmup iterations, '
        f'median of {wasm["metadata"]["runs"]} measured runs, wall clock, '
        'single process. Datasets are bit-identical across packages '
        '(shared LCG, seed 42).')
    add('- Ratio column: topolab TDA time / other time '
        '(< 1.00x means topolab TDA is faster).')
    add('')

    # --- headline: cross-package end-to-end task ---
    add('## Rips persistence end-to-end (point cloud -> diagram)')
    add('')
    add('Threshold 2.0 over unit-square 2D points (complete graph; '
        'worst-case increase in simplex count). topolab TDA and GUDHI build the full '
        '2-skeleton simplex tree; ripser (maxdim=1, same H0/H1 output) works '
        'from implicit cofacets and never materializes the complex.')
    add('')
    add('| Points | topolab TDA (ms) | GUDHI native (ms) | vs GUDHI | '
        'ripser.py (ms) | vs ripser |')
    add('|---:|---:|---:|---:|---:|---:|')
    ripser_md1 = {r['n_points']: r for r in ripser['rips_end_to_end']
                  if r['maxdim'] == 1}
    native_e2e = {r['n_points']: r for r in native['rips_end_to_end']}
    for w in wasm['rips_end_to_end']:
        n = w['n_points']
        g = native_e2e[n]
        rp = ripser_md1[n]
        add(f'| {n} | {fmt(w["duration_ms"])} | {fmt(g["duration_ms"])} | '
            f'{ratio(w["duration_ms"], g["duration_ms"])} | '
            f'{fmt(rp["duration_ms"])} | '
            f'{ratio(w["duration_ms"], rp["duration_ms"])} |')
    add('')
    md2 = [r for r in ripser['rips_end_to_end'] if r['maxdim'] == 2]
    if md2:
        row = ', '.join(f'{r["n_points"]} pts: {fmt(r["duration_ms"])} ms'
                        for r in md2)
        add(f'ripser.py at maxdim=2 (computes H2 from tetrahedra — more work '
            f'than the 2-skeleton runs above): {row}.')
        add('')

    # --- per-operation wasm vs native GUDHI ---
    # A build with the Rust core linked (build_info "rust", 2026-10-05 on)
    # computes the Wasserstein distance exactly, as GUDHI does with POT; an
    # earlier build used Hera's auction at a 0.01 relative error.
    exact_wasserstein = bool((wasm['metadata'].get('build') or {}).get('rust'))
    sections = [
        ('rips_complex', 'Rips complex construction', 'n_points', 'points'),
        ('alpha_complex', 'Alpha complex construction (3D)', 'n_points', 'points'),
        ('cubical_complex', 'Cubical complex + persistence (2D image)',
         'image_size', ''),
        ('persistence', 'Persistence on pre-built complex', 'n_points', 'points'),
        ('bottleneck', 'Bottleneck distance (exact)', 'n_pairs', 'pairs'),
        *([('wasserstein', 'Wasserstein distance (q=2, exact on both sides)',
            'n_pairs', 'pairs')] if exact_wasserstein else []),
        ('betti_curve', 'Betti curve (5 filtration values)', 'n_points', 'points'),
        ('persistence_landscape', 'Persistence landscape (level 1, 100 pts)',
         'n_pairs', 'pairs'),
        ('persistence_image', 'Persistence image (20x20)', 'n_pairs', 'pairs'),
    ]
    add('## topolab TDA vs native GUDHI, per operation')
    add('')
    for key, title, size_key, unit in sections:
        wasm_rows = wasm.get(key, [])
        native_rows = {r[size_key]: r for r in native.get(key, [])}
        if not wasm_rows or not native_rows:
            continue
        add(f'### {title}')
        add('')
        add('| Size | topolab TDA (ms) | GUDHI native (ms) | Ratio |')
        add('|---:|---:|---:|---:|')
        for w in wasm_rows:
            size = w[size_key]
            g = native_rows.get(size)
            if g is None:
                continue
            label = f'{size} {unit}'.strip()
            add(f'| {label} | {fmt(w["duration_ms"])} | '
                f'{fmt(g["duration_ms"])} | '
                f'{ratio(w["duration_ms"], g["duration_ms"])} |')
        add('')

    # --- explicitly non-comparable ---
    if not exact_wasserstein:
        add('## Recorded but NOT comparable')
        add('')
        add('- **Wasserstein distance**: topolab TDA uses Hera\'s auction-based '
            'optimal transport at its default 0.01 relative-error tolerance; '
            'GUDHI uses POT exact optimal transport. Both approximate the same '
            'quantity, but one is an epsilon-approximation and the other is '
            'exact, so the timings are not a like-for-like comparison.')
        if native.get('wasserstein'):
            w_row = ', '.join(f'{r["n_pairs"]}: {fmt(r["duration_ms"])} ms'
                              for r in native['wasserstein'])
            v_row = ', '.join(f'{r["n_pairs"]}: {fmt(r["duration_ms"])} ms'
                              for r in wasm.get('wasserstein', []))
            add(f'  - GUDHI exact OT (pairs: ms) — {w_row}')
            add(f'  - topolab TDA Hera OT (pairs: ms) — {v_row}')
        add('')

    add('## Caveats')
    add('')
    add('- topolab TDA timings include JS<->WASM input/output conversion on '
        'every call; native timings operate on pre-built numpy arrays. The '
        '"persistence" and "betti curve" sections additionally rebuild the '
        'simplex tree inside the timer on the wasm side only. Both '
        'asymmetries favor native GUDHI.')
    add('- Landscape/image implementations differ in grid/weighting details '
        '(GUDHI representations vs topolab TDA); same parameters, but treat '
        'these rows as order-of-magnitude comparisons.')
    add('- Single-threaded throughout. topolab TDA builds alpha complexes in '
        'src/geom over its regular triangulations (the Geogram Delaunay PSM '
        'until 2026-10-15): exact predicates for the '
        'triangulation combinatorics, double-precision filtration values '
        '(no CGAL); GUDHI Python alpha complexes default to exact '
        'predicates.')
    add('')

    with open('RESULTS_COMPARISON.md', 'w') as f:
        f.write('\n'.join(lines))
    print('Wrote RESULTS_COMPARISON.md')


if __name__ == '__main__':
    main()
