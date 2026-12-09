/**
 * Builds the test app (test/browser/app, with checks.mjs and encode.mjs
 * beside it) with each bundler, from a consumer directory whose
 * node_modules/@topolab/tda is the unpacked tarball. Nothing here reads
 * the source tree of the package.
 *
 * Each builder gets the app directory (entry `main.js` or `negative.js`) and
 * the output directory, and returns the files it wrote. How each finds the
 * wasm files:
 *  - Vite and webpack see `new URL('./tda.wasm', import.meta.url)` in the
 *    package's dist/load.js, copy the file into the output with a hashed
 *    name and rewrite the URL.
 *  - esbuild does not: it leaves the expression as it is, and in a bundle
 *    `import.meta.url` is the bundle's own URL, so the wasm files must be
 *    next to the bundle. This builder copies them there, which is what
 *    esbuild users do; `copyWasm: false` leaves them out (the negative test).
 */
import { copyFile, cp, mkdir, readdir, rm, writeFile } from 'node:fs/promises';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';

const TDA_WASM = ['dist/tda.wasm', 'dist/ladder/tda_ladder_bg.wasm'];

const page = (script, { module }) => `<!doctype html>
<html lang="en">
<head><meta charset="utf-8"><title>topolab TDA bundled</title></head>
<body>
<script ${module ? 'type="module"' : 'defer'} src="./${script}"></script>
</body>
</html>
`;

async function listFiles(dir, base = dir) {
  const out = [];
  for (const e of await readdir(dir, { withFileTypes: true })) {
    const p = join(dir, e.name);
    if (e.isDirectory()) out.push(...await listFiles(p, base));
    else out.push(p.slice(base.length + 1));
  }
  return out.sort();
}

export const builders = {
  async vite({ appDir, outDir, entry }) {
    const { build, version } = await import('vite');
    await rm(outDir, { recursive: true, force: true });
    const html = join(appDir, `${entry}.vite.html`);
    await writeFile(html, page(entry, { module: true }));
    // Vite warns when a module of the package is externalized for the browser.
    // Rolldown's timing diagnostics depend on the machine running the gate.
    const warnings = [];
    await build({
      root: appDir,
      configFile: false,
      logLevel: 'warn',
      customLogger: { info() {}, warn: (m) => warnings.push(m), warnOnce: (m) => warnings.push(m), error: (m) => warnings.push(m), clearScreen() {}, hasErrorLogged: () => false, hasWarned: false },
      // Relative URLs: the page is served below a path, not at the root.
      base: './',
      build: {
        outDir,
        emptyOutDir: true,
        minify: true,
        rolldownOptions: { input: html, checks: { bundlerTimings: false } }
      }
    });
    if (warnings.length) throw new Error(`vite warned: ${warnings.join(' | ')}`);
    await copyFile(join(outDir, `${entry}.vite.html`), join(outDir, 'index.html'));
    await rm(join(outDir, `${entry}.vite.html`));
    return { bundler: `vite ${version}`, files: await listFiles(outDir) };
  },

  async esbuild({ appDir, outDir, entry, packageDir, copyWasm = true }) {
    const esbuild = await import('esbuild');
    await rm(outDir, { recursive: true, force: true });
    await mkdir(outDir, { recursive: true });
    await esbuild.build({
      absWorkingDir: appDir,
      entryPoints: { [entry.replace(/\.js$/, '')]: join(appDir, entry) },
      bundle: true,
      format: 'esm',
      target: 'es2022',
      minify: true,
      outdir: outDir,
      logLevel: 'warning'
    });
    await writeFile(join(outDir, 'index.html'), page(entry, { module: true }));
    if (copyWasm) {
      // Next to the bundle, under the names the package's code looks for:
      // new URL('./tda.wasm', import.meta.url) and new URL('./ladder/tda_ladder_bg.wasm', import.meta.url).
      await mkdir(join(outDir, 'ladder'), { recursive: true });
      await copyFile(join(packageDir, 'dist/tda.wasm'), join(outDir, 'tda.wasm'));
      await copyFile(join(packageDir, 'dist/ladder/tda_ladder_bg.wasm'), join(outDir, 'ladder/tda_ladder_bg.wasm'));
    }
    return { bundler: `esbuild ${esbuild.version}`, files: await listFiles(outDir) };
  },

  async webpack({ appDir, outDir, entry }) {
    const { default: webpack } = await import('webpack');
    await rm(outDir, { recursive: true, force: true });
    const compiler = webpack({
      mode: 'production',
      context: appDir,
      entry: { [entry.replace(/\.js$/, '')]: `./${entry}` },
      target: 'web',
      output: { path: outDir, filename: '[name].js', publicPath: 'auto', clean: true },
      performance: { hints: false },
      stats: 'errors-warnings'
    });
    const stats = await new Promise((resolve, reject) => {
      compiler.run((err, s) => { compiler.close(() => (err ? reject(err) : resolve(s))); });
    });
    if (stats.hasErrors() || stats.hasWarnings()) throw new Error(`webpack: ${stats.toString({ all: false, errors: true, warnings: true })}`);
    await writeFile(join(outDir, 'index.html'), page(entry, { module: false }));
    return { bundler: `webpack ${webpack.version}`, files: await listFiles(outDir) };
  }
};

export const APP_SOURCES = ['main.js', 'negative.js', 'index.html', 'direct.html'];
export const HERE = dirname(fileURLToPath(import.meta.url));
export { cp, TDA_WASM };
