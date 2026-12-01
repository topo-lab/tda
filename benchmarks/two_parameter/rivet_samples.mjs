#!/usr/bin/env node
/**
 * RIVET's own sample input files, read by both programs: every input file
 * under `src/data` and `src/test/output_test/test_data` of RIVET's
 * repository, read at run time from TWO_PARAMETER_TOOLS/rivet (none is
 * copied into this repository), in degrees 0 and 1, and with no degree at
 * all when the file sets `--homology`. RIVET's Betti numbers
 * (`rivet_console <file> --betti -H <degree>`) are compared with
 * `bigradedBetti(rivetPresentation(text, { degree }))`, grade by grade to a
 * relative 2e-6.
 *
 *     node benchmarks/two_parameter/rivet_samples.mjs [part of a path]
 *
 * Every run of this package is a child process of its own, so that a module
 * refused as too large for WebAssembly memory does not stop the run; RIVET
 * writes its output to a file, which is read line by line (its table of
 * dimensions can take hundreds of megabytes). Each run is classified:
 *
 *   agree            the same Betti numbers.
 *   agree, 7 digits  different on a point cloud, the same when both programs
 *                    read the metric space of the points with every distance
 *                    rounded to 7 significant digits (a `metric` or
 *                    `metric_fn` file written here): RIVET computes the
 *                    distances of a point cloud to 7 significant digits.
 *   RIVET failed     RIVET stopped without a result (a crash, a refusal or
 *                    the timeout). For a bifiltration with one grade a
 *                    simplex, RIVET is run again on the FIRep of the same
 *                    module (the cells of dimensions d + 1, d and d − 1 and
 *                    their boundaries), and its result compared with ours.
 *   we refuse        this package refuses the file, and RIVET does not: it
 *                    gives a result, or runs into the time or memory limit
 *                    or crashes. A `metric` file is also read as
 *                    `metric_fn` by both programs, and the results
 *                    compared.
 *   both refuse      both programs refuse the file (RIVET stops with an
 *                    error message).
 *   too large        this package refuses the module as too large for
 *                    WebAssembly memory; RIVET is not run.
 *   differ           anything else; the script then exits with status 1.
 *
 * Needs `npm run build` and TWO_PARAMETER_TOOLS, the folder that holds
 * rivet/build/rivet_console and RIVET's sources in rivet/src. RIVET_TIMEOUT
 * sets RIVET's time limit per run in seconds (default 1800), RIVET_MEMORY its
 * memory limit in GiB of resident size (default 40; RIVET 1.1.0 needs 30 for
 * circle_data_600pts_codensity.txt in degree 1). Scratch files go
 * to `work/` beside this file (git-ignored) or WORK.
 */
import { execFileSync, spawn } from 'node:child_process';
import { closeSync, createReadStream, mkdirSync, openSync, readdirSync, readFileSync, statSync, writeFileSync } from 'node:fs';
import { createInterface } from 'node:readline';
import { dirname, join, relative } from 'node:path';
import { fileURLToPath } from 'node:url';

const self = fileURLToPath(import.meta.url);
const here = dirname(self);
const dist = join(here, '..', '..', 'dist', 'index.js');

/** ξ₀, ξ₁, ξ₂ as sorted [x, y, multiplicity], grades equal to 2e-6 merged. */
const near = (a, b) => Math.abs(a - b) <= 2e-6 * Math.max(1, Math.abs(a), Math.abs(b));
function merged(v) {
  v.sort((p, q) => p[0] - q[0] || p[1] - q[1]);
  const out = [];
  for (const [x, y, m] of v) {
    const same = out.find((g) => near(g[0], x) && near(g[1], y));
    if (same) same[2] += m;
    else out.push([x, y, m]);
  }
  return out;
}

// A child: this package's Betti numbers of one file, as JSON on stdout.
if (process.argv[2] === '--ours') {
  const { load, rivetPresentation, bigradedBetti } = await import(dist);
  await load();
  const [file, degree] = process.argv.slice(3);
  const text = readFileSync(file, 'utf8');
  const start = performance.now();
  let result;
  try {
    const b = bigradedBetti(rivetPresentation(text, degree === 'file' ? undefined : { degree: Number(degree) }));
    const betti = [b.b0, b.b1, b.b2].map((g) => {
      const v = [];
      for (let i = 0; i < g.length; i += 2) v.push([g[i], g[i + 1], 1]);
      return merged(v);
    });
    result = { betti, seconds: (performance.now() - start) / 1000 };
  } catch (e) {
    result = { error: `${e.name}: ${e.message}`, tooLarge: e.code === 'TOO_LARGE' };
  }
  process.stdout.write(JSON.stringify(result));
  process.exit(0);
}

const tools = process.env.TWO_PARAMETER_TOOLS;
if (!tools) throw new Error('set TWO_PARAMETER_TOOLS to the folder with rivet/build/rivet_console and rivet/src');
const rivetBin = join(tools, 'rivet', 'build', 'rivet_console');
const src = join(tools, 'rivet', 'src');
// One folder per run: two runs at once would otherwise read each other's RIVET output.
const work = join(process.env.WORK ?? join(here, 'work'), `run-${process.pid}`);
mkdirSync(work, { recursive: true });
const timeout = Number(process.env.RIVET_TIMEOUT ?? 1800);
const memory = Number(process.env.RIVET_MEMORY ?? 40);
const only = process.argv[2] ?? '';
const { load, parseRivetInput } = await import(dist);
await load();

/** The input files: everything under the two folders but pictures, scripts and citation lists. */
function inputs() {
  const files = [];
  const walk = (dir) => {
    for (const name of readdirSync(dir).sort()) {
      const path = join(dir, name);
      if (statSync(path).isDirectory()) walk(path);
      else if (!/\.(png|py)$/.test(name) && !/citations/.test(name)) files.push(path);
    }
  };
  walk(join(src, 'data'));
  walk(join(src, 'test', 'output_test', 'test_data'));
  return files.filter((f) => relative(src, f).includes(only));
}

/** A number RIVET prints: an integer or a fraction p/q. */
function rational(s) {
  const [p, q] = s.split('/');
  return Number(p) / (q === undefined ? 1 : Number(q));
}

/**
 * RIVET on `args`, its standard output to the file `out`, stopped past the
 * time limit or the memory limit (its resident size, read every second).
 */
function run(args, out) {
  return new Promise((resolve) => {
    const fd = openSync(out, 'w');
    const child = spawn(rivetBin, args, { stdio: ['ignore', fd, 'pipe'] });
    const start = performance.now();
    let stderr = '';
    let stopped = null;
    child.stderr.on('data', (d) => {
      if (stderr.length < 8192) stderr += d;
    });
    const watch = setInterval(() => {
      if (performance.now() - start > timeout * 1000) stopped = `stopped after ${timeout} s`;
      else {
        try {
          const kib = Number(execFileSync('ps', ['-o', 'rss=', '-p', String(child.pid)], { encoding: 'utf8' }).trim());
          if (kib > memory * 2 ** 20) stopped = `stopped at ${memory} GiB of memory`;
        } catch {
          // The process has just ended.
        }
      }
      if (stopped) child.kill('SIGKILL');
    }, 1000);
    child.on('close', (code, signal) => {
      clearInterval(watch);
      closeSync(fd);
      resolve({ code, signal, stderr, stopped, seconds: (performance.now() - start) / 1000 });
    });
  });
}

/**
 * RIVET's Betti numbers of one file: { betti, seconds }, or { failed,
 * refused }, `refused` when RIVET stopped with an error message of its own.
 */
async function rivet(file, degree) {
  const out = join(work, 'rivet-out.txt');
  const args = [file, '--betti', ...(degree === 'file' ? [] : ['-H', String(degree)])];
  const r = await run(args, out);
  if (r.stopped || r.code !== 0) {
    // RIVET's own errors: "terminating due to uncaught exception of type InputError: line 1: ...".
    const error = r.stopped ? null : /uncaught exception of type ([^\n]{0,120})/.exec(r.stderr);
    const refused = error !== null;
    const why = r.stopped ?? (r.signal ?? `exit ${r.code}`);
    const message = refused ? `: ${error[1]}` : '';
    return { failed: `${why}${message} after ${r.seconds.toFixed(0)} s`, refused };
  }
  const seconds = r.seconds;
  const xs = [];
  const ys = [];
  const xi = [[], [], []];
  let section = null;
  for await (const raw of createInterface({ input: createReadStream(out), crlfDelay: Infinity })) {
    const line = raw.trim();
    const tag = /^xi_([012]):$/.exec(line);
    if (line === 'x-grades' || line === 'y-grades') section = line[0];
    else if (tag) section = Number(tag[1]);
    else if (line === '' || !/^[-(\d]/.test(line)) section = typeof section === 'number' ? section : null;
    else if (section === 'x') xs.push(rational(line));
    else if (section === 'y') ys.push(rational(line));
    else if (typeof section === 'number' && line.startsWith('(')) {
      const [a, b, m] = line.slice(1, -1).split(',').map(Number);
      xi[section].push([xs[a], ys[b], m]);
    }
  }
  return { betti: xi.map(merged), seconds };
}

/** This package's Betti numbers of one file, in a child process. */
function ours(file, degree) {
  try {
    const out = execFileSync(process.execPath, [self, '--ours', file, String(degree)], {
      encoding: 'utf8',
      stdio: ['ignore', 'pipe', 'pipe'],
      maxBuffer: 1 << 30,
      timeout: timeout * 1000
    });
    return JSON.parse(out);
  } catch (e) {
    return { error: `the child process failed: ${e.code ?? e.signal ?? e.status}` };
  }
}

/** The Betti numbers of both programs equal, grade by grade to 2e-6. */
function equal(a, b) {
  return a.every((xi, k) => xi.length === b[k].length && xi.every((g) => {
    const h = b[k].find((h) => near(g[0], h[0]) && near(g[1], h[1]));
    return h !== undefined && h[2] === g[2];
  }));
}

const counts = (betti) => betti.map((xi) => xi.reduce((s, g) => s + g[2], 0)).join('/');
const flagLines = (text) => text.split(/\r?\n/).filter((l) => /^\s*--/.test(l) && !/^\s*--datatype\b/.test(l));

/** The metric space of a point cloud file, every distance rounded to 7 significant digits. */
function rounded(text) {
  const r = parseRivetInput(text);
  const { coords, d } = r.points;
  const n = coords.length / d;
  const rows = [];
  for (let i = 0; i + 1 < n; i++) {
    const row = [];
    for (let j = i + 1; j < n; j++) {
      let s = 0;
      for (let k = 0; k < d; k++) {
        const t = coords[i * d + k] - coords[j * d + k];
        s += t * t;
      }
      row.push(String(Number(Math.sqrt(s).toPrecision(7))));
    }
    rows.push(row.join(' '));
  }
  const values = r.values === undefined ? [] : [Array.from(r.values, String).join(' ')];
  const datatype = r.values === undefined ? 'metric' : 'metric_fn';
  return [`--datatype ${datatype}`, ...flagLines(text), ...values, ...rows].join('\n') + '\n';
}

/** The FIRep C(d+1) -> C(d) -> C(d-1) of a bifiltration file with one grade a simplex, or undefined. */
function firep(text, degree) {
  const b = parseRivetInput(text).bifiltration;
  if (b === undefined || b.gradeOffsets !== undefined) return undefined;
  const index = new Int32Array(b.dims.length);
  const of = [[], [], []];
  for (let c = 0; c < b.dims.length; c++) {
    const k = b.dims[c] - degree + 1;
    if (k >= 0 && k <= 2) {
      index[c] = of[2 - k].length;
      of[2 - k].push(c);
    }
  }
  const line = (c, low) =>
    `${b.grades[2 * c]} ${b.grades[2 * c + 1]} ;` +
    (low ? '' : ` ${Array.from(b.facets.subarray(b.offsets[c], b.offsets[c + 1]), (f) => index[f]).join(' ')}`);
  return [
    '--datatype firep',
    `${of[0].length} ${of[1].length} ${of[2].length}`,
    ...of[0].map((c) => line(c, false)),
    ...of[1].map((c) => line(c, degree === 0))
  ].join('\n') + '\n';
}

/** Both programs on a variant file: whether they agree, and the counts. */
async function both(name, text, degree) {
  const path = join(work, name);
  writeFileSync(path, text);
  const [a, b] = [await rivet(path, degree), ours(path, degree)];
  if (!a.betti || !b.betti) return { agree: false, note: `${name}: ${a.failed ?? b.error}` };
  return { agree: equal(a.betti, b.betti), note: `${name}: RIVET ${counts(a.betti)}, ours ${counts(b.betti)}` };
}

const rows = [];
const files = inputs();
let runs = 0;
for (const file of files) {
  const text = readFileSync(file, 'utf8');
  const degrees = [0, 1, ...(/^\s*--homology\b/m.test(text) ? ['file'] : [])];
  for (const degree of degrees) {
    runs++;
    const row = { file: relative(src, file), degree: degree === 'file' ? '(file)' : `H${degree}` };
    const b = ours(file, degree);
    let a = { failed: 'not run' };
    if (b.tooLarge) {
      row.class = 'too large';
      row.note = b.error;
    } else {
      a = await rivet(file, degree);
      if (a.betti && b.betti) {
        if (equal(a.betti, b.betti)) row.class = 'agree';
        else if (/^\s*--datatype\s+points/m.test(text) || !/^\s*--datatype/m.test(text)) {
          const v = await both('rounded.txt', rounded(text), degree);
          row.class = v.agree ? 'agree, 7 digits' : 'differ';
          row.note = v.note;
        } else row.class = 'differ';
      } else if (b.betti) {
        row.class = 'RIVET failed';
        row.note = a.failed;
        const f = firep(text, degree);
        if (f !== undefined) {
          const path = join(work, 'firep.txt');
          writeFileSync(path, f);
          const c = await rivet(path, 0);
          row.firep = c.betti !== undefined && equal(c.betti, b.betti);
          row.note += `; through a FIRep: ${c.betti ? `RIVET ${counts(c.betti)}, ${row.firep ? 'agree' : 'differ'}` : c.failed}`;
        }
      } else if (!a.refused) {
        row.class = 'we refuse';
        row.note = a.betti ? b.error : `${b.error}; RIVET ${a.failed}`;
        if (/^\s*--datatype\s+metric\s*$/m.test(text)) {
          const v = await both('metric_fn.txt', text.replace(/^(\s*--datatype\s+)metric\s*$/m, '$1metric_fn'), degree);
          row.metricFn = v.agree;
          row.note += `; read as metric_fn: ${v.agree ? 'agree' : 'differ'} (${v.note.replace(/^metric_fn.txt: /, '')})`;
        }
      } else {
        row.class = 'both refuse';
        row.note = `RIVET ${a.failed}; ours ${b.error}`;
      }
    }
    row.rivet = a.betti ? counts(a.betti) : '-';
    row.ours = b.betti ? counts(b.betti) : '-';
    row.rivetSeconds = a.seconds;
    row.oursSeconds = b.seconds;
    rows.push(row);
    const s = (x) => (x === undefined ? '-' : x.toFixed(1));
    console.log(
      [row.file, row.degree, row.class, row.rivet, row.ours, s(row.rivetSeconds), s(row.oursSeconds), row.note ?? ''].join(' | ')
    );
  }
}

const by = (c) => rows.filter((r) => r.class === c);
const differ = by('differ').length;
console.log(
  `rivet_samples: ${runs} runs of ${files.length} files: ${by('agree').length} agree, ` +
    `${by('agree, 7 digits').length} agree with the distances rounded to 7 significant digits, ` +
    `${by('RIVET failed').length} RIVET failed (${by('RIVET failed').filter((r) => r.firep).length} agree through a FIRep), ` +
    `${by('we refuse').length} refused by us and not by RIVET (${by('we refuse').filter((r) => r.metricFn).length} agree read as metric_fn), ` +
    `${by('both refuse').length} refused by both, ${by('too large').length} too large for WebAssembly; ${differ} differ`
);
process.exit(differ === 0 ? 0 : 1);
