#!/usr/bin/env node
/**
 * rust/ot-diagram holds verbatim copies of ot-wasm's crates/ot-core/src files
 * that compute the distances between persistence diagrams, so that
 * `diagramWasserstein` and `diagramBottleneck` of @topolab/tda-wasm and of
 * @topolab/ot-wasm run the same code (decision u1 of the 2026-10 API review).
 * rust/ot-diagram/UPSTREAM.json records the ot-wasm commit and the SHA-256 of
 * each copied file.
 *
 *   node scripts/sync-ot-diagram.mjs --check
 *       exit 1 unless every copy matches its recorded hash (npm test and CI);
 *   node scripts/sync-ot-diagram.mjs --compare <ot-wasm checkout> [--ref <git ref>]
 *       exit 1 unless every copy equals ot-core's file at <ref> (default
 *       origin/main): the drift check, run where ot-wasm is checked out;
 *   node scripts/sync-ot-diagram.mjs --from <ot-wasm checkout> [--ref <git ref>]
 *       copy ot-core's files at <ref> and record the commit and the hashes.
 */
import { execFileSync } from 'node:child_process';
import { createHash } from 'node:crypto';
import { readFileSync, writeFileSync, mkdirSync } from 'node:fs';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';

const ROOT = join(dirname(fileURLToPath(import.meta.url)), '..');
const CRATE = join(ROOT, 'rust', 'ot-diagram');
const UPSTREAM = join(CRATE, 'UPSTREAM.json');
/** The files copied, as paths under ot-core's src/ and this crate's src/. */
export const FILES = ['error.rs', 'util.rs', 'emd.rs', 'emd/assignment.rs', 'persistence.rs'];

const sha256 = (text) => createHash('sha256').update(text).digest('hex');

/** Each copy's problem against the record, or [] when all match. */
export function check() {
  const record = JSON.parse(readFileSync(UPSTREAM, 'utf8'));
  const problems = [];
  for (const file of FILES) {
    const want = record.files[file];
    const got = sha256(readFileSync(join(CRATE, 'src', file)));
    if (want !== got) problems.push(`rust/ot-diagram/src/${file}: SHA-256 ${got}, recorded ${want}`);
  }
  for (const file of Object.keys(record.files)) {
    if (!FILES.includes(file)) problems.push(`UPSTREAM.json records ${file}, which is not copied`);
  }
  return problems;
}

function upstream(checkout, ref) {
  const git = (...args) => execFileSync('git', ['-C', checkout, ...args], { encoding: 'utf8', maxBuffer: 1 << 26 });
  const commit = git('rev-parse', ref).trim();
  const files = Object.fromEntries(FILES.map((f) => [f, git('show', `${commit}:crates/ot-core/src/${f}`)]));
  return { commit, files };
}

const args = process.argv.slice(2);
const at = (flag) => {
  const i = args.indexOf(flag);
  return i >= 0 ? args[i + 1] : undefined;
};
if (fileURLToPath(import.meta.url) === process.argv[1]) {
  const ref = at('--ref') ?? 'origin/main';
  if (args.includes('--check')) {
    const problems = check();
    for (const p of problems) console.error(p);
    if (problems.length) {
      console.error('rust/ot-diagram differs from the recorded ot-core files; copy them again with --from');
      process.exit(1);
    }
    console.log(`rust/ot-diagram: ${FILES.length} files match UPSTREAM.json`);
  } else if (at('--compare')) {
    const { commit, files } = upstream(at('--compare'), ref);
    const differ = FILES.filter((f) => readFileSync(join(CRATE, 'src', f), 'utf8') !== files[f]);
    if (differ.length) {
      console.error(`ot-core at ${commit} differs in: ${differ.join(', ')}; run --from to copy it`);
      process.exit(1);
    }
    console.log(`rust/ot-diagram equals ot-core at ${commit}`);
  } else if (at('--from')) {
    const { commit, files } = upstream(at('--from'), ref);
    for (const f of FILES) {
      mkdirSync(dirname(join(CRATE, 'src', f)), { recursive: true });
      writeFileSync(join(CRATE, 'src', f), files[f]);
    }
    const record = {
      repository: 'https://github.com/topo-lab/ot-wasm',
      commit,
      path: 'crates/ot-core/src',
      files: Object.fromEntries(FILES.map((f) => [f, sha256(files[f])]))
    };
    writeFileSync(UPSTREAM, JSON.stringify(record, null, 2) + '\n');
    console.log(`copied ${FILES.length} files of ot-core at ${commit}`);
  } else {
    console.error('usage: sync-ot-diagram.mjs --check | --compare <ot-wasm checkout> [--ref R] | --from <ot-wasm checkout> [--ref R]');
    process.exit(2);
  }
}
