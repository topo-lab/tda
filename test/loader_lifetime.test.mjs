import { execFileSync } from 'node:child_process';
import { test } from 'node:test';
import { fileURLToPath } from 'node:url';

for (const api of ['root', 'ladder']) {
  for (const mode of ['success', 'failure', 'cancellation']) {
    test(`release_source_on_settle: ${api} ${mode}`, () => {
      execFileSync(process.execPath, ['--expose-gc', fileURLToPath(new URL('./loader_lifetime.mjs', import.meta.url)), api, mode]);
    });
  }
}
