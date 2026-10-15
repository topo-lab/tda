// scripts/run_test_files.mjs fixture: every test passes, then the process
// exits with status 3 (a file whose process fails counts as failed).
import { test, after } from 'node:test';
test('passes', () => {});
after(() => { process.exitCode = 3; });
