// scripts/run_test_files.mjs fixture: two passing tests, one skipped.
import { test } from 'node:test';
test('one', () => {});
test('two', async () => { await new Promise((r) => setTimeout(r, Number(process.env.FIXTURE_DELAY_MS ?? 0))); });
test('skipped', { skip: true }, () => {});
