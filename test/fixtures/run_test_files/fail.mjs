// scripts/run_test_files.mjs fixture: one test passes, one fails.
import { test } from 'node:test';
import assert from 'node:assert/strict';
test('passes', () => {});
test('fails', () => { assert.equal(1, 2); });
