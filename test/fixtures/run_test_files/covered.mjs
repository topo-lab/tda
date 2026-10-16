// scripts/run_test_files.mjs fixture: a passing test that runs code from
// covered_helper.mjs, so that a coverage tool wrapped around the runner can
// be checked for seeing that code.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { double } from './covered_helper.mjs';
test('covered', () => { assert.equal(double(21), 42); });
