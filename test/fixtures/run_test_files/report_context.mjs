// scripts/run_test_files.mjs fixture: prints the NODE_TEST_CONTEXT it sees
// (a child that inherits "child-v8" would write v8 frames, not a report).
import { test } from 'node:test';
test('context', () => { console.log(`NODE_TEST_CONTEXT=${process.env.NODE_TEST_CONTEXT ?? '(unset)'}`); });
