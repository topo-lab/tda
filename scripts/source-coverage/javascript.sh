#!/bin/bash
set -euo pipefail
out=$1
here="$PWD/scripts/source-coverage"
npm run coverage > "$out/node.log" 2>&1
cp coverage/ts/coverage-final.json "$out/ts.json"
cp coverage/ts/coverage-summary.json "$out/ts-summary.json"
# Negative CLI tests must never write to the checkout under test.
temp="$out/cli"
mkdir -p "$temp/scripts"
cp -R src MANUAL.md tsconfig.json "$temp/"
cp scripts/{f64_lane_reads,gen-api-reference,run_test_files}.mjs "$temp/scripts/"
cp test/tools/tool-errors.test.mjs "$temp/"
ln -s "$PWD/node_modules" "$temp/node_modules"
(
 cd "$temp"
 node_modules/.bin/c8 --reporter=json --reports-dir=report node scripts/run_test_files.mjs tool-errors.test.mjs > "$out/cli.log" 2>&1
 cp report/coverage-final.json "$out/cli-only.json"
 python3 "$here/cli_profiles.py" "$temp"
 node_modules/.bin/c8 report --reporter=json --reports-dir=report --temp-directory=report/tmp
 cp report/coverage-final.json "$out/cli.json"
)
