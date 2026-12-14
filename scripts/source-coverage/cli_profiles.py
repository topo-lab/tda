"""Replay c8's own V8 merge on byte-identical scripts in the CLI fixture.

A standalone subprocess may record only an enclosing range when a branch
always runs. Let c8 split it using the other executions of the same code.
The original report and V8 files stay intact. No counters are synthesized.
"""
import json
import sys
from pathlib import Path

root = Path(__file__).resolve().parents[2]
fixture = Path(sys.argv[1]).resolve()
scripts = ["f64_lane_reads.mjs", "gen-api-reference.mjs", "run_test_files.mjs"]
urls = {}
for script in scripts:
    source = root / "scripts" / script
    copy = fixture / "scripts" / script
    if source.read_bytes() != copy.read_bytes():
        raise ValueError(f"CLI copy differs for {script}")
    urls[source.as_uri()] = copy.as_uri()
for profile in (root / "coverage/ts/tmp").glob("*.json"):
    data = json.loads(profile.read_bytes())
    matches = []
    for result in data.get("result", []):
        if result["url"] in urls:
            result["url"] = urls[result["url"]]
            matches.append(result)
    if matches:
        dest = fixture / "report/tmp" / ("coverage-original-" + profile.name)
        with dest.open("x") as stream:
            json.dump({"result": matches}, stream)
