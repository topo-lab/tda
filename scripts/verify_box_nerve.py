#!/usr/bin/env python3
"""Independent exhaustive nerve and earliest-birth oracle for live box output.

Reads [{result, maxDimension}, ...] from stdin. Uses interval intersections,
not our flag-expansion code. Certifies output against the returned geometry;
does not claim to independently solve the box-expansion optimization problem.
"""
import itertools
import json
import math
import sys


def verify(case):
    result, max_dimension = case["result"], case["maxDimension"]
    boxes = result["boxes"]
    assert len(boxes) == result["numSteps"] + 1
    count = result["vertices"]
    assert count > 0
    dimension = len(boxes[0][0]["lower"])
    expected = {}
    for step, current in enumerate(boxes):
        assert len(current) == count
        for i, box in enumerate(current):
            for axis in range(dimension):
                lo, hi = box["lower"][axis], box["upper"][axis]
                assert math.isfinite(lo) and math.isfinite(hi) and lo <= hi
                if step:
                    assert lo <= boxes[step-1][i]["lower"][axis]
                    assert hi >= boxes[step-1][i]["upper"][axis]
        for size in range(1, min(max_dimension + 1, count) + 1):
            for subset in itertools.combinations(range(count), size):
                intersects = all(max(current[v]["lower"][axis] for v in subset) <= min(current[v]["upper"][axis] for v in subset) for axis in range(dimension))
                if intersects and subset not in expected:
                    expected[subset] = step * result["stepSize"]
    actual = {tuple(sorted(s["vertices"])): s["filtration"] for s in result["simplices"]}
    assert len(actual) == len(result["simplices"]), "duplicate simplices"
    assert actual.keys() == expected.keys(), f"nerve mismatch: missing {expected.keys()-actual.keys()}, extra {actual.keys()-expected.keys()}"
    for simplex, birth in expected.items():
        assert actual[simplex] == birth, f"wrong earliest birth for {simplex}: {actual[simplex]} vs {birth}"
    return len(expected)


if __name__ == "__main__":
    cases = json.load(sys.stdin)
    assert cases, "no cases: refusing an empty success"
    total = sum(verify(case) for case in cases)
    print(json.dumps({"cases":len(cases),"simplices":total,"status":"passed"}))
