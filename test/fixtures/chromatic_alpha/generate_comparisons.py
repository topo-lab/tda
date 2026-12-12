"""Record coupled alpha births from exact enumeration and chromatic_tda."""
import argparse
import json
from importlib.metadata import version
from pathlib import Path
import random
import sys

import numpy as np

dest = Path(__file__).parent
parser = argparse.ArgumentParser()
parser.add_argument("oracle", type=Path, help="Directory containing chromatic_oracle.py")
args = parser.parse_args()
sys.path.insert(0, str(args.oracle))
from chromatic_oracle import Cloud, build_definition
from chromatic_tda import ChromaticAlphaComplex


def record(points, colors, values):
    return dict(points=points.tolist(), colors=colors.tolist(),
                simplices=[[list(map(int, s)), float(v)] for s, v in sorted(values.items())])


rng = np.random.default_rng(125)
cases = []
for n in range(5, 15):
    p = rng.integers(-2048, 2049, (n, 2)) / 2048
    c = np.arange(n) % 2
    result = build_definition(Cloud(p, c), search="exact")
    cases.append(record(p, c, result.values))
(dest / "planar-rational.json").write_text(json.dumps(cases, separators=(",", ":")) + "\n")

random.seed(268)
np.random.seed(268)
p = rng.uniform(-1, 1, (150, 2))
c = rng.permutation(np.arange(len(p)) % 2)
filtration = ChromaticAlphaComplex(p, c.tolist()).weight_function()
case = record(p, c, {tuple(sorted(s)): r*r for s, r in filtration.items()})
case["chromatic_tda"] = version("chromatic_tda")
(dest / "chromatic-tda.json").write_text(json.dumps(case, separators=(",", ":")) + "\n")
