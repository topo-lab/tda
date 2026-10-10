#!/usr/bin/env python3
"""Dionysus F2 zigzag barcodes with genuine removals and reinsertions.

Every event has a distinct integer time (the operation index), eliminating
simultaneous-event ordering conventions. Filtered comparisons map these same
indices to arbitrary monotone event values. Only reference outputs are stored.
"""
import argparse
import itertools
import json
import math
from importlib.metadata import version
from pathlib import Path
import random

import dionysus as d


def generate():
    rng = random.Random(20261004)
    cases = []
    for trial in range(24):
        n = 4 + trial % 3
        universe = [s for size in range(1, 4) for s in itertools.combinations(range(n), size)]
        ids = {s:i for i,s in enumerate(universe)}
        active = set()
        events = []
        times = {s:[] for s in universe}
        for index in range(80):
            insertable = [s for s in universe if s not in active and
                          all(s[:j]+s[j+1:] in active for j in range(len(s))) ]
            # Vertices have empty boundary, so no empty simplex is needed.
            insertable += [s for s in universe if len(s)==1 and s not in active]
            removable = [s for s in active if not any(set(s)<set(t) for t in active)]
            insert = bool(insertable) and (not removable or rng.random()<.65)
            s = rng.choice(insertable if insert else sorted(removable))
            if insert: active.add(s)
            else: active.remove(s)
            times[s].append(index)
            events.append({"op_type":0 if insert else 1,"cell_id":ids[s],
                           "dimension":len(s)-1,"filtration":index,
                           "boundary":[] if len(s)==1 or not insert else [ids[s[:j]+s[j+1:]] for j in range(len(s))]})
        used = [s for s in universe if times[s]]
        _, diagrams, _ = d.zigzag_homology_persistence(d.Filtration(used), [times[s] for s in used], prime=2)
        bars = [{"dimension":dim,"birth_index":int(p.birth),"death_index":-1 if math.isinf(p.death) else int(p.death)}
                for dim, diagram in enumerate(diagrams) for p in diagram]
        bars.sort(key=lambda p:(p['dimension'],p['birth_index'],p['death_index']))
        cases.append({"name":f"removal-reinsertion-{trial}","operations":events,"bars":bars})
    return {"oracle":"Dionysus zigzag_homology_persistence", "dionysus":version('dionysus'),"seed":20261004,"cases":cases}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=Path(__file__).resolve().parents[1]/'test/fixtures/python_zigzag.json')
    args=parser.parse_args()
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(generate(),separators=(',',':'),allow_nan=False)+'\n')
    print(args.output)
