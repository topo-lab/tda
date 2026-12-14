"""Reconcile a single gate clone's raw reports. Run only after all producers exit."""

from collections import Counter, defaultdict
from pathlib import Path
import csv, gzip, hashlib, json, subprocess, sys, re

if not __debug__:
    raise RuntimeError("coverage checks require asserts")
root = Path.cwd().resolve()
out = Path(sys.argv[1]).resolve()


def load(name):
    path = out / (name + ".json")
    with path.open("rb") if path.exists() else gzip.open(str(path) + ".gz") as stream:
        return json.load(stream)


def git(*args):
    return subprocess.check_output(["git", *args])


head = git("rev-parse", "HEAD").decode().strip()
assert head == (out / "head").read_text().strip()
digests = {}


def checked(path):
    canonical = path.resolve().relative_to(root).as_posix()
    if canonical not in digests:
        data = path.read_bytes()
        assert data == git("show", head + ":" + canonical), canonical
        digests[canonical] = hashlib.sha256(data).hexdigest()
    return canonical


scopes = {}
residual = defaultdict(lambda: [[], [], []])
events = []
versions = []


def record(tool, file, groups, raw):
    summary = scopes.setdefault(
        tool,
        dict(original=[[0, 0] for _ in range(3)], combined=[[0, 0] for _ in range(3)]),
    )
    for i, entries in enumerate(groups):
        counts = [sum(bool(hit) for key, hit, source in entries), len(entries)]
        if raw is not None:
            assert counts == raw[i], (tool, file, i, counts, raw[i])
        good = sum(bool(hit or source) for key, hit, source in entries)
        for label, hits in [("original", counts[0]), ("combined", good)]:
            summary[label][i][0] += hits
            summary[label][i][1] += counts[1]
        for key, hit, source in entries:
            if not hit:
                events.append(
                    (
                        tool,
                        file,
                        ["line", "region_or_branch", "function"][i],
                        key,
                        source or "-",
                    )
                )
                if not source:
                    residual[tool, file][i].append(key)


def span(r):
    return "%d:%d-%d:%d" % tuple(r[:4])


profiles = defaultdict(list)


def read_llvm(tag, primary):
    data = load(tag)["data"][0]
    table = {Path(f["filename"]): f["summary"] for f in data["files"]}
    if primary:
        assert all(f.is_relative_to(root) for f in table)
    groups = defaultdict(lambda: defaultdict(list))
    for fn in data["functions"]:
        owner = fn["regions"][0]
        file = Path(fn["filenames"][owner[5]])
        if primary and file not in table:
            continue
        if not file.is_relative_to(root):
            assert not primary
            continue
        path = checked(file)
        region = {}
        line = {}
        seen = Counter()
        for r in fn["regions"]:
            if r[7] != 0:
                continue
            assert Path(fn["filenames"][r[5]]) == file
            key = span(r)
            seen[key] += 1
            region[key, seen[key]] = r[4] > 0
            for n in range(r[0], r[2] + 1):
                line[n] = line.get(n, False) or r[4] > 0
        loc = span(owner)
        item = (line, region, {loc: fn["count"] > 0}, fn["name"], tag)
        profiles[path, loc].append(item)
        if primary:
            groups[file][loc].append(item)
    return table, groups


def best(items, k):
    # LLVM maximizes covered and count independently. For instance the
    # vineyard driver under cfg(test) has additional packed-offset checks.
    most = max(sum(item[k].values()) for item in items)
    width = max(len(item[k]) for item in items)
    leaders = sorted(
        (x for x in items if sum(x[k].values()) == most),
        key=lambda x: (-len(x[k]), x[3]),
    )
    if len(leaders[0][k]) == width:
        return leaders[0]
    # Preserve each coordinate and hit from the shorter map. Only add
    # coordinates present in the wider map, initially as misses. The same
    # witness lookup below must independently prove each extra execution.
    for leader in leaders:
        for wide in sorted(items, key=lambda x: x[3]):
            if len(wide[k]) != width or not leader[k].keys() <= wide[k].keys():
                continue
            baseline = list(wide)
            baseline[k] = {key: leader[k].get(key, False) for key in wide[k]}
            return tuple(baseline)
    raise ValueError(f"unmatched LLVM source maps for {leaders[0][3]} metric {k}")


def check_best():
    # A shorter instrumented copy executes more code. The copied count
    # must remain two until the additional coordinate gets a real witness.
    short = ({1: True, 2: True}, {}, {}, "ordinary", "rust")
    wide = ({1: False, 2: False, 3: True}, {}, {}, "extra", "rust")
    for copies in [[short, wide], [wide, short]]:
        base = best(copies, 0)
        assert base[0] == {1: True, 2: True, 3: False}
        assert witness(base, 0, 3, [short]) is None
        assert witness(base, 0, 3, copies) == "rust"
    assert wide[0][3] and 3 not in short[0]
    foreign = ({2: True, 3: False, 4: False}, {}, {}, "foreign", "rust")
    try:
        best([short, foreign], 0)
    except ValueError:
        return
    raise AssertionError("unrelated source coordinates must not be padded")


def witness(owner, k, key, candidates):
    for other in candidates:
        if not other[k].get(key):
            continue
        if k == 2 or tuple(other[1]) == tuple(owner[1]):
            return other[4]
        # A different target can enable different code. Require a unique matching
        # region with all four coordinates even for line evidence.
        for (span, index), hit in other[1].items():
            if (
                not hit
                or index != 1
                or (span, 1) not in owner[1]
                or (span, 2) in owner[1]
                or (span, 2) in other[1]
            ):
                continue
            if k == 1 and key == (span, 1):
                return other[4]
            if k == 0:
                a, _, b, _ = map(int, re.split("[-:]", span))
                if a <= key <= b:
                    return other[4]
    return None


def llvm():
    primary = {tag: read_llvm(tag, True) for tag in ["rust", "extension"]}
    for tag in [
        "transport",
        "oracle",
        "diagram_limits",
        "consumer",
        "optimized",
        "embedded",
        "core",
        "profile/main",
        "profile/ladder",
    ]:
        read_llvm(tag, False)
    for (file, loc), items in sorted(profiles.items()):
        if len(items) < 2:
            continue
        for lines, regions, functions, symbol, tag in items:
            if not functions[loc] or not all(regions.values()):
                versions.append(
                    (
                        file,
                        loc,
                        tag,
                        symbol,
                        "partial" if functions[loc] else "uncalled",
                        ",".join(str(n) for n, v in lines.items() if not v),
                        ",".join(f"{s}#{j}" for (s, j), v in regions.items() if not v),
                    )
                )
    for tag, (table, groups) in primary.items():
        for file, summary in table.items():
            counts = [
                [summary[k]["covered"], summary[k]["count"]]
                for k in ("lines", "regions", "functions")
            ]
            result = [[], [], []]
            for loc, items in groups[file].items():
                candidates = profiles[checked(file), loc]
                for k in range(3):
                    owner = best(items, k)
                    for key, hit in owner[k].items():
                        pos = f"{key[0]}#{key[1]}" if k == 1 else str(key)
                        result[k].append(
                            (
                                loc + "@" + pos,
                                hit,
                                None if hit else witness(owner, k, key, candidates),
                            )
                        )
            record(tag, str(file.relative_to(root)), result, counts)


def javascript():
    primary = load("ts")
    extras = defaultdict(list)
    # The mixed runs may divide a parent branch into smaller ranges. Check
    # both c8 maps, while accepting only exact coordinates in either one.
    for tag in ("cli-only", "cli"):
        for path, cov in load(tag).items():
            path = Path(path)
            if path.parent != out / "cli/scripts":
                continue
            ref = root / "scripts" / path.name
            checked(ref)
            assert path.read_bytes() == ref.read_bytes()
            assert cov["statementMap"] == primary[str(ref)]["statementMap"]
            extras[str(ref)].append((tag, cov))

    def counters(cov):
        lines = defaultdict(int)
        for i, n in cov["s"].items():
            l = cov["statementMap"][i]["start"]["line"]
            lines[l] = max(lines[l], n)
        branches = [
            (str(i) + "." + str(j), [b["type"], loc], cov["b"][i][j])
            for i, b in cov["branchMap"].items()
            for j, loc in enumerate(b["locations"])
        ]
        funcs = [(i, f, cov["f"][i]) for i, f in cov["fnMap"].items()]
        return [[(str(n), n, v) for n, v in lines.items()], branches, funcs]

    for path, cov in primary.items():
        name = str(Path(path).relative_to(root))
        data = counters(cov)
        extra = [(tag, counters(cov)) for tag, cov in extras[path]]
        groups = []

        def coords(records):
            return [(i, json.dumps(k, sort_keys=True), n) for i, k, n in records]

        for metric, rows in enumerate(data):
            a = coords(rows)
            counts = Counter(k for _, k, _ in a)
            positive = {}
            for tag, other in extra:
                b = coords(other[metric])
                freq = Counter(k for _, k, _ in b)
                for _, k, n in b:
                    if n and counts[k] == freq[k] == 1:
                        positive.setdefault(k, tag)
            groups.append([(i + "@" + k, n, positive.get(k)) for i, k, n in a])
        record("ts", name, groups, None)
    total = load("ts-summary")["total"]
    assert scopes["ts"]["original"] == [
        [total[k]["covered"], total[k]["total"]]
        for k in ("lines", "branches", "functions")
    ]


def python():
    data = load("python")
    for path, f in data["files"].items():
        groups = [
            [
                (str(n), hit, None)
                for hit, prefix in enumerate(["missing", "executed"])
                for n in f[prefix + "_" + metric]
            ]
            for metric in ("lines", "branches")
        ]
        groups.append(
            [
                (k, bool(d["executed_lines"]), None)
                for k, d in f["functions"].items()
                if k
            ]
        )
        record("python", path, groups, None)
    total = data["totals"]
    assert scopes["python"]["original"][:2] == [
        [total["covered_lines"], total["num_statements"]],
        [total["covered_branches"], total["num_branches"]],
    ]


def verify_runs():
    for name in [
        "workspace", "transport", "oracle", "diagram_limits",
        "consumer", "optimized", "embedded",
    ]:
        text = (out / (name + ".log")).read_text()
        tests = re.findall(
            r"test result: ok\. (\d+) passed; 0 failed; 0 ignored; 0 measured; 0 filtered out",
            text,
        )
        assert len(tests) == text.count("test result:") and sum(map(int, tests)) > 0, (
            name
        )
    for name in ["node", "cli", "profile/replay"]:
        text = (out / (name + ".log")).read_text()
        assert re.search(
            r"files \d+, failed 0; tests \d+, suites \d+, pass [1-9]\d*, fail 0, cancelled 0, skipped 0, todo 0",
            text,
        ), name
    for name in ["py3.10", "py3.14", "core"]:
        assert re.search(
            r"=+ [1-9]\d* passed in ", (out / (name + ".log")).read_text()
        ), name


def save(name, columns, rows):
    with (out / (name + ".tsv")).open("w") as stream:
        tab = csv.writer(stream, delimiter="\t", lineterminator="\n")
        tab.writerow(columns.split())
        tab.writerows(rows)


verify_runs()
check_best()
llvm()
javascript()
python()
save("witnesses", "scope file metric owner_and_location additional_profile", events)
save(
    "instantiations",
    "file owner profile symbol status missing_lines missing_regions",
    versions,
)
save("sources", "file sha256", sorted(digests.items()))
save(
    "residual",
    "lines regions_or_branches functions scope file",
    (
        [*map(len, groups), tool, file]
        for (tool, file), groups in sorted(
            residual.items(), key=lambda pair: -sum(map(len, pair[1]))
        )
    ),
)
complete = True
summary = []
for tag, entry in scopes.items():
    orig = entry["original"]
    hits = entry["combined"]
    assert all(
        d == old and n <= h <= d and d > 0 for (n, old), (h, d) in zip(orig, hits)
    )
    assert [d - n for n, d in hits] == [
        sum(len(g[i]) for (scope, _), g in residual.items() if scope == tag)
        for i in range(3)
    ]
    complete &= all(n == d for n, d in hits)
    summary.append(
        tag
        + "  "
        + ", ".join(
            f"{label} {n}/{d} ({n * 100 / d:.5f}%, original {orig[i][0]}/{d})"
            for i, ((n, d), label) in enumerate(
                zip(
                    hits,
                    [
                        "lines",
                        "regions" if tag in ("rust", "extension") else "branches",
                        "functions",
                    ],
                )
            )
        )
    )
summary.append(
    "All counters covered"
    if complete
    else "Merge held. See residual.tsv and witnesses.tsv."
)
(out / "report.json").write_text(
    json.dumps(dict(head=head, scopes=scopes, complete=complete), indent=2) + "\n"
)
(out / "summary.txt").write_text("\n".join(summary) + "\n")
print(*summary, sep="\n")
