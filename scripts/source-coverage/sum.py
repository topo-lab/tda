from decode import decode
import json, sys, gzip, subprocess, os, hashlib
from pathlib import Path
from collections import Counter

out = Path(os.environ["PROFILE_OUT"])
archive = Path(sys.argv[1])
for tag in ["main", "ladder"]:
    total = {}
    manifest = []
    key = None
    for path in sorted(out.glob(tag + "-*.json")):
        meta = json.loads(path.read_text())
        assert meta["code"] == 0
        data = path.with_suffix(".bin").read_bytes()
        values = list(decode(tag, bytes(meta["lo"]) + data))
        keys = [(n, h, len(v)) for n, h, v in values]
        if key is None:
            key = keys
        assert keys == key
        manifest.append(
            dict(
                meta,
                sha256=hashlib.sha256(data).hexdigest(),
                hits=sum(sum(v) for n, h, v in values),
            )
        )
        for name, h, hits in values:
            arr = total.setdefault((name, h), [0] * len(hits))
            for i, v in enumerate(hits):
                arr[i] += v
    print(
        tag,
        len(manifest),
        "instances",
        len(total),
        "records",
        sum(m["hits"] for m in manifest),
        "increments",
    )
    if not total:
        continue
    (archive / (tag + "-instances.json")).write_text(
        json.dumps(manifest, indent=2) + "\n"
    )
    with open(tag + ".txt", "w") as f:
        for (n, h), v in total.items():
            print(n, h, len(v), *v, sep="\n", end="\n\n", file=f)
    llvm = Path(os.environ["LLVM"])
    subprocess.run(
        [
            llvm / "llvm-profdata",
            "merge",
            "-sparse",
            tag + ".txt",
            "-o",
            tag + ".profdata",
        ],
        check=True,
    )
    data = subprocess.check_output(
        [
            llvm / "llvm-cov",
            "export",
            tag + ".wasm",
            "-instr-profile",
            tag + ".profdata",
        ]
    )
    with gzip.open(archive / (tag + ".json.gz"), "wb") as f:
        f.write(data)
    for e in json.loads(data)["data"][0]["files"]:
        print(
            e["filename"].split("/src/")[-1],
            *[
                str(e["summary"][k]["covered"]) + "/" + str(e["summary"][k]["count"])
                for k in ("lines", "regions", "functions")
            ],
        )
    for ext in (".map", ".wasm", ".txt"):
        with gzip.open(archive / (tag + ext + ".gz"), "wb") as f:
            f.write(Path(tag + ext).read_bytes())
