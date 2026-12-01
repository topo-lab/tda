#!/usr/bin/env python3
"""Generate the docs site's Python API reference from the installed package.

Imports ``topolab_tda``, ``topolab_tda.ladder`` and ``topolab_tda.experimental``
as installed (a wheel, or the sdist built), takes every name of each module's
``__all__``, and writes one Markdown page,
docs-site/src/content/docs/python/api.md: per module, the functions grouped as
the npm API reference groups them (scripts/gen-api-reference.mjs), each with
its signature and its numpydoc docstring, then the classes with their fields.
A name of ``__all__`` that no group lists, or one listed twice, is an error,
so a new export forces a decision about where it belongs.

Docstring citations (``[1]`` with a ``References`` section linking
https://topolab.ai/tda/docs/references/#slug) become the site's ``[@slug]``
citations, numbered per page by the site.

    python scripts/gen_python_api_reference.py          write the page
    python scripts/gen_python_api_reference.py --check  exit 1 if it is stale

python/tests/test_docs.py fails when the committed page differs from what
this script produces from the installed package.
"""

from __future__ import annotations

import dataclasses
import importlib
import inspect
import re
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent
PAGE = ROOT / "docs-site" / "src" / "content" / "docs" / "python" / "api.md"

#: The modules, and their names grouped as the npm API reference groups its
#: entry points' functions (snake_case), then the classes.
MODULES: list[dict[str, Any]] = [
    {
        "module": "topolab_tda",
        "npm": "@topolab/tda",
        "groups": [
            {
                "title": "Version",
                "blurb": "Nothing to load: the compiled module is imported with the package.",
                "names": ["version"],
            },
            {"title": "Point clouds and objects", "names": ["point_cloud", "materialize", "flatten"]},
            {
                "title": "Complexes",
                "blurb": (
                    "Each returns a filtered complex as arrays with the scale its values measure (`Complex`), "
                    "simplices in the documented order: value, then dimension, then lexicographic on the "
                    "increasing vertex lists, each simplex listing its vertices in increasing order. Read the "
                    "scale before comparing values across builders."
                ),
                "names": [
                    "rips_complex",
                    "cech_complex",
                    "delaunay_cech_complex",
                    "alpha_complex",
                    "coupled_alpha_complex",
                    "witness_complex",
                    "k_fold_cover_complex",
                    "ellipsoid_rips_complex",
                    "ellipsoid_cech_complex",
                    "wing_complex",
                    "box_filtration",
                    "cubical_complex",
                ],
            },
            {"title": "Shapes for drawing", "names": ["ellipsoids", "wings"]},
            {
                "title": "Persistence",
                "blurb": (
                    "Each returns a diagram `Diagram(pairs, scale, coeff)`, `pairs[k]` the pairs of Hₖ as an "
                    "`(n, 2)` array of `(birth, death)` rows, essential classes with `death = inf`. A builder's "
                    "`…_persistence` function builds and reduces in one call and takes the builder's options "
                    "plus `coeff`, `complex` and `min_persistence`."
                ),
                "names": [
                    "persistence",
                    "rips_persistence",
                    "cech_persistence",
                    "alpha_persistence",
                    "k_fold_cover_persistence",
                    "ellipsoid_rips_persistence",
                    "ellipsoid_cech_persistence",
                    "wing_persistence",
                    "box_filtration_persistence",
                    "cubical_persistence",
                    "zigzag_persistence",
                    "insert_op",
                    "remove_op",
                    "vineyard",
                    "cubical_vineyard",
                    "rips_vineyard",
                    "volume_optimal_cycles",
                ],
            },
            {
                "title": "Reading diagrams",
                "blurb": (
                    "Functions of one diagram, or of one homology dimension's pairs (`D.pairs[k]`), and the "
                    "distances between two diagrams of one dimension."
                ),
                "names": [
                    "betti_numbers",
                    "betti_curve",
                    "persistence_landscape",
                    "persistence_image",
                    "diagram_wasserstein",
                    "diagram_bottleneck",
                ],
            },
            {
                "title": "Two-parameter persistence",
                "blurb": (
                    "Persistent homology over two parameters at once, over Z/2. A module is carried by its "
                    "minimal presentation (`Presentation`): `function_rips_presentation`, "
                    "`degree_rips_presentation`, `bifiltration_presentation` and `firep_presentation` compute "
                    "one; `bigraded_betti` and `fibered_barcode` read it, and `coarsen_presentation` coarsens it "
                    "onto a grid as RIVET does. `parse_rivet_input` reads a RIVET input file and "
                    "`rivet_presentation` computes its module. The augmented arrangement, for many barcodes "
                    "along lines, is `augmented_arrangement` in `topolab_tda.experimental`."
                ),
                "names": [
                    "function_rips_presentation",
                    "degree_rips_presentation",
                    "bifiltration_presentation",
                    "bigraded_betti",
                    "fibered_barcode",
                    "coarsen_presentation",
                    "firep_presentation",
                    "parse_rivet_input",
                    "rivet_presentation",
                ],
            },
            {
                "title": "Types",
                "blurb": (
                    "The results are frozen dataclasses of NumPy arrays, numbers and strings, with the npm "
                    "package's fields in snake_case; the inputs that are not plain arrays are dataclasses too."
                ),
                "classes": True,
            },
        ],
    },
    {
        "module": "topolab_tda.ladder",
        "npm": "@topolab/tda/ladder",
        "groups": [
            {"title": "Version", "names": ["version"]},
            {
                "title": "Ladder filtrations",
                "names": [
                    "rips_thinning_ladder",
                    "flatten_ladder_filtration",
                    "interval_approximation",
                    "connected_persistence_diagram",
                    "interval_name",
                    "decompose_cl4",
                    "course_rank",
                    "cl4_catalogue",
                    "cln_catalogue",
                ],
            },
            {"title": "Types", "classes": True, "skip": ["PointCloud"]},
        ],
    },
    {
        "module": "topolab_tda.experimental",
        "npm": "@topolab/tda/experimental",
        "groups": [
            {
                "title": "Prepared complexes and the augmented arrangement",
                "blurb": (
                    "Experimental: may change or go away in any release. Each handle holds native memory until "
                    "its `with` block ends, `dispose()` is called, or it is collected."
                ),
                "names": ["prepare_complex", "augmented_arrangement"],
            },
            {"title": "Types", "classes": True},
        ],
    },
]

#: The type aliases of ``__all__``: their definition and what they mean
#: (an alias carries no docstring at run time).
ALIASES = {
    "Scale": (
        'Literal["edge_length", "radius", "squared_radius", "squared_relaxation", "epsilon", "growth_radius", "value"]',
        "The quantity a filtration's values measure, carried by every complex and diagram: `'edge_length'` (an edge "
        "length, twice a ball radius: Rips, ellipsoid Rips), `'radius'` (Čech, Delaunay–Čech, ellipsoid Čech), "
        "`'squared_radius'` (alpha, coupled alpha, k-fold cover; negative at weighted vertices), "
        "`'squared_relaxation'` (witness), `'epsilon'` (wing), `'growth_radius'` (box filtration), `'value'` (the "
        "caller's own values: cubical complexes, a complex the caller builds, zigzags).",
    ),
    "WingNormalSource": (
        'Literal["supplied", "osculating", "tangent", "isolated"]',
        "Where the normal of a wing (`WingGeometry.normal_source`) comes from.",
    ),
    "ZigzagOp": ("Union[InsertOp, RemoveOp]", "One operation of a zigzag, as `insert_op` and `remove_op` make them."),
}

INTRO = """\
---
title: API reference (Python)
description: Every function and class of the Python package topolab-tda, from its docstrings.
---

Every name of `topolab_tda`, `topolab_tda.ladder` and `topolab_tda.experimental`, generated from the
package's docstrings by `scripts/gen_python_api_reference.py`. The functions are grouped as in the
[JavaScript API reference](/api/js/); [Getting started (Python)](/python/getting-started/) gives the
conventions they share.
"""

# ---------------------------------------------------------------------------
# Signatures
# ---------------------------------------------------------------------------


def _annotation(a: Any) -> str:
    if isinstance(a, str):
        return a
    if isinstance(a, type):
        return a.__qualname__
    return re.sub(r"\btyping\.|\bcollections\.abc\.", "", repr(a))


def _signature(name: str, f: Any) -> str:
    sig = inspect.signature(f)
    parts: list[str] = []
    star = False
    for p in sig.parameters.values():
        if p.kind is p.KEYWORD_ONLY and not star:
            parts.append("*")
            star = True
        text = p.name
        if p.kind is p.VAR_POSITIONAL:
            text, star = f"*{p.name}", True
        elif p.kind is p.VAR_KEYWORD:
            text = f"**{p.name}"
        if p.annotation is not p.empty:
            text += f": {_annotation(p.annotation)}"
        if p.default is not p.empty:
            text += f" = {p.default!r}" if p.annotation is not p.empty else f"={p.default!r}"
        parts.append(text)
    ret = f" -> {_annotation(sig.return_annotation)}" if sig.return_annotation is not sig.empty else ""
    one = f"def {name}({', '.join(parts)}){ret}"
    if len(one) <= 100:
        return one
    body = "".join(f"    {p},\n" for p in parts)
    return f"def {name}(\n{body}){ret}"


# ---------------------------------------------------------------------------
# Docstrings
# ---------------------------------------------------------------------------

REF = re.compile(r"^\[(\d+)\]\s.*?https://topolab\.ai/tda/docs/references/#([\w-]+)", re.S)


def _sections(doc: str) -> list[tuple[str, list[str]]]:
    """The docstring cut at its numpydoc section headers: [(title, lines)],
    the first title ''."""
    lines = doc.splitlines()
    out: list[tuple[str, list[str]]] = [("", [])]
    i = 0
    while i < len(lines):
        if i + 1 < len(lines) and lines[i].strip() and re.fullmatch(r"-{3,}", lines[i + 1].strip()):
            out.append((lines[i].strip(), []))
            i += 2
            continue
        out[-1][1].append(lines[i])
        i += 1
    return out


def _references(lines: list[str]) -> dict[str, str]:
    """``{'1': slug}`` from a References section."""
    refs: dict[str, str] = {}
    entries = re.split(r"\n(?=\[\d+\])", "\n".join(lines).strip())
    for e in entries:
        m = REF.match(e.strip())
        if not m:
            raise ValueError(f"a reference without a link to the References page: {e!r}")
        refs[m.group(1)] = m.group(2)
    return refs


def _inline(text: str, refs: dict[str, str]) -> str:
    text = text.replace("``", "`")
    if not refs:
        return text
    # [n] outside code spans: the n-th reference of the docstring (or of its module).
    parts = text.split("`")
    for i in range(0, len(parts), 2):
        parts[i] = re.sub(r"\[(\d+)\]", lambda m: f"[@{refs[m.group(1)]}]" if m.group(1) in refs else m.group(0), parts[i])
    return "`".join(parts)


def _paragraphs(lines: list[str], refs: dict[str, str]) -> str:
    """Prose: paragraphs joined on one line; indented blocks kept as code."""
    out: list[str] = []
    block: list[str] = []

    def flush() -> None:
        if block:
            out.append(_inline(" ".join(s.strip() for s in block), refs))
            block.clear()

    for line in lines:
        if not line.strip():
            flush()
        elif re.match(r"^\s*[-*] ", line) and block and not re.match(r"^\s*[-*] ", block[0]):
            flush()
            block.append(line)
        elif re.match(r"^\s*[-*] ", line):
            flush()
            block.append(line)
        else:
            block.append(line)
    flush()
    return "\n\n".join(out)


def _entries(lines: list[str], refs: dict[str, str], typed: bool) -> str:
    """A Parameters, Returns or Raises section as a list: each entry a line at
    the margin, its description indented below it."""
    items: list[tuple[str, list[str]]] = []
    for line in lines:
        if not line.strip():
            if items:
                items[-1][1].append("")
            continue
        if not line.startswith(" "):
            items.append((line.strip(), []))
        else:
            items[-1][1].append(line.strip())
    out = []
    for head, body in items:
        desc = _inline(" ".join(s for s in body if s), refs)
        names = ", ".join(f"`{h.strip()}`" for h in head.split(",")) if not typed else f"`{head}`"
        out.append(f"- {names}: {desc}" if desc else f"- {names}")
    return "\n".join(out)


def _module_refs(obj: Any) -> dict[str, str]:
    """The References of the docstring of the module that defines ``obj``."""
    mod = sys.modules.get(getattr(obj, "__module__", "") or "")
    for title, lines in _sections(inspect.getdoc(mod) or "") if mod else []:
        if title == "References":
            return _references(lines)
    return {}


def _doc(obj: Any) -> str:
    doc = inspect.getdoc(obj) or ""
    sections = _sections(doc)
    refs = _module_refs(obj)
    for title, lines in sections:
        if title == "References":
            refs = _references(lines)
    out: list[str] = []
    for title, lines in sections:
        if title == "References":
            continue
        if title in ("Parameters", "Raises", "Returns", "Yields"):
            body = _entries(lines, refs, typed=title != "Parameters")
        else:
            body = _paragraphs(lines, refs)
        if not body.strip():
            continue
        out.append(f"**{title}**\n\n{body}" if title else body)
    return "\n\n".join(out)


# ---------------------------------------------------------------------------
# The page
# ---------------------------------------------------------------------------


def _function(name: str, f: Any) -> str:
    return f"### `{name}`\n\n```py\n{_signature(name, f)}\n```\n\n{_doc(f)}".rstrip()


def _class(name: str, cls: Any) -> str:
    parts = [f"### `{name}`"]
    if dataclasses.is_dataclass(cls):
        fields = []
        for fl in dataclasses.fields(cls):
            text = f"{fl.name}: {_annotation(fl.type)}"
            if fl.default is not dataclasses.MISSING:
                text += f" = {fl.default!r}"
            fields.append(f"    {text}")
        bases = [b.__name__ for b in cls.__bases__ if b is not object]
        head = f"class {name}({', '.join(bases)}):" if bases else f"class {name}:"
        parts.append(f"```py\n{head}\n" + ("\n".join(fields) if fields else "    ...") + "\n```")
    parts.append(_doc(cls))
    members = []
    for attr, value in cls.__dict__.items():
        if attr.startswith("_") and attr not in ("__enter__",):
            continue
        if attr == "__enter__":
            members.append("- `with` block: the handle is disposed when the block ends.")
        elif isinstance(value, property):
            members.append(f"- `{attr}` (property): {_inline(' '.join((inspect.getdoc(value) or '').split()), {})}")
        elif inspect.isfunction(value):
            sig = _signature(attr, value).replace("(self, ", "(").replace("(self)", "()")
            doc = _doc(value)
            members.append(f"- `{sig.removeprefix('def ')}`\n\n" + "\n".join(f"  {l}" if l else "" for l in doc.splitlines()))
    if members:
        parts.append("\n".join(members))
    return "\n\n".join(p for p in parts if p).rstrip()


def render() -> str:
    out = [INTRO]
    for spec in MODULES:
        mod = importlib.import_module(spec["module"])
        public = list(mod.__all__)
        seen: set[str] = set()
        short = {"topolab_tda": "", "topolab_tda.ladder": "Ladder: ", "topolab_tda.experimental": "Experimental: "}
        for k, group in enumerate(spec["groups"]):
            section = [f"## {short[spec['module']]}{group['title']}"]
            if k == 0:
                section.append(f"From `{spec['module']}`, the twin of `{spec['npm']}`.")
            if group.get("blurb"):
                section.append(group["blurb"])
            if group.get("classes"):
                names = [n for n in public if (isinstance(getattr(mod, n), type) or n in ALIASES) and n not in group.get("skip", [])]
                for n in names:
                    if n in seen:
                        raise SystemExit(f"{spec['module']}.{n} is listed twice")
                    seen.add(n)
                    if n in ALIASES:
                        value, meaning = ALIASES[n]
                        section.append(f"### `{n}`\n\n```py\n{n} = {value}\n```\n\n{meaning}")
                    else:
                        section.append(_class(n, getattr(mod, n)))
            else:
                for n in group["names"]:
                    if n not in public:
                        raise SystemExit(f"{spec['module']}.{n} is not in __all__")
                    if n in seen:
                        raise SystemExit(f"{spec['module']}.{n} is listed twice")
                    seen.add(n)
                    section.append(_function(n, getattr(mod, n)))
            out.append("\n\n".join(section))
        missing = [n for n in public if n not in seen and n not in sum((g.get("skip", []) for g in spec["groups"]), [])]
        if missing:
            raise SystemExit(f"{spec['module']}: in __all__ but in no group: {', '.join(missing)}")
    text = "\n\n".join(out).rstrip() + "\n"
    return re.sub(r"\n{3,}", "\n\n", text)


def main(argv: list[str]) -> int:
    text = render()
    if "--check" in argv:
        if not PAGE.is_file() or PAGE.read_text(encoding="utf-8") != text:
            print(f"{PAGE.relative_to(ROOT)} is stale: run python scripts/gen_python_api_reference.py", file=sys.stderr)
            return 1
        return 0
    PAGE.parent.mkdir(parents=True, exist_ok=True)
    PAGE.write_text(text, encoding="utf-8")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
