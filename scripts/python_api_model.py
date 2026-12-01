#!/usr/bin/env python3
"""The Python half of the docs site's API reference, read from the installed package.

Imports ``topolab_tda``, ``topolab_tda.ladder`` and ``topolab_tda.experimental``
as installed (a wheel, or the sdist built), takes every name of each module's
``__all__``, and writes docs-site/src/tda-docs/reference/python.json: per name,
its kind, its signature (``inspect.signature``), its parameters with their
defaults, and its numpydoc docstring cut into sections (the prose, Parameters,
Returns, Raises), the prose as Markdown; per class, its fields and members.
docs-site/scripts/gen-reference.mjs reads it, with the TypeScript declarations
of the npm package and the Rust mapping, and writes the one API reference.

Docstring citations (``[1]`` with a ``References`` section linking
https://topolab.ai/tda/docs/references/#slug) become the site's ``[@slug]``
citations, numbered per page by the site.

    python scripts/python_api_model.py          write python.json
    python scripts/python_api_model.py --check  exit 1 if it is stale

python/tests/test_docs.py fails when the committed file differs from what
this script produces from the installed package.
"""

from __future__ import annotations

import dataclasses
import importlib
import inspect
import json
import math
import re
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent
MODEL = ROOT / "docs-site" / "src" / "tda-docs" / "reference" / "python.json"

MODULES = ["topolab_tda", "topolab_tda.ladder", "topolab_tda.experimental"]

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

# ---------------------------------------------------------------------------
# Signatures
# ---------------------------------------------------------------------------


def _annotation(a: Any) -> str:
    if isinstance(a, str):
        return a
    if isinstance(a, type):
        return a.__qualname__
    return re.sub(r"\btyping\.|\bcollections\.abc\.", "", repr(a))


def _default(value: Any) -> str:
    if isinstance(value, float) and math.isinf(value):
        return "inf" if value > 0 else "-inf"
    return repr(value)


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
            text += f" = {_default(p.default)}" if p.annotation is not p.empty else f"={_default(p.default)}"
        parts.append(text)
    ret = f" -> {_annotation(sig.return_annotation)}" if sig.return_annotation is not sig.empty else ""
    one = f"def {name}({', '.join(parts)}){ret}"
    if len(one) <= 100:
        return one
    body = "".join(f"    {p},\n" for p in parts)
    return f"def {name}(\n{body}){ret}"


def _parameters(f: Any) -> list[dict[str, Any]]:
    kinds = {
        inspect.Parameter.POSITIONAL_ONLY: "positional",
        inspect.Parameter.POSITIONAL_OR_KEYWORD: "positional",
        inspect.Parameter.KEYWORD_ONLY: "keyword",
        inspect.Parameter.VAR_POSITIONAL: "var",
        inspect.Parameter.VAR_KEYWORD: "var",
    }
    out = []
    for p in inspect.signature(f).parameters.values():
        if p.name == "self":
            continue
        out.append(
            {
                "name": p.name,
                "kind": kinds[p.kind],
                "default": None if p.default is p.empty else _default(p.default),
                "annotation": None if p.annotation is p.empty else _annotation(p.annotation),
            }
        )
    return out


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
    """Prose: paragraphs joined on one line; list items kept apart."""
    out: list[str] = []
    block: list[str] = []

    def flush() -> None:
        if block:
            out.append(_inline(" ".join(s.strip() for s in block), refs))
            block.clear()

    for line in lines:
        if not line.strip():
            flush()
        elif re.match(r"^\s*[-*] ", line):
            flush()
            block.append(line)
        else:
            block.append(line)
    flush()
    return "\n\n".join(out)


def _entries(lines: list[str], refs: dict[str, str]) -> list[dict[str, str]]:
    """A Parameters, Returns or Raises section: each entry a line at the
    margin, its description indented below it."""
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
    return [{"head": head, "text": _inline(" ".join(s for s in body if s), refs)} for head, body in items]


def _module_refs(obj: Any) -> dict[str, str]:
    """The References of the docstring of the module that defines ``obj``."""
    mod = sys.modules.get(getattr(obj, "__module__", "") or "")
    for title, lines in _sections(inspect.getdoc(mod) or "") if mod else []:
        if title == "References":
            return _references(lines)
    return {}


def _doc(obj: Any) -> dict[str, Any]:
    """The docstring as {text, parameters, returns, raises, references}."""
    sections = _sections(inspect.getdoc(obj) or "")
    refs = _module_refs(obj)
    own: list[str] = []
    for title, lines in sections:
        if title == "References":
            refs = _references(lines)
            own = list(refs.values())
    out: dict[str, Any] = {"text": "", "parameters": {}, "returns": [], "raises": [], "references": own}
    for title, lines in sections:
        if title == "":
            out["text"] = _paragraphs(lines, refs)
        elif title == "Parameters":
            for e in _entries(lines, refs):
                for name in e["head"].split(","):
                    out["parameters"][name.strip()] = e["text"]
        elif title in ("Returns", "Raises"):
            out[title.lower()] = [{"type": e["head"], "text": e["text"]} for e in _entries(lines, refs)]
        elif title != "References":
            raise ValueError(f"{obj!r}: an unexpected docstring section {title!r}")
    return out


# ---------------------------------------------------------------------------
# The model
# ---------------------------------------------------------------------------


def _function(name: str, f: Any) -> dict[str, Any]:
    return {
        "name": name,
        "kind": "function",
        "signature": _signature(name, f),
        "params": _parameters(f),
        "doc": _doc(f),
    }


def _class(name: str, cls: Any) -> dict[str, Any]:
    entry: dict[str, Any] = {"name": name, "kind": "class", "doc": _doc(cls)}
    bases = [b.__name__ for b in cls.__bases__ if b is not object]
    if dataclasses.is_dataclass(cls):
        fields = []
        for fl in dataclasses.fields(cls):
            field = {"name": fl.name, "type": _annotation(fl.type)}
            if fl.default is not dataclasses.MISSING:
                field["default"] = _default(fl.default)
            fields.append(field)
        head = f"class {name}({', '.join(bases)}):" if bases else f"class {name}:"
        entry["signature"] = f"{head}\n" + ("\n".join(f"    {f['name']}: {f['type']}" + (f" = {f['default']}" if "default" in f else "") for f in fields) or "    ...")
        entry["fields"] = fields
    else:
        entry["signature"] = f"class {name}({', '.join(bases)}):" if bases else f"class {name}:"
        entry["fields"] = []
    members = []
    for attr, value in cls.__dict__.items():
        if attr == "__enter__":
            members.append({"name": "with", "kind": "with", "signature": "with", "text": "The handle is disposed when the block ends."})
        elif attr.startswith("_"):
            continue
        elif isinstance(value, property):
            text = _inline(" ".join((inspect.getdoc(value) or "").split()), {})
            members.append({"name": attr, "kind": "property", "signature": attr, "text": text})
        elif inspect.isfunction(value):
            sig = _signature(attr, value).replace("(self, ", "(").replace("(self)", "()").removeprefix("def ")
            doc = _doc(value)
            members.append({"name": attr, "kind": "method", "signature": sig, "params": _parameters(value), "doc": doc})
    entry["members"] = members
    return entry


def model() -> dict[str, Any]:
    out: dict[str, Any] = {"modules": []}
    for name in MODULES:
        mod = importlib.import_module(name)
        entries = []
        for n in mod.__all__:
            obj = getattr(mod, n)
            if n in ALIASES:
                value, meaning = ALIASES[n]
                entries.append({"name": n, "kind": "alias", "signature": f"{n} = {value}", "doc": {"text": meaning}})
            elif isinstance(obj, type):
                entries.append(_class(n, obj))
            elif callable(obj):
                entries.append(_function(n, obj))
            else:
                raise SystemExit(f"{name}.{n}: neither a function, a class nor a known alias")
        out["modules"].append({"module": name, "entries": entries})
    return out


def render() -> str:
    return json.dumps(model(), indent=1, ensure_ascii=False) + "\n"


def main(argv: list[str]) -> int:
    text = render()
    if "--check" in argv:
        if not MODEL.is_file() or MODEL.read_text(encoding="utf-8") != text:
            print(f"{MODEL.relative_to(ROOT)} is stale: run python scripts/python_api_model.py", file=sys.stderr)
            return 1
        return 0
    MODEL.parent.mkdir(parents=True, exist_ok=True)
    MODEL.write_text(text, encoding="utf-8")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
