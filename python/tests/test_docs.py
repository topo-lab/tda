"""The docs site's Python pages: every ```python block of
docs-site/src/content/docs runs against the installed package and prints
what its comments say, and the Python half of the API reference
(docs-site/src/tda-docs/reference/python.json, which
docs-site/scripts/gen-reference.mjs reads) is what
scripts/python_api_model.py makes from the installed package's signatures
and docstrings.

A comment after a ``print(…)`` on its line (``print(x)  # value``), or on
the line after it (``# value``), is the line that print writes. Every print
of a block has one. The signatures of the API reference are fenced ``py``,
not ``python``: they are not examples. Outside a checkout (the sdist, an installed wheel tested
alone) the tests skip; under ``TDA_REQUIRE_REPOSITORY=1`` they fail."""

from __future__ import annotations

import contextlib
import importlib.util
import io
import re
from pathlib import Path

import pytest

from conftest import REPO, _required, repository_file

DOCS = REPO / "docs-site" / "src" / "content" / "docs"
PRINT = re.compile(r"^\s*print\(")
FENCE = re.compile(r"^```python\s*$")


def python_blocks(text: str) -> list[tuple[int, str]]:
    """The ```python blocks of a page: (line of the first code line, code)."""
    lines = text.split("\n")
    out = []
    i = 0
    while i < len(lines):
        if FENCE.match(lines[i]):
            j = i + 1
            while j < len(lines) and lines[j] != "```":
                j += 1
            out.append((i + 2, "\n".join(lines[i + 1 : j])))
            i = j
        i += 1
    return out


def expected_prints(code: str) -> list[str]:
    """What each print of a block writes, from its comment."""
    lines = code.split("\n")
    out = []
    for k, line in enumerate(lines):
        if not PRINT.match(line):
            continue
        m = re.search(r"\)\s+# (.*)$", line)
        if m:
            out.append(m.group(1))
        elif k + 1 < len(lines) and lines[k + 1].strip().startswith("# "):
            out.append(lines[k + 1].strip()[2:])
        else:
            raise AssertionError(f"print without a comment saying what it prints: {line.strip()}")
    return out


def _cases() -> list:
    if not DOCS.is_dir():
        reason = "docs-site/ is not here: the test reads the docs pages, and python/ runs without them"
        if _required():
            return [pytest.param(None, id="docs")]
        return [pytest.param(None, marks=pytest.mark.skip(reason=reason), id="docs")]
    cases = []
    for page in sorted(DOCS.rglob("*.md*")):
        for line, code in python_blocks(page.read_text(encoding="utf-8")):
            rel = page.relative_to(DOCS).as_posix()
            cases.append(pytest.param((rel, line, code), id=f"{rel}:{line}"))
    return cases


@pytest.mark.parametrize("block", _cases())
def test_the_block_prints_its_comments(block: tuple[str, int, str]) -> None:
    assert block is not None, "docs-site/ is missing"
    page, line, code = block
    expected = expected_prints(code)
    assert expected, f"{page}:{line}: a block that prints nothing"
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        exec(compile(code, f"{page}:{line}", "exec"), {"__name__": "__docs__"})
    assert out.getvalue().splitlines() == expected


def test_the_guides_have_python_twins() -> None:
    """Every guide with a ```js block has a ```python block."""
    if not DOCS.is_dir():
        repository_file("docs-site/src/content/docs/index.md")
    for page in sorted((DOCS / "guides").glob("*.md*")):
        text = page.read_text(encoding="utf-8")
        js = len(re.findall(r"^```js\s*$", text, re.M))
        py = len(python_blocks(text))
        assert py >= js, f"{page.name}: {js} JavaScript blocks, {py} Python blocks"


def test_the_api_model_is_current() -> None:
    script = repository_file("scripts/python_api_model.py")
    model = repository_file("docs-site/src/tda-docs/reference/python.json")
    spec = importlib.util.spec_from_file_location("python_api_model", script)
    assert spec and spec.loader
    gen = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(gen)
    assert model.read_text(encoding="utf-8") == gen.render(), (
        "docs-site/src/tda-docs/reference/python.json is stale: run python scripts/python_api_model.py, "
        "then npm run reference in docs-site/"
    )


def test_no_docstring_keeps_a_placeholder() -> None:
    """The shared parameter descriptions are filled in on every Python
    version (3.13 compiles docstrings without their indentation)."""
    import topolab_tda as t

    for name in t.__all__:
        doc = getattr(t, name).__doc__ or ""
        assert "{persistence_parameters}" not in doc and "{representatives}" not in doc, name
