"""The README's first computation and its two-parameter examples run and
print what their comments say; the npm README's quickstart is its twin; the
licence is the repository's."""

from __future__ import annotations

import contextlib
import io
import re
from pathlib import Path

from conftest import repository_file

HERE = Path(__file__).resolve().parent
PYTHON = HERE.parent
REPO = PYTHON.parent


def _block(text: str, language: str, after: str) -> str:
    start = text.index(after)
    m = re.compile(rf"```{language}\n(.*?)```", re.S).search(text, start)
    assert m, f"no ```{language} block after {after!r}"
    return m.group(1)


def test_the_first_computation_prints_its_comments() -> None:
    code = _block((PYTHON / "README.md").read_text(), "python", "## First computation")
    expected = [m.group(1).strip() for line in code.splitlines() if (m := re.match(r"^print\(.*\)\s*#\s*(.*)$", line))]
    assert len(expected) == 3
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        exec(compile(code, "README.md", "exec"), {})
    assert out.getvalue().splitlines() == expected


def test_the_two_parameter_examples_print_their_comments() -> None:
    """The three examples of the README's two-parameter section, run in
    turn in one namespace, print what the comments after their prints say."""
    text = (PYTHON / "README.md").read_text()
    start = text.index("## Two-parameter persistence")
    section = text[start : text.index("\n## ", start)]
    blocks = re.findall(r"```python\n(.*?)```", section, re.S)
    assert len(blocks) == 3
    namespace: dict = {}
    for code in blocks:
        expected = [m.group(1).strip() for line in code.splitlines() if (m := re.match(r"^\s*print\(.*\)\s*#\s*(.*)$", line))]
        assert expected
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            exec(compile(code, "README.md", "exec"), namespace)
        assert out.getvalue().splitlines() == expected


def test_it_is_the_npm_quickstart() -> None:
    npm = _block(repository_file("README.npm.md").read_text(), "js", "## First computation")
    py = _block((PYTHON / "README.md").read_text(), "python", "## First computation")
    assert "pointCloud([[0, 0], [1, 0], [1, 1], [0, 1]])" in npm and "[[0, 0], [1, 0], [1, 1], [0, 1]]" in py
    assert "ripsPersistence(points, { maxDim: 1 })" in npm and "rips_persistence(points, max_dim=1)" in py
    assert "// [0, 1, 0, 1, 0, 1, 0, Infinity]" in npm and "# [[0.0, 1.0], [0.0, 1.0], [0.0, 1.0], [0.0, inf]]" in py
    assert "// [1, 1.4142135623730951]" in npm and "# [[1.0, 1.4142135623730951]]" in py


def test_the_licence_is_the_repository_licence() -> None:
    assert (PYTHON / "LICENSE").read_bytes() == repository_file("LICENSE").read_bytes()


def _sections(text: str) -> dict[str, str]:
    out: dict[str, str] = {}
    for part in re.split(r"(?m)^(?=##+ )", text):
        if part.startswith("#"):
            out[part.split("\n", 1)[0].split(" (")[0]] = part.split("\n", 1)[1].rstrip()
    return out


def test_the_notices_carry_the_repository_texts() -> None:
    """The sections of python/THIRD_PARTY_LICENSES.md copied from the
    repository's file are still the same text."""
    ours = _sections((PYTHON / "THIRD_PARTY_LICENSES.md").read_text())
    theirs = _sections(repository_file("THIRD_PARTY_LICENSES.md").read_text())
    for title in ("## GUDHI", "## Geogram", "## LEMON", "## Ported code in this package's crates", "### Unicode License v3",
                  "### libm 0.2.16 — `LICENSE.txt`", "### Apache License 2.0", "### LLVM Exception to the Apache License 2.0"):
        assert ours[title] == theirs[title], title
