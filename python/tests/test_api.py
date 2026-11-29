"""The Python API covers the npm package's: every function the npm entry
points export has its snake_case twin with a docstring, except the loading
plumbing, which has no meaning here (the compiled module is loaded on
import)."""

from __future__ import annotations

import inspect
import re
from pathlib import Path

import pytest

import topolab_tda
import topolab_tda.experimental
import topolab_tda.ladder
from topolab_tda._check import snake

REPO = Path(__file__).resolve().parent.parent.parent
#: npm functions with no Python twin, and why.
SKIPPED = {
    "load": "the compiled module is loaded on import",
    "unload": "no WebAssembly instance to drop; native memory is freed with each result",
    "isLoaded": "always true once the package imports",
}
ENTRIES = [
    ("src/index.ts", topolab_tda),
    ("src/experimental.ts", topolab_tda.experimental),
    ("src/ladder.ts", topolab_tda.ladder),
]


def npm_functions(path: Path) -> list[str]:
    text = path.read_text()
    names: list[str] = []
    for block in re.findall(r"export \{([^}]*)\} from", text):
        names += [n.strip() for n in block.split(",") if n.strip()]
    names += re.findall(r"^export function (\w+)", text, re.M)
    return [n for n in names if n[:1].islower()]


@pytest.mark.parametrize("entry,module", ENTRIES, ids=[e for e, _ in ENTRIES])
def test_every_npm_function_has_a_python_twin(entry: str, module: object) -> None:
    from conftest import repository_file

    names = npm_functions(repository_file(entry))
    assert names
    for name in names:
        if name in SKIPPED:
            assert not hasattr(module, snake(name)), name
            continue
        py = getattr(module, snake(name), None)
        assert callable(py), f"{entry}: {name} → {snake(name)} is missing"
        assert snake(name) in getattr(module, "__all__", [snake(name)]), name


@pytest.mark.parametrize("module", [topolab_tda, topolab_tda.experimental, topolab_tda.ladder])
def test_every_public_function_is_documented(module: object) -> None:
    for name in module.__all__:  # type: ignore[attr-defined]
        obj = getattr(module, name)
        if inspect.isfunction(obj):
            doc = inspect.getdoc(obj) or ""
            assert len(doc) > 40, name
            params = [p for p in inspect.signature(obj).parameters]
            if len(params) > 1 and "Parameters" not in doc and name not in ("insert_op", "remove_op", "course_rank"):
                raise AssertionError(f"{name}: no Parameters section")


def test_docstrings_use_the_house_wording() -> None:
    for module in (topolab_tda, topolab_tda.experimental, topolab_tda.ladder):
        for name in module.__all__:  # type: ignore[attr-defined]
            doc = (inspect.getdoc(getattr(module, name)) or "").lower()
            for word in (" born", " dies", " alive", "fastest"):
                assert word not in doc, (name, word)
