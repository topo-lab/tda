"""Shared fixtures: the oracle record of the npm package (tests/oracle/), made
at test time from the repository's freshly built dist/ into the git-ignored
tests/oracle/out/, and the repository's own files some tests read.

Outside a checkout (python/ copied alone, an installed wheel tested on
another machine) those tests skip, saying why. With
``TDA_REQUIRE_REPOSITORY=1`` (python/ci.sh, the gate) a missing file is a
failure instead."""

from __future__ import annotations

import json
import os
import shutil
import subprocess
from pathlib import Path

import pytest

TESTS = Path(__file__).resolve().parent
REPO = TESTS.parent.parent


def _dist() -> Path:
    return Path(os.environ.get("TDA_DIST", REPO / "dist")).resolve()


def _required() -> bool:
    return os.environ.get("TDA_REQUIRE_REPOSITORY") == "1"


def repository_file(relative: str) -> Path:
    """A file of the repository (relative to its root): the path, or a skip
    of the calling test when it is absent (a failure under
    ``TDA_REQUIRE_REPOSITORY=1``)."""
    path = REPO / relative
    if not path.is_file():
        reason = f"{relative} is not here: the test reads the repository, and python/ runs without it"
        if _required():
            pytest.fail(reason)
        pytest.skip(reason)
    return path


_RECORD: dict | None = None


def oracle() -> dict:
    """The recorded cases, ``{"version", "cases": [{id, fn, args,
    outcome}]}``, made once per session."""
    global _RECORD
    if _RECORD is None:
        dist = _dist()
        if not (dist / "index.js").is_file():
            raise pytest.UsageError(f"the npm package is not built: {dist / 'index.js'} is missing (npm ci && npm run build)")
        node = shutil.which("node")
        if node is None:
            raise pytest.UsageError("node is not on PATH; the oracle runs the npm package")
        out = TESTS / "oracle" / "out"
        out.mkdir(parents=True, exist_ok=True)
        target = out / "cases.json"
        subprocess.run([node, str(TESTS / "oracle" / "record.mjs"), str(dist), str(target)], check=True)
        _RECORD = json.loads(target.read_text())
    return _RECORD


def pytest_generate_tests(metafunc: pytest.Metafunc) -> None:
    if "case" in metafunc.fixturenames:
        if not (_dist() / "index.js").is_file() and not _required():
            reason = f"the npm package is not built at {_dist()} (the oracle runs it; set TDA_DIST)"
            metafunc.parametrize("case", [pytest.param(None, marks=pytest.mark.skip(reason=reason))], ids=["oracle"])
            return
        cases = oracle()["cases"]
        metafunc.parametrize("case", cases, ids=[c["id"] for c in cases])
