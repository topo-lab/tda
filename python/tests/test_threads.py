"""The engines run with the GIL released: while one call runs in a thread,
the main thread keeps running Python, and two calls run at once."""

from __future__ import annotations

import threading
import time

import numpy as np

import topolab_tda as t

POINTS = np.random.default_rng(0).random((80, 4))


def _call() -> object:
    return t.cech_persistence(POINTS, max_radius=0.6, max_simplex_dim=3)


def test_the_main_thread_runs_during_an_engine_call() -> None:
    expected = _call()
    started = time.perf_counter()
    _call()
    alone = time.perf_counter() - started

    result: list[object] = []
    worker = threading.Thread(target=lambda: result.append(_call()))
    ticks = 0
    worker.start()
    while worker.is_alive():
        ticks += 1  # pure Python: runs only while the worker does not hold the GIL
    worker.join()
    # With the GIL held for the whole call, the loop would not run between
    # the worker's start and its end; released, it runs throughout.
    assert alone > 0.05
    assert ticks > 10_000, ticks
    got = result[0]
    for a, b in zip(expected.pairs, got.pairs, strict=True):  # type: ignore[attr-defined]
        assert np.array_equal(a, b)


def test_two_calls_in_two_threads_give_the_serial_results() -> None:
    clouds = [np.random.default_rng(s).random((300, 3)) for s in range(4)]
    serial = [t.rips_persistence(c, max_dim=2) for c in clouds]
    out: dict[int, object] = {}
    threads = [threading.Thread(target=lambda i=i: out.__setitem__(i, t.rips_persistence(clouds[i], max_dim=2))) for i in range(4)]
    for th in threads:
        th.start()
    for th in threads:
        th.join()
    for i, s in enumerate(serial):
        for a, b in zip(s.pairs, out[i].pairs, strict=True):  # type: ignore[attr-defined]
            assert np.array_equal(a, b)
