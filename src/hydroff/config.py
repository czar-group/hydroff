"""Configuration-file driver: TOML in, JSON out.

Numbers in the TOML file are read as exact decimals (a TOML float such as
1.31 is parsed with decimal.Decimal, never through binary floating point).
See docs/manual.md for the full schema.
"""

from __future__ import annotations

import json
import os
import platform
import time
import tomllib
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from decimal import Decimal
from pathlib import Path

import flint

from . import __version__, radial
from .formfactor import _ALL_TARGETS, DEFAULT_TARGETS, State, compute, to_rational


def _as_list(value):
    return value if isinstance(value, list) else [value]


def _number_text(x) -> str:
    if isinstance(x, (int, Decimal)):
        return str(x)
    if isinstance(x, str):
        return x.strip()
    raise TypeError(f"rho and q must be numbers or strings, got {x!r}")


def _states_for_sweep(sweep: dict) -> list[tuple[tuple[int, int, int], tuple[int, int, int]]]:
    initial = State.of(tuple(sweep["initial"]))
    n_lo, n_hi = sweep["n2"] if isinstance(sweep["n2"], list) else (sweep["n2"], sweep["n2"])
    l_choice = sweep.get("l2", "all")
    m_choice = sweep.get("m2", "all")
    out = []
    for n2 in range(n_lo, n_hi + 1):
        l2_values = range(n2) if l_choice == "all" else [l for l in _as_list(l_choice) if l < n2]
        for l2 in l2_values:
            if m_choice == "all":
                m2_values = range(-l2, l2 + 1)
            elif m_choice == "aligned":
                m2_values = [initial.m] if abs(initial.m) <= l2 else []
            else:
                m2_values = [m for m in _as_list(m_choice) if abs(m) <= l2]
            for m2 in m2_values:
                out.append(((initial.n, initial.l, initial.m), (n2, l2, m2)))
    return out


def load_config(path: str | os.PathLike) -> dict:
    with open(path, "rb") as fh:
        return tomllib.load(fh, parse_float=Decimal)


def build_jobs(cfg: dict) -> tuple[list[dict], int]:
    """All (initial, final, rho, q) jobs, each once, and how many duplicates were dropped.

    A transition listed explicitly and also inside a sweep (or twice) is computed and
    reported once, so sums over the result rows do not double-count it.
    """
    params = cfg.get("parameters", {})
    if "rho" not in params or "q" not in params:
        raise ValueError("[parameters] must define rho and q")
    rhos = [_number_text(x) for x in _as_list(params["rho"])]
    qs = [_number_text(x) for x in _as_list(params["q"])]
    pairs = [((tuple(t["initial"])), tuple(t["final"])) for t in cfg.get("transition", [])]
    for sweep in cfg.get("sweep", []):
        pairs.extend(_states_for_sweep(sweep))
    if not pairs:
        raise ValueError("define at least one [[transition]] or [[sweep]]")
    for i, f in pairs:
        State.of(i), State.of(f)
    jobs, seen = [], set()
    for rho in rhos:
        for q in qs:
            for i, f in pairs:
                key = (i, f, to_rational(rho), to_rational(q))
                if key not in seen:
                    seen.add(key)
                    jobs.append({"initial": i, "final": f, "rho": rho, "q": q})
    return jobs, len(rhos) * len(qs) * len(pairs) - len(jobs)


def _run_job(job: dict, targets: tuple[str, ...], digits: int, abs_floor: str,
             include_exact: bool, radial_powers: tuple[int, ...] = ()) -> dict:
    start = time.perf_counter()
    result = compute(job["initial"], job["final"], job["rho"], job["q"], targets, digits, abs_floor,
                     radial_powers)
    out = result.to_dict(include_exact)
    out["rho_input"], out["q_input"] = job["rho"], job["q"]  # as written; "rho"/"q" are exact rationals
    out["seconds"] = round(time.perf_counter() - start, 6)
    return out


def _init_worker(flint_threads: int, cache_limit: int) -> None:
    flint.ctx.threads = flint_threads
    radial.set_hypergeometric_cache_limit(cache_limit)


def run_config(cfg: dict, workers: int | None = None) -> dict:
    run = cfg.get("run", {})
    accuracy = cfg.get("accuracy", {})
    targets = tuple(run.get("targets", DEFAULT_TARGETS))
    unknown = set(targets) - set(_ALL_TARGETS)
    if unknown:
        raise ValueError(f"unknown targets {sorted(unknown)}; choose from {list(_ALL_TARGETS)}")
    radial_powers = tuple(_as_list(run.get("radial_powers", [])))
    if any(isinstance(k, bool) or not isinstance(k, int) or k < -1 for k in radial_powers):
        raise ValueError(f"radial_powers must be integers >= -1, got {list(radial_powers)}")
    digits = int(accuracy.get("digits", 10))
    abs_floor = str(accuracy.get("abs_floor", "0"))
    include_exact = bool(run.get("include_exact", False))
    workers = int(workers if workers is not None else run.get("workers", 1))
    flint_threads = int(run.get("flint_threads", 1))
    if workers < 1 or flint_threads < 1:
        raise ValueError("workers and flint_threads must be positive")
    cache_limit = run.get("hypergeometric_cache", radial.hypergeometric_cache_limit())
    if isinstance(cache_limit, bool) or not isinstance(cache_limit, int) or cache_limit < 0:
        raise ValueError(f"hypergeometric_cache must be an integer >= 0, got {cache_limit!r}")

    jobs, duplicates = build_jobs(cfg)
    args = (targets, digits, abs_floor, include_exact, radial_powers)
    start = time.perf_counter()
    if workers == 1:
        previous = radial.hypergeometric_cache_limit()
        _init_worker(flint_threads, cache_limit)
        try:
            results = [_run_job(job, *args) for job in jobs]
        finally:
            radial.set_hypergeometric_cache_limit(previous)
    else:
        with ProcessPoolExecutor(max_workers=workers, initializer=_init_worker,
                                 initargs=(flint_threads, cache_limit)) as pool:
            results = list(pool.map(_run_job, jobs, *[[a] * len(jobs) for a in args],
                                    chunksize=max(1, len(jobs) // (4 * workers))))
    wall = time.perf_counter() - start
    return {
        "hydroff_version": __version__,
        "python_flint_version": flint.__version__,
        "python_version": platform.python_version(),
        "created_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "settings": {"targets": list(targets), "digits": digits, "abs_floor": abs_floor,
                     "workers": workers, "flint_threads": flint_threads,
                     "hypergeometric_cache": cache_limit,
                     "include_exact": include_exact, "radial_powers": list(radial_powers)},
        "wall_seconds": round(wall, 6),
        "duplicate_jobs_removed": duplicates,
        "results": results,
    }


def run_file(path: str | os.PathLike, output: str | os.PathLike | None = None,
             workers: int | None = None) -> Path:
    path = Path(path)
    cfg = load_config(path)
    report = run_config(cfg, workers)
    out = Path(output) if output else path.parent / cfg.get("run", {}).get("output", path.stem + ".json")
    out.write_text(json.dumps(report, indent=1) + "\n", encoding="utf-8", newline="\n")  # LF on every system
    return out
