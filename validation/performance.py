"""Timings: single transitions (cold and warm), final-state sweeps and parallel scaling.

Comparisons with other programs are in benchmarks/compare_codes.py.

Run from hydroff/:  python validation/performance.py
All timings use one process and one FLINT thread unless stated.
"""

from __future__ import annotations

import statistics
import time

from _common import Timer, environment, peak_rss_mib, write
import hydroff
from hydroff.config import run_config

SINGLE = [((3, 2, 1), (2, 1, 1)), ((10, 5, 2), (9, 3, 2)), ((16, 15, 3), (16, 15, 3)), ((16, 0, 0), (15, 1, 0)),
          ((20, 10, 5), (20, 12, 4)), ((20, 19, 19), (20, 19, 19)), ((50, 25, 3), (50, 24, 3)), ((50, 0, 0), (50, 1, 0))]


def single_transitions():
    out = []
    everything = hydroff.FORM_FACTOR_TARGETS + hydroff.INTERMEDIATE_TARGETS  # the "all targets" of v0.3.0
    for s1, s2 in SINGLE:
        for targets, label in [(("form_factor_aligned",), "aligned"), (everything, "all targets")]:
            hydroff.clear_caches()
            with Timer() as cold:
                hydroff.compute(s1, s2, "1.31", "15", targets)
            warm = []
            for _ in range(3):
                with Timer() as t:
                    hydroff.compute(s1, s2, "1.31", "15", targets)
                warm.append(t.wall)
            out.append({"initial": s1, "final": s2, "targets": label, "cold_wall_s": round(cold.wall, 5),
                        "cold_cpu_s": round(cold.cpu, 5), "warm_median_wall_s": round(statistics.median(warm), 5)})
            print(out[-1])
    return out


def final_state_sweeps():
    out = []
    for initial, n2_max, targets in [((16, 15, 3), 20, ["form_factor_aligned"]),
                                     ((16, 15, 3), 20, ["form_factor_general"]),
                                     ((20, 5, 1), 20, ["form_factor_general"])]:
        cfg = {"parameters": {"rho": "1.31", "q": "15"},
               "sweep": [{"initial": list(initial), "n2": [1, n2_max]}],
               "run": {"targets": targets, "workers": 1}}
        hydroff.clear_caches()
        report = run_config(cfg)
        n_jobs = len(report["results"])
        out.append({"initial": initial, "n2_max": n2_max, "targets": targets, "final_states": n_jobs,
                    "wall_s": report["wall_seconds"], "per_transition_ms": round(1000 * report["wall_seconds"] / n_jobs, 3)})
        print(out[-1])
    return out


def parallel_scaling():
    cfg = {"parameters": {"rho": "1.31", "q": ["0.1", "15"]},
           "sweep": [{"initial": [20, 5, 1], "n2": [1, 20]}],
           "run": {"targets": ["form_factor_general"]}}
    out = []
    for workers in (1, 2, 4, 8):
        hydroff.clear_caches()
        start = time.perf_counter()
        report = run_config(cfg, workers=workers)
        out.append({"workers": workers, "transitions": len(report["results"]),
                    "wall_s": round(time.perf_counter() - start, 3)})
        print(out[-1])
    return out


def main():
    payload = {"environment": environment(), "single_transitions": single_transitions(),
               "final_state_sweeps": final_state_sweeps(),
               "parallel_scaling": parallel_scaling()}
    payload["peak_rss_mib_coordinator"] = round(peak_rss_mib(), 1)
    print(payload["peak_rss_mib_coordinator"])
    write("performance.json", payload)


if __name__ == "__main__":
    main()
