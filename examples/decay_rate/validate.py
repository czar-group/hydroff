"""Evidence for the decay-rate results: every (n2, l2) block of the default run, recomputed from the
full F and gradient form factors (all m2, for two values of m1), must equal the production blocks
exactly.  Also records the main result and the convergence in the n2 cutoff.

Run from the package root:  python examples/decay_rate/validate.py
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import mpmath

sys.path.insert(0, str(Path(__file__).resolve().parent))
import bound_decay as bd  # noqa: E402

RESULTS = Path(__file__).resolve().parent / "results"
N1, L1 = 17, 16


def peak_rss_mib() -> float | None:
    """Peak resident memory in MiB: ru_maxrss is in KiB on Linux and in bytes on macOS.

    Windows has no resource module; there the value is not recorded.
    """
    try:
        import resource
    except ImportError:
        return None
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return round(peak / 2**20 if sys.platform == "darwin" else peak / 1024, 1)


def main():
    RESULTS.mkdir(exist_ok=True)
    kin = bd.kinematics()

    start = time.perf_counter()
    result = bd.compute(N1, L1, range(1, 21), None, [(1, 0)])
    (RESULTS / "n17_l16_n2_1-20.json").write_text(json.dumps(result, indent=1) + "\n", encoding="utf-8", newline="\n")
    main_seconds = time.perf_counter() - start

    mismatches, checked = [], 0
    start = time.perf_counter()
    for n2 in range(1, 21):
        for l2 in range(n2):
            production = bd.block(N1, L1, n2, l2, kin)
            for m1 in (16, 0):
                checked += 1
                if bd.direct_block(N1, L1, m1, n2, l2, kin.rho, kin.q) != (production.a, production.c):
                    mismatches.append([n2, l2, m1])
    direct_seconds = time.perf_counter() - start
    print(f"direct route: {checked} block checks (all m2, m1 = 16 and 0), mismatches: {mismatches}, "
          f"{direct_seconds:.1f} s")

    convergence = []
    for n2_max in (1, 2, 5, 10, 15, 20, 25, 30):
        r = bd.compute(N1, L1, range(1, n2_max + 1), None, [])
        convergence.append({"n2_max": n2_max, "scalar": r["total"]["rate_scalar"],
                            "scalar_plus_vector": r["total"]["rate_scalar_plus_vector"]})
        print(convergence[-1])

    evidence = {
        "initial": [N1, L1],
        "direct_route": {"block_checks": checked, "m1_values": [16, 0], "mismatches": mismatches,
                         "seconds": round(direct_seconds, 1)},
        "main_run_seconds": round(main_seconds, 2),
        "convergence_in_n2_max": convergence,
        "one_s_share_of_total": {
            k: mpmath.nstr(mpmath.mpf(result["channels"][0][k]) / mpmath.mpf(result["total"][k]), 6)
            for k in ("rate_scalar", "rate_scalar_plus_vector")},
        "peak_rss_mib": peak_rss_mib(),
        "workers": 1,
    }
    (RESULTS / "validation.json").write_text(json.dumps(evidence, indent=1) + "\n", encoding="utf-8", newline="\n")
    print(json.dumps({k: v for k, v in evidence.items() if k != "convergence_in_n2_max"}, indent=1))


if __name__ == "__main__":
    main()
