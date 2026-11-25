"""Summary of dewangan_classes.json: measured cost per class, power-law fits, and extrapolations.

Run from the package root after validation/dewangan_classes.py main:

    python validation/dewangan_classes_summary.py

For each series (class and variant) the time and peak memory are fitted as c * n^b through the two
largest measured n of the series; values at larger n are extrapolations from that fit, and are
labelled as such. Writes dewangan_classes_summary.json.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
import sys  # noqa: E402

sys.path.insert(0, str(HERE))
from _common import RESULTS, write  # noqa: E402

BASELINE_MIB = 26.0  # an interpreter with hydroff and FLINT loaded (smallest cases of the pilot)
TARGET_N = (1000, 1500, 2000)


def series_key(r: dict) -> tuple:
    if r["kind"] == "parabolic":
        return ("parabolic", r["rho"], r["q"], "components")
    n1, n2 = r["initial"][0], r["final"][0]
    gap = "n'=n+1" if n2 == n1 + 1 else f"n'={n2}" if n1 == 1 else f"n'={n2 // n1}n" if n2 % n1 == 0 else "other"
    variant = []
    if "theta" in r:
        variant.append(f"theta={r['theta']}")
    variant.append("one H sequence" if r.get("h_cache_limit") else "default cache")
    return (r["kind"], r["rho"], r["q"], gap + ", " + ", ".join(variant))


def n_of(r: dict) -> int:
    return r["n1"] if r["kind"] == "parabolic" else r["initial"][0]


def fit(points: list[tuple[int, float]]) -> tuple[float, float] | None:
    pts = sorted(p for p in points if p[1] > 0)
    if len(pts) < 2:
        return None
    (n1, y1), (n2, y2) = pts[-2], pts[-1]
    b = math.log(y2 / y1) / math.log(n2 / n1)
    return b, y2 / n2**b


def main():
    records = []
    # dewangan_classes_part2.json: the 2026-11-16 run was split into two pools (see its settings note);
    # cases the first pool handed to the second are recorded there as "delegated" and skipped here.
    for name in ("dewangan_classes_pilot.json", "dewangan_classes.json", "dewangan_classes_part2.json"):
        path = RESULTS / name
        if path.exists():
            for r in json.loads(path.read_text())["records"]:
                if r.get("status") != "delegated":
                    records.append(r | {"source": name})
    series: dict[tuple, dict[int, dict]] = {}
    for r in records:
        if r.get("status") != "ok":
            continue
        # the main run supersedes the pilot for the same case
        series.setdefault(series_key(r), {})
        if n_of(r) not in series[series_key(r)] or r["source"] != "dewangan_classes_pilot.json":
            series[series_key(r)][n_of(r)] = r
    out = []
    for key, by_n in sorted(series.items()):
        t = fit([(n, r["seconds"]) for n, r in by_n.items()])
        m = fit([(n, r["peak_rss_mib"] - BASELINE_MIB) for n, r in by_n.items()])
        row = {"series": list(key), "measured": [
            {"n": n, "seconds": r["seconds"], "peak_rss_mib": r["peak_rss_mib"],
             "largest_coefficient_bits": r.get("largest_coefficient_bits"), "transitions": r.get("transitions"),
             "target_met": r.get("target_met"), "target_unmet": r.get("target_unmet"), "source": r["source"]}
            for n, r in sorted(by_n.items())]}
        if t:
            row["time_exponent"] = round(t[0], 2)
            nmax = max(by_n)
            targets = TARGET_N if key[0] != "parabolic" else (100, 300, 1000, 2000)
            row["extrapolated"] = [{"n": n, "seconds": round(t[1] * n**t[0], 1),
                                    "peak_rss_mib": round(BASELINE_MIB + m[1] * n**m[0], 0) if m else None}
                                   for n in targets if n > nmax]
        if m:
            row["memory_exponent_above_baseline"] = round(m[0], 2)
        bounds = [{"n": n_of(r), "seconds_at_least": r["seconds_at_least"], "source": r["source"]}
                  for r in records if r.get("status") == "timeout" and series_key(r) == key]
        if bounds:
            row["timed_out"] = bounds
        out.append(row)
        print(" | ".join(key), "  time exponent", row.get("time_exponent"), " memory exponent",
              row.get("memory_exponent_above_baseline"))
        for p in row["measured"]:
            print(f"    n={p['n']:5d}  {p['seconds']:10.3f} s  {p['peak_rss_mib']:8.1f} MiB  bits={p['largest_coefficient_bits']}")
        for p in row.get("extrapolated", []):
            print(f"    n={p['n']:5d}  {p['seconds']:10.1f} s  {p['peak_rss_mib']} MiB  (extrapolated)")
        for p in row.get("timed_out", []):
            print(f"    n={p['n']:5d}  >= {p['seconds_at_least']} s  (timed out)")
    def case(r):
        return json.dumps({k: v for k, v in r.items() if k in ("kind", "initial", "final", "n1", "n2", "rho", "q",
                                                               "theta", "h_cache_limit")}, sort_keys=True)

    ok_cases = {case(r) for r in records if r.get("status") == "ok"}
    failures = [r | {"superseded_by_a_successful_run": case(r) in ok_cases}
                for r in records if r.get("status") != "ok"]
    for r in failures:
        print("not ok:", {k: r.get(k) for k in ("kind", "initial", "final", "n1", "status", "seconds_at_least",
                                                "error", "source", "superseded_by_a_successful_run")})
    write("dewangan_classes_summary.json", {"fit": "c n^b through the two largest measured n of each series",
                                            "baseline_mib": BASELINE_MIB, "series": out,
                                            "not_ok": failures})


if __name__ == "__main__":
    main()
