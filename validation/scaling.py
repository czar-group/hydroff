"""How the cost grows with n, with the number of digits in rho and q, and with FLINT threads.

Run from the package root:

    python validation/scaling.py n       [--nmax 300] [--max-seconds 300] [--max-mib 3000]
    python validation/scaling.py digits
    python validation/scaling.py threads [--threads 1 2 4]

Every case runs in a fresh process, so its time is cold and its peak memory is its own. In the
n study the largest n is reached step by step; once a case at some n takes longer than
--max-seconds or uses more than --max-mib, larger n are not started (the budget of a shared
machine). Each case computes the aligned F (the default target) with its rigorous bound.
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from _common import environment, peak_rss_mib, write  # noqa: E402

# 50 significant digits each; the studies cut them to the number of digits wanted
RHO_DIGITS = "1.3093749718364512384529371956204761893745609123758"
Q_DIGITS = "16.721758943120985761238476510293847561029384756102"


def one(spec: dict) -> dict:
    import flint
    import hydroff
    flint.ctx.threads = spec.get("threads", 1)
    rho, q = spec["rho"], spec["q"]
    if spec.get("as_float"):
        rho, q = float(rho), float(q)
    t0 = time.perf_counter()
    res = hydroff.compute(tuple(spec["initial"]), tuple(spec["final"]), rho, q)
    seconds = time.perf_counter() - t0
    f = res.form_factor_aligned
    bits = max((int(c.p).bit_length() + int(c.q).bit_length() for _, c in res.exact.form_factor_aligned.terms),
               default=0)
    return {"seconds": round(seconds, 4), "peak_rss_mib": round(peak_rss_mib(), 1), "F": str(f),
            "target_met": f.target_met, "exact_zero": f.exact_zero, "largest_coefficient_bits": bits}


def run_case(spec: dict) -> dict:
    out = subprocess.run([sys.executable, __file__, "one", json.dumps(spec)], check=True,
                         capture_output=True, text=True).stdout
    rec = spec | json.loads(out.strip().splitlines()[-1])
    print({k: rec[k] for k in ("initial", "final", "seconds", "peak_rss_mib", "largest_coefficient_bits",
                               "target_met") if k in rec}, flush=True)
    return rec


def cut(digits: str, n: int) -> str:
    """The first n significant digits of a decimal string (truncated)."""
    out, count = [], 0
    for ch in digits:
        if ch.isdigit():
            if count == n:
                break
            count += 1
        out.append(ch)
    return "".join(out).rstrip(".")


def study_n(args) -> dict:
    records, stopped_at = [], None
    for n in [n for n in (25, 50, 75, 100, 150, 200, 250, 300) if n <= args.nmax]:
        worst_s, worst_m = 0.0, 0.0
        for l in sorted({0, n // 4, n // 2, (3 * n) // 4, n - 1}):
            final_l = l + 1 if l < n - 1 else l - 1
            for q in ("0.1", "15"):
                rec = run_case({"initial": [n, l, 0], "final": [n, final_l, 0], "rho": "1.31", "q": q})
                records.append(rec)
                worst_s, worst_m = max(worst_s, rec["seconds"]), max(worst_m, rec["peak_rss_mib"])
        if worst_s > args.max_seconds or worst_m > args.max_mib:
            stopped_at = {"n": n, "worst_seconds": worst_s, "worst_peak_mib": worst_m}
            break
    return {"rho": "1.31", "q": ["0.1", "15"], "records": records, "stopped_after": stopped_at,
            "budget": {"max_seconds": args.max_seconds, "max_mib": args.max_mib}}


def study_digits(args) -> dict:
    records = []
    for initial, final in (((16, 15, 3), (14, 3, 3)), ((30, 10, 0), (29, 11, 0)), ((50, 25, 3), (50, 24, 3))):
        for d in (3, 6, 10, 20, 50):
            records.append(run_case({"initial": list(initial), "final": list(final), "digits_of_inputs": d,
                                     "rho": cut(RHO_DIGITS, d), "q": cut(Q_DIGITS, d)}))
        records.append(run_case({"initial": list(initial), "final": list(final), "digits_of_inputs": "float",
                                 "rho": cut(RHO_DIGITS, 6), "q": cut(Q_DIGITS, 6), "as_float": True}))
    return {"note": "rho and q truncated to the given significant digits; 'float' passes the 6-digit values as "
                    "Python floats, which hydroff takes at their exact binary values", "records": records}


def study_threads(args) -> dict:
    records = []
    for initial, final, q in (((150, 75, 0), (150, 76, 0), "0.1"), ((100, 0, 0), (100, 1, 0), "0.1")):
        for threads in args.threads:
            records.append(run_case({"initial": list(initial), "final": list(final), "rho": "1.31", "q": q,
                                     "threads": threads}))
    return {"records": records}


def main():
    if len(sys.argv) > 2 and sys.argv[1] == "one":
        print(json.dumps(one(json.loads(sys.argv[2]))))
        return
    ap = argparse.ArgumentParser()
    ap.add_argument("study", choices=["n", "digits", "threads"])
    ap.add_argument("--nmax", type=int, default=300)
    ap.add_argument("--max-seconds", type=float, default=300)
    ap.add_argument("--max-mib", type=float, default=3000)
    ap.add_argument("--threads", type=int, nargs="+", default=[1, 2, 4])
    args = ap.parse_args()
    t0 = time.perf_counter()
    payload = {"n": study_n, "digits": study_digits, "threads": study_threads}[args.study](args)
    payload = {"environment": environment(), "wall_seconds": round(time.perf_counter() - t0, 1)} | payload
    print("wrote", write(f"scaling_{args.study}.json", payload))


if __name__ == "__main__":
    main()
