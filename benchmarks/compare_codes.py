"""Accuracy and speed of hydroff against earlier programs, on the same machine and transitions.

The earlier programs are DIFOFA (Santamarina Rios and Saborido Silva 2003) and MuMuPy's FTRANS
(Uskov, Alizzi and Silagadze 2022; methods 1-3), both double precision and for equal masses.
Build their drivers first (benchmarks/competitors/build.sh). Run from the package root:

    python benchmarks/compare_codes.py accuracy --bin DIR [--nmax 30]
    python benchmarks/compare_codes.py timing   --bin DIR --nmax 10 20 30 40 [--rep 3]

Accuracy: every code's value is compared with hydroff's, computed to 20 significant digits with a
rigorous bound, so the reference error is negligible. DIFOFA and MuMuPy return real numbers, so
|F| is compared. DIFOFA's quantization axis is perpendicular to q, so its reference is |F| at
theta_q = pi/2; MuMuPy with axis 0 (along q) is compared with the aligned F.

Timing: the workload of the earlier papers, all n <= NMAX, 0 <= l < n, 0 <= m <= l, diagonal
transitions at rho = 1 and q = 0.66. Start-up, the first (cold) pass and the following (warm)
passes are reported separately; every code runs single-threaded.
"""

from __future__ import annotations

import argparse
import math
import statistics
import subprocess
import sys
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "validation"))

import hydroff  # noqa: E402
from _common import environment, peak_rss_mib, write  # noqa: E402

Q0 = "0.66"


def diagonal_states(nmax: int):
    return [(n, l, m) for n in range(1, nmax + 1) for l in range(n) for m in range(l + 1)]


def large_n_cases():
    cases = []
    for n in (10, 14, 15, 20, 30, 40, 50):
        cases += [((n, 0, 0), (n, 1, 0)), ((n, n // 2, 1), (n - 1, n // 2 - 1, 1)), ((n, n - 1, n - 1), (n, n - 1, n - 1))]
    return cases


def run(cmd) -> list[list[str]]:
    out = subprocess.run(cmd, check=True, capture_output=True, text=True).stdout
    return [line.split() for line in out.splitlines() if line.strip()]


def competitor_values(transitions, q, bin_dir):
    """Values of every competitor for a list of ((n1,l1,m1),(n2,l2,m2)) at rho = 1; NaN where a code fails."""
    out = {}
    with tempfile.TemporaryDirectory() as tmp:
        fort = Path(tmp) / "cases.txt"
        fort.write_text("".join(f"{a[0]} {a[1]} {a[2]} {b[0]} {b[1]} {b[2]} {q}\n" for a, b in transitions))
        out["difofa"] = [float(r[-1]) for r in run([f"{bin_dir}/difofa_driver", "list", str(fort)])]
        for method in (1, 2, 3):
            out[f"mumupy_m{method}"] = [float(r[-1]) for r in run(
                [f"{bin_dir}/mumupy_driver", "list", str(fort), "0", str(method)])]
    return out


def references(transitions, rho, q):
    """|F| aligned and at theta_q = pi/2, to 20 digits; also how many failed to meet that target."""
    aligned, perpendicular, unmet = [], [], 0
    for a, b in transitions:
        res = hydroff.compute(a, b, rho, q, ("form_factor_aligned", "form_factor_general"), digits=20)
        perp = res.form_factor_general.evaluate("pi/2", "0", digits=20)
        unmet += (not res.form_factor_aligned.target_met) + (not perp.target_met)
        aligned.append(abs(complex(res.form_factor_aligned)))
        perpendicular.append(abs(complex(perp)))
    return aligned, perpendicular, unmet


def compare(values, refs):
    """Relative error |value| vs |ref|; absolute where ref is an exact zero; failures counted apart."""
    rel, abs_at_zero, failures = [], [], 0
    for v, r in zip(values, refs):
        if not math.isfinite(v):
            failures += 1
        elif r == 0:
            abs_at_zero.append(abs(v))
        else:
            rel.append(abs(abs(v) - r) / r)
    def count(t):
        return sum(e > t for e in rel)
    return {"compared": len(rel), "failures": failures, "max_relative_error": max(rel, default=None),
            "median_relative_error": statistics.median(rel) if rel else None,
            "worse_than_1e-10": count(1e-10), "worse_than_1e-6": count(1e-6), "worse_than_1e-2": count(1e-2),
            "exact_zeros": len(abs_at_zero), "max_abs_at_exact_zero": max(abs_at_zero, default=None),
            "per_case_relative_error": [None if not math.isfinite(v) else (abs(abs(v) - r) / r if r else abs(v))
                                        for v, r in zip(values, refs)]}


def accuracy(args):
    report = {"environment": environment(), "q": Q0, "sets": {}}
    sets = {
        f"diagonal_n_le_{args.nmax}": ([(s, s) for s in diagonal_states(args.nmax)], "1", Q0),
        "large_n_rho_1_q_0.1": (large_n_cases(), "1", "0.1"),
        "large_n_rho_1_q_0.66": (large_n_cases(), "1", "0.66"),
    }
    for name, (transitions, rho, q) in sets.items():
        t0 = time.perf_counter()
        aligned, perp, unmet = references(transitions, rho, q)
        comp = competitor_values(transitions, q, args.bin)
        entry = {"rho": rho, "q": q, "transitions": [[list(a), list(b)] for a, b in transitions],
                 "hydroff_references_target_unmet": unmet,
                 "hydroff_aligned_abs": aligned, "hydroff_perpendicular_abs": perp, "codes": {}}
        for code, vals in comp.items():
            ref = perp if code == "difofa" else aligned
            entry["codes"][code] = compare(vals, ref) | {"values": [v if math.isfinite(v) else None for v in vals]}
        entry["seconds"] = round(time.perf_counter() - t0, 1)
        report["sets"][name] = entry
        print(name, {c: (v["max_relative_error"], v["failures"], v["worse_than_1e-6"]) for c, v in entry["codes"].items()})
    report["peak_rss_mib"] = round(peak_rss_mib(), 1)
    print("wrote", write("benchmark_accuracy.json", report))


def hydroff_timing(nmax, rep, targets, perpendicular):
    states = diagonal_states(nmax)

    def one_pass():
        s = 0.0
        for st in states:
            res = hydroff.compute(st, st, "1", Q0, targets)
            if perpendicular:
                s += abs(complex(res.form_factor_general.evaluate("pi/2", "0")))
            else:
                s += abs(complex(res.form_factor_aligned))
        return s

    hydroff.clear_caches()
    t0 = time.perf_counter(); checksum = one_pass(); cold = time.perf_counter() - t0
    warm = []
    for _ in range(rep):
        t0 = time.perf_counter(); one_pass(); warm.append(time.perf_counter() - t0)
    return {"transitions": len(states), "cold_seconds": round(cold, 4),
            "warm_seconds_median": round(statistics.median(warm), 4), "checksum": checksum}


def timing(args):
    py_start = statistics.median(
        float(subprocess.run([sys.executable, "-c", "import time; t=time.perf_counter(); import hydroff; "
                              "print(time.perf_counter()-t)"], check=True, capture_output=True,
                             text=True).stdout) for _ in range(3))
    report = {"environment": environment(), "q": Q0, "rho": "1", "repetitions": args.rep,
              "startup_seconds": {"python_import_hydroff": round(py_start, 3)},
              "note": "Every code single-threaded. hydroff cold = first pass after clear_caches(); warm = later "
                      "passes, which reuse the radial integrals across m. FORTRAN drivers compiled with "
                      "gfortran -O2; their time is the median of the passes after a first pass.",
              "runs": []}
    for nmax in args.nmax:
        row = {"nmax": nmax}
        row["hydroff_aligned"] = hydroff_timing(nmax, args.rep, ("form_factor_aligned",), False)
        row["hydroff_perpendicular"] = hydroff_timing(nmax, args.rep, ("form_factor_general",), True)
        r = run([f"{args.bin}/difofa_driver", "diag", str(nmax), Q0, str(args.rep)])[0]
        row["difofa"] = {"transitions": int(r[1]), "seconds_per_pass": float(r[3])}
        for method in (1, 2, 3):
            r = run([f"{args.bin}/mumupy_driver", "diag", str(nmax), Q0, str(args.rep), "0", str(method)])[0]
            row[f"mumupy_m{method}"] = {"transitions": int(r[1]), "seconds_per_pass": float(r[3])}
        report["runs"].append(row)
        print(row)
    report["peak_rss_mib_coordinator"] = round(peak_rss_mib(), 1)
    print("wrote", write("benchmark_timing.json", report))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["accuracy", "timing"])
    ap.add_argument("--bin", required=True)
    ap.add_argument("--nmax", type=int, nargs="+", default=[30])
    ap.add_argument("--rep", type=int, default=3)
    args = ap.parse_args()
    if args.mode == "accuracy":
        args.nmax = args.nmax[0]
        accuracy(args)
    else:
        timing(args)


if __name__ == "__main__":
    main()
