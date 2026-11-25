"""Cost of hydroff at large n for the classes of transition Dewangan evaluated, and for general ones.

Dewangan (Phys. Rep. 511 (2012) 1) evaluated three classes of hydrogen form factor exactly up to
n, n' ~ 1000-2000 through Jacobi-polynomial recurrences: ns -> n's, transitions between circular
states, and transitions between parabolic states (q along the field axis). In his Section 1.4 he wrote
that an expression suitable for practical calculation of an arbitrary nlm -> n'l'm' Rydberg transition
was not available. This script measures what hydroff needs for each:

  ns         (n,0,0) -> (n',0,0)                        aligned F (the value for every direction)
  circular   (n,n-1,n-1) -> (n',n'-1,n'-1)              harmonic expansion, then F at theta_q = pi/2
  general    (n,l,m) -> (n',l',m') with l ~ n/2        aligned F (m = m' = 0), or with m' != m the harmonic
                                                        expansion at theta_q = pi/3; the case Dewangan
                                                        described as lacking a practical expression
  parabolic  all (n,l,0) -> (n',l',0), l < n, l' < n'   the spherical form factors from which a parabolic
                                                        m = 0 form factor along the axis is assembled
                                                        (the assembly itself is not timed)

Hydrogen (rho = 1) unless a case says otherwise. Every case runs in a fresh process, so its time is cold
and its peak memory its own. Each child gets an address-space limit (RLIMIT_AS) and a timeout, so a
case that would exceed its share fails instead of crowding a shared machine; such cases are recorded
as lower bounds. FLINT runs single-threaded (threads do not help these sums, scaling_threads.json).

Run from the package root:

    python validation/dewangan_classes.py pilot
    python validation/dewangan_classes.py main --workers 7 --max-mib 9000 --max-minutes 100

The variant "h_cache_limit": 1 keeps only one hypergeometric sequence at a time
(hydroff.set_hypergeometric_cache_limit; the run of 2026-11-16 set radial._H_CACHE_LIMIT directly,
which is equivalent); it measures the memory a single transition needs when the cross-transition cache is not retained.

The run of 2026-11-16 used the same cases with larger caps (3000 MiB and more for the long jobs). Those
caps reserved so much of the 9000 MiB pool that fewer than seven jobs could start, so the cases still
waiting were run by a second pool of three workers beside the first (dewangan_classes_part2.json; the
first pool's file records them as "delegated"). The caps below are at least 1.3 times the measured
peaks, so a rerun fits in one pool.
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import threading
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from _common import environment, peak_rss_mib, write  # noqa: E402


def _status_mib(field: str) -> float | None:
    try:
        for line in Path("/proc/self/status").read_text().splitlines():
            if line.startswith(field + ":"):
                return int(line.split()[1]) / 1024
    except OSError:
        return None
    return None


def _bits(exacts) -> int:
    best = 0
    for e in exacts:
        for _, c in e.terms:
            best = max(best, int(c.p).bit_length() + int(c.q).bit_length())
    return best


def one(spec: dict) -> dict:
    import flint
    import hydroff
    flint.ctx.threads = 1
    if "h_cache_limit" in spec:
        hydroff.set_hypergeometric_cache_limit(spec["h_cache_limit"])
    rho, q = spec["rho"], spec["q"]
    out = {}
    if spec["kind"] == "parabolic":
        n1, n2, m = spec["n1"], spec["n2"], spec.get("m", 0)
        t0 = time.perf_counter()
        count, unmet = 0, 0
        for l1 in range(abs(m), n1):
            for l2 in range(abs(m), n2):
                f = hydroff.compute((n1, l1, m), (n2, l2, m), rho, q).form_factor_aligned
                count += 1
                unmet += not f.target_met
        out = {"seconds": time.perf_counter() - t0, "transitions": count, "target_unmet": unmet}
    else:
        t0 = time.perf_counter()
        if "theta" in spec:  # harmonic expansion, evaluated at theta_q (phi_q = 0)
            res = hydroff.compute(tuple(spec["initial"]), tuple(spec["final"]), rho, q,
                                  targets=["form_factor_general"])
            t1 = time.perf_counter()
            f = res.form_factor_general.evaluate(spec.get("theta", "pi/2"))
            bits = _bits(res.exact.general_coefficients.values())
            out["l_values"] = len(res.ls)
        else:
            res = hydroff.compute(tuple(spec["initial"]), tuple(spec["final"]), rho, q)
            t1 = time.perf_counter()
            f = res.form_factor_aligned
            bits = _bits([res.exact.form_factor_aligned])
            out["l_values"] = len(res.ls)
        t2 = time.perf_counter()
        out |= {"seconds": t2 - t0, "seconds_exact_and_coefficients": t1 - t0, "seconds_evaluation": t2 - t1,
                "F": str(f), "target_met": f.target_met, "exact_zero": f.exact_zero,
                "largest_coefficient_bits": bits}
    out["seconds"] = round(out["seconds"], 4)
    out |= {"peak_rss_mib": round(peak_rss_mib(), 1), "vm_peak_mib": _status_mib("VmPeak")}
    return out


def _limit(mib: float):
    def apply():
        import resource
        b = int(mib * 2**20)
        resource.setrlimit(resource.RLIMIT_AS, (b, b))
    return apply


def run_case(spec: dict, cap_mib: float, timeout: float) -> dict:
    t0 = time.perf_counter()
    try:
        proc = subprocess.run([sys.executable, __file__, "one", json.dumps(spec)], capture_output=True,
                              text=True, timeout=timeout, preexec_fn=_limit(cap_mib) if os.name == "posix" else None)
    except subprocess.TimeoutExpired:
        rec = spec | {"status": "timeout", "seconds_at_least": round(timeout, 1)}
    else:
        lines = proc.stdout.strip().splitlines()
        if proc.returncode == 0 and lines:
            rec = spec | {"status": "ok"} | json.loads(lines[-1])
        else:
            tail = (proc.stderr or "").strip().splitlines()[-1:] or ["no output"]
            rec = spec | {"status": "memory_cap" if "MemoryError" in proc.stderr else "failed",
                          "error": tail[0][:300], "seconds_until_failure": round(time.perf_counter() - t0, 1)}
    rec |= {"cap_mib": round(cap_mib), "wall_seconds_including_start": round(time.perf_counter() - t0, 2)}
    return rec


def _show(rec: dict) -> None:
    keys = ("kind", "initial", "final", "n1", "n2", "rho", "q", "h_cache_limit", "status", "seconds",
            "seconds_at_least", "peak_rss_mib", "largest_coefficient_bits", "transitions", "target_met", "F")
    print({k: rec[k] for k in keys if k in rec}, flush=True)


def ns(n, n2, q="0.1", rho="1"):
    return {"kind": "ns", "initial": [n, 0, 0], "final": [n2, 0, 0], "rho": rho, "q": q}


def circ(n, n2, q="0.1", rho="1"):
    return {"kind": "circular", "initial": [n, n - 1, n - 1], "final": [n2, n2 - 1, n2 - 1], "rho": rho, "q": q,
            "theta": "pi/2"}


def gen(n, n2, q="0.1", rho="1", **extra):
    return {"kind": "general", "initial": [n, n // 2, 0], "final": [n2, n // 2 + 1, 0], "rho": rho, "q": q} | extra


def gen_dir(n, n2, q="0.1", rho="1", **extra):
    """m' = m + 1, so the aligned value vanishes; evaluated at theta_q = pi/3."""
    return {"kind": "general", "initial": [n, n // 2, n // 4], "final": [n2, n // 2 + 1, n // 4 + 1], "rho": rho,
            "q": q, "theta": "pi/3"} | extra


def para(n, n2, q="0.1", rho="1"):
    return {"kind": "parabolic", "n1": n, "n2": n2, "m": 0, "rho": rho, "q": q}


PILOT = ([ns(n, n + 1) for n in (100, 200, 400)] + [circ(n, n + 1) for n in (50, 100, 200)]
         + [gen(n, n + 1) for n in (50, 100, 200)] + [gen(200, 201, h_cache_limit=1)]
         + [para(n, n + 1) for n in (5, 10, 15)])


MIN = 60.0
H1 = {"h_cache_limit": 1}

# (spec, address-space cap in MiB, timeout in s), longest first. The default cache is kept for n <= 700
# to measure its memory; larger cases keep one hypergeometric sequence at a time. The caps are at least
# 1.3 times the peaks measured on 2026-11-16. The timeouts are those of that run: circular n = 2000
# (about 8,500 s) and general n = 1500 (about 6,300 s) exceed them and are recorded as lower bounds.
MAIN = [
    (circ(2000, 2001) | H1, 1500, 85 * MIN),
    (gen(1500, 1501, **H1), 1000, 85 * MIN),
    (gen(1000, 1001, rho="1.31", **H1), 1000, 60 * MIN),
    (circ(1500, 1501) | H1, 1000, 60 * MIN),
    (gen_dir(1000, 1001, **H1), 1000, 60 * MIN),
    (gen(1000, 1001, **H1), 1000, 45 * MIN),
    (ns(2000, 2001), 1000, 45 * MIN),
    (ns(2000, 2001, q="0.001"), 1000, 45 * MIN),
    (para(80, 81), 1000, 40 * MIN),
    (circ(1000, 1001) | H1, 1000, 30 * MIN),
    (ns(1000, 2000), 500, 30 * MIN),
    (gen(700, 701), 4000, 30 * MIN),
    (circ(700, 701), 4500, 30 * MIN),
    (gen(700, 701, **H1), 500, 30 * MIN),
    (circ(700, 701) | H1, 500, 30 * MIN),
    (ns(1500, 1501), 500, 30 * MIN),
    (para(60, 61), 500, 20 * MIN),
    (gen(500, 501, rho="1.31"), 2500, 20 * MIN),
    (gen_dir(500, 501), 1600, 20 * MIN),
    (gen(500, 501), 1600, 20 * MIN),
    (circ(500, 501), 2000, 20 * MIN),
    (ns(1000, 1001), 500, 20 * MIN),
    (ns(1000, 1001, q="0.001"), 500, 20 * MIN),
    (ns(1, 2000), 500, 10 * MIN),
    (ns(500, 501), 500, 10 * MIN),
    (para(40, 41), 500, 10 * MIN),
    (gen(300, 301), 500, 10 * MIN),
    (circ(300, 301), 600, 10 * MIN),
    (para(30, 31), 500, 10 * MIN),
    (para(20, 21), 500, 10 * MIN),
    (gen(200, 201), 500, 10 * MIN),
    (circ(200, 201), 500, 10 * MIN),
    (ns(200, 201), 500, 10 * MIN),
]


def run_serial(specs, cap_mib, timeout) -> list[dict]:
    out = []
    for spec in specs:
        rec = run_case(spec, cap_mib, timeout)
        _show(rec)
        out.append(rec)
    return out


def run_pool(jobs, workers: int, max_mib: float, deadline: float) -> list[dict]:
    """jobs: (spec, cap_mib, timeout). Start a job only while the running jobs' caps fit in max_mib."""
    pending, results, running = list(jobs), [], []
    cv = threading.Condition()

    def worker(job):
        spec, cap, timeout = job
        timeout = max(1.0, min(timeout, deadline - time.time()))
        rec = run_case(spec, cap, timeout)
        with cv:
            results.append(rec)
            running.remove(job)
            _show(rec)
            cv.notify_all()

    with cv:
        while pending or running:
            started = False
            for job in list(pending):
                used = sum(j[1] for j in running)
                if len(running) < workers and used + job[1] <= max_mib and time.time() < deadline - 5:
                    pending.remove(job)
                    running.append(job)
                    threading.Thread(target=worker, args=(job,), daemon=True).start()
                    started = True
            if pending and not running and not started:
                for spec, cap, _ in pending:  # cannot start: out of time or larger than the budget
                    results.append(spec | {"status": "not_started", "cap_mib": cap})
                pending.clear()
                break
            cv.wait(timeout=5)
    return results


def main():
    if len(sys.argv) > 2 and sys.argv[1] == "one":
        print(json.dumps(one(json.loads(sys.argv[2]))))
        return
    ap = argparse.ArgumentParser()
    ap.add_argument("study", choices=["pilot", "main"])
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--max-mib", type=float, default=2000)
    ap.add_argument("--max-minutes", type=float, default=10)
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    t0 = time.perf_counter()
    if args.study == "pilot":
        records = run_serial(PILOT, cap_mib=args.max_mib, timeout=args.max_minutes * 60)
        name = args.out or "dewangan_classes_pilot.json"
        settings = {"workers": 1, "cap_mib": args.max_mib}
    else:
        records = run_pool(MAIN, args.workers, args.max_mib, time.time() + args.max_minutes * 60)
        name = args.out or "dewangan_classes.json"
        settings = {"workers": args.workers, "max_mib": args.max_mib, "max_minutes": args.max_minutes}
    payload = {"environment": environment(), "settings": settings,
               "wall_seconds": round(time.perf_counter() - t0, 1), "records": records}
    print("wrote", write(name, payload))


if __name__ == "__main__":
    main()
