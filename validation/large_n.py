"""Large-n study: does the paper's series lose accuracy, and does exact arithmetic fix it?

For each case this records
- the cancellation ratio max_l sum_j |c_j J_{l,j}| / |I_l| of the radial double sum;
- the relative error of the aligned F when the same series is summed in IEEE
  double precision (every term correctly rounded to double, then summed);
- the exact computation's runtime and whether its rigorous target is met.

Run from hydroff/:  python validation/large_n.py
"""

from __future__ import annotations

import math
from fractions import Fraction

from flint import fmpq

from _common import Timer, environment, mid, peak_rss_mib, write
import hydroff
from hydroff.exact import Number, Precision
from hydroff.radial import moments, product_coefficients


def as_float(x: fmpq) -> float:
    """float(fmpq) needs python-flint >= 0.7; this works from 0.6."""
    return int(x.p) / int(x.q)


def double_precision_form_factor(pieces: hydroff.ExactPieces, s1, s2, rho: fmpq, q: fmpq) -> tuple[float, float]:
    """Aligned F with each I_l summed in IEEE double; also the worst cancellation ratio.

    Every term c_j J_{l,s} is first rounded correctly to double, so the error
    measured is that of the summation alone, the effect behind the large-n
    problem.  The angular weights N A_l are also used in double precision.
    """
    n1, l1, _ = s1
    n2, l2, _ = s2
    c = product_coefficients(n1, l1, n2, l2, rho)
    delta = fmpq(1, n1) + 1 / (rho * n2)
    parity = (l1 + l2) % 2  # aligned F is real (even) or imaginary (odd)
    norm = complex(Number.from_exact(pieces.normalization, Precision(digits=17)))
    total, worst = 0.0, 1.0
    for l in pieces.ls:
        weight = norm * complex(Number.from_exact(pieces.angular_aligned[l], Precision(digits=17)))
        weight = weight.imag if parity else weight.real
        if weight == 0 or (q == 0 and l > 0):
            continue
        terms = [cj * jm for cj, jm in zip(c, moments(l, l1 + l2 - l, len(c), delta, q))]
        exact_il = sum(terms, fmpq(0))
        if exact_il != 0:
            worst = max(worst, as_float(sum(abs(t) for t in terms) / abs(exact_il)))
        float_il = 0.0
        for t in terms:  # plain left-to-right double-precision summation
            float_il += as_float(t)
        total += weight * float_il
    return total, worst


CASES = []
for n in (10, 14, 15, 20, 30, 40, 50):
    CASES += [((n, 0, 0), (n, 1, 0)),             # low l, dipole-like
              ((n, n // 2, 1), (n - 1, n // 2 - 1, 1)),  # intermediate l
              ((n, n - 1, n - 1), (n, n - 1, n - 1))]    # circular, elastic
CASES += [((16, 15, 3), (16, 15, 3)), ((16, 15, 0), (14, 13, 0)), ((70, 0, 0), (70, 0, 0)), ((100, 2, 0), (99, 1, 0))]
POINTS = [("1", "0.66"), ("1.31", "0.1"), ("1.31", "2"), ("1.31", "15")]


def main():
    records = []
    for (s1, s2) in CASES:
        for rho_s, q_s in POINTS:
            rho, q = hydroff.to_rational(rho_s), hydroff.to_rational(q_s)
            hydroff.clear_caches()
            with Timer() as t:
                res = hydroff.compute(s1, s2, rho_s, q_s, ("form_factor_aligned",), digits=10)
            f = res.form_factor_aligned
            exact_val = mid(f.ball.real) if f.ball.imag == 0 else mid(f.ball.imag)
            approx, cancel = double_precision_form_factor(res.exact, s1, s2, rho, q)
            rel_err = abs(Fraction(approx) - exact_val) / abs(exact_val) if exact_val != 0 else None
            records.append({
                "initial": s1, "final": s2, "rho": rho_s, "q": q_s,
                "F": str(f), "target_met": f.target_met, "exact_zero": f.exact_zero,
                "seconds_cold": round(t.wall, 4),
                "log10_cancellation": round(math.log10(cancel), 2),
                "double_precision_relative_error": None if rel_err is None else float(rel_err),
            })
            print(s1, s2, rho_s, q_s, f, f"cancel=1e{math.log10(cancel):.1f}",
                  f"double rel.err={float(rel_err) if rel_err is not None else None:.1e}", f"{t.wall:.3f}s")
    write("large_n.json", {"environment": environment(), "peak_rss_mib": round(peak_rss_mib(), 1),
                           "records": records})


if __name__ == "__main__":
    main()
