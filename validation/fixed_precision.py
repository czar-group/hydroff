"""What fixed-precision arithmetic would give for the same series, and how much precision it needs.

For each case, every term c_j J_{l,s} of the radial sums is computed exactly, converted to P decimal
digits (numerator and denominator converted separately, then divided, so to within a few units in the
last place), and summed in P-digit arithmetic (mpmath). The angular factors and the normalization also
enter at P digits. This isolates the cancellation in the sum: real implementations also round the
terms themselves. The result is compared with hydroff's value at 30 digits, whose midpoint is accurate to
about 1e-42, the floor of the 100-digit column. 'cancellation' is sum|t_j| / |sum t_j|, the worst over l;
'digits_needed_for_10_correct' is the prediction ceil(log10(cancellation)) + 10, not a measurement.

Run from the package root:  python validation/fixed_precision.py
"""

from __future__ import annotations

import math
import time
from fractions import Fraction

import mpmath
from flint import fmpq

from _common import environment, mid, peak_rss_mib, write
import hydroff
from hydroff.exact import Number, Precision
from hydroff.radial import moments, product_coefficients

PRECISIONS = (16, 32, 50, 100)


def fixed_precision_aligned(res, s1, s2, rho: fmpq, q: fmpq, dps: int):
    """The aligned F with every I_l summed at dps digits; also the worst cancellation ratio."""
    n1, l1, _ = s1
    n2, l2, _ = s2
    pieces = res.exact
    c = product_coefficients(n1, l1, n2, l2, rho)
    delta = fmpq(1, n1) + 1 / (rho * n2)
    parity = (l1 + l2) % 2
    with mpmath.workdps(dps):
        def to_mpf(x: fmpq):
            return mpmath.mpf(int(x.p)) / int(x.q)
        norm = Number.from_exact(pieces.normalization, Precision(digits=dps + 5))
        norm = mpmath.mpf(str(norm.real))
        total, worst = mpmath.mpf(0), 1.0
        for l in pieces.ls:
            w = Number.from_exact(pieces.angular_aligned[l], Precision(digits=dps + 5))
            w = mpmath.mpf(str(w.imag if parity else w.real))
            if w == 0 or (q == 0 and l > 0):
                continue
            terms = [cj * jm for cj, jm in zip(c, moments(l, l1 + l2 - l, len(c), delta, q))]
            exact_il = sum(terms, fmpq(0))
            if exact_il != 0:
                worst = max(worst, float(sum(abs(t) for t in terms) / abs(exact_il)))
            s = mpmath.mpf(0)
            for t in terms:
                s += to_mpf(t)
            total += norm * w * s
        return mpmath.nstr(total, dps + 2), worst  # a string at full working precision


CASES = []
for n in (10, 20, 30, 40, 50, 75, 100):
    CASES += [((n, 0, 0), (n, 1, 0)), ((n, n // 2, 1), (n - 1, n // 2 - 1, 1))]
POINTS = [("1.31", "0.1"), ("1.31", "0.66"), ("1", "0.66")]


def main():
    records = []
    for s1, s2 in CASES:
        for rho_s, q_s in POINTS:
            rho, q = hydroff.to_rational(rho_s), hydroff.to_rational(q_s)
            res = hydroff.compute(s1, s2, rho_s, q_s, hydroff.FORM_FACTOR_TARGETS + hydroff.INTERMEDIATE_TARGETS, digits=30)
            f = res.form_factor_aligned
            exact = mid(f.ball.real) if f.ball.imag == 0 else mid(f.ball.imag)
            rec = {"initial": s1, "final": s2, "rho": rho_s, "q": q_s, "F": str(f)}
            for p in PRECISIONS:
                t0 = time.perf_counter()
                approx, cancel = fixed_precision_aligned(res, s1, s2, rho, q, p)
                rel = abs(Fraction(str(approx)) - exact) / abs(exact) if exact != 0 else None
                rec[f"relative_error_at_{p}_digits"] = None if rel is None else float(rel)
                rec[f"seconds_at_{p}_digits"] = round(time.perf_counter() - t0, 4)
            rec["log10_cancellation"] = round(math.log10(cancel), 2)
            rec["digits_needed_for_10_correct"] = math.ceil(math.log10(cancel)) + 10
            records.append(rec)
            print(s1, s2, rho_s, q_s, f"cancel=1e{math.log10(cancel):.1f}",
                  " ".join(f"{p}:{rec[f'relative_error_at_{p}_digits']:.0e}" for p in PRECISIONS))
    write("fixed_precision.json", {"environment": environment(), "precisions": PRECISIONS,
                                   "peak_rss_mib": round(peak_rss_mib(), 1), "records": records})


if __name__ == "__main__":
    main()
