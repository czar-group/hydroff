"""Cost of more significant digits, with every other input fixed.

The exact part (all sums) does not depend on the requested digits; only the final
Arb evaluation does.  For each case this records
- exact_s: building the exact value (cold caches), done once;
- eval_s[digits]: rigorous decimal evaluation of that exact value at each digit count;
- total_s[digits]: a complete cold call (clear caches, compute, evaluate),
and checks that every result meets its target and that results at different
digits agree within their bounds.

Run from hydroff/:  python validation/digits_scaling.py
"""

from __future__ import annotations

import statistics
import sys
from fractions import Fraction

from _common import Timer, environment, peak_rss_mib, write
import hydroff
from hydroff.exact import Number, Precision

sys.set_int_max_str_digits(0)  # parsing 10,000-digit printed values exceeds Python's default 4300-digit limit

DIGITS = [10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10000]
RHO, Q = "1.30937", "16.72"  # rough pionic-helium point, Z = 2, bound -> bound kinematics (examples/decay_rate/README.md)
CASES = [
    ("small aligned F (3,2,1)->(2,1,1)", (3, 2, 1), (2, 1, 1), "aligned"),
    ("pionic aligned F (16,15,3)->(14,3,3)", (16, 15, 3), (14, 3, 3), "aligned"),
    ("n=50 aligned F (50,25,3)->(50,24,3)", (50, 25, 3), (50, 24, 3), "aligned"),
    ("pionic general expansion (16,15,3)->(14,3,2), all C_l", (16, 15, 3), (14, 3, 2), "general"),
    ("pionic F at theta=pi/3, phi=0.25 (16,15,3)->(14,3,2)", (16, 15, 3), (14, 3, 2), "angle"),
    ("pionic direction-averaged |F|^2 (16,15,3)->(14,3,2)", (16, 15, 3), (14, 3, 2), "average"),
]


def exact_values(s1, s2, kind):
    targets = ("form_factor_aligned",) if kind == "aligned" else ("form_factor_general",)
    return hydroff.exact_pieces(s1, s2, RHO, Q, targets)


def evaluate(pieces, kind, digits):
    p = Precision(digits=digits)
    if kind == "aligned":
        return [Number.from_exact(pieces.form_factor_aligned, p)]
    terms = tuple(hydroff.HarmonicTerm(l, pieces.m, Number.from_exact(c, p))
                  for l, c in pieces.general_coefficients.items())
    if kind == "general":
        return [t.coefficient for t in terms]
    expansion = hydroff.HarmonicExpansion(pieces.m, terms, p)
    if kind == "angle":
        return [expansion.evaluate("pi/3", "0.25")]
    return [expansion.direction_average_abs_squared()]


def agree(a: Number, b: Number) -> bool:
    diff = abs(Fraction(a.real) - Fraction(b.real)) + abs(Fraction(a.imag) - Fraction(b.imag))
    return diff <= Fraction(a.error_bound) + Fraction(b.error_bound)


def main():
    rows = []
    for label, s1, s2, kind in CASES:
        hydroff.clear_caches()
        with Timer() as t_exact:
            pieces = exact_values(s1, s2, kind)
        row = {"case": label, "initial": s1, "final": s2, "rho": RHO, "q": Q,
               "exact_s": round(t_exact.wall, 5), "eval_s": {}, "total_s": {}, "all_targets_met": True,
               "consistent_across_digits": True}
        reference = None
        for digits in DIGITS:
            times = []
            for _ in range(3):
                with Timer() as t:
                    values = evaluate(pieces, kind, digits)
                times.append(t.wall)
            row["eval_s"][digits] = round(statistics.median(times), 5)
            hydroff.clear_caches()
            with Timer() as t_total:
                evaluate(exact_values(s1, s2, kind), kind, digits)
            row["total_s"][digits] = round(t_total.wall, 5)
            row["all_targets_met"] &= all(v.target_met for v in values)
            if reference is not None:
                row["consistent_across_digits"] &= all(agree(a, b) for a, b in zip(reference, values))
            reference = values
        row["value_10_digits"] = str(evaluate(pieces, kind, 10)[0])
        rows.append(row)
        print(label, "exact", row["exact_s"], "eval", row["eval_s"], "met", row["all_targets_met"],
              "consistent", row["consistent_across_digits"])
    write("digits_scaling.json", {"environment": environment(), "digits": DIGITS, "cases": rows,
                                  "peak_rss_mib": round(peak_rss_mib(), 1)})


if __name__ == "__main__":
    main()
