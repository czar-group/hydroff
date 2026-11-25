"""Comparison with the values printed by an earlier program for the same form factor
(tests/earlier_reference.py): its signed listing and two tables of |F|.

Run from hydroff/:  python validation/earlier_program_comparison.py

The stored results of versions 0.1.0 to 0.3.0 have the earlier name paper_comparison.json.
"""

from __future__ import annotations

import sys
from fractions import Fraction

from _common import HERE, environment, mid, write
import hydroff

sys.path.insert(0, str(HERE.parent / "tests"))
from earlier_reference import LISTING, TABLE_1, TABLE_2  # noqa: E402


def full_value(number) -> Fraction:
    """The nonzero component (aligned F is real or purely imaginary), at full precision."""
    return mid(number.ball.real) if number.ball.imag == 0 else mid(number.ball.imag)


def main():
    appendix = []
    for (n1, l1, m1, n2, l2), printed in LISTING.items():
        f = hydroff.form_factor(n1, l1, m1, n2, l2, m1, "1", "0.66", digits=20)
        v = full_value(f)
        rel = abs(abs(v) - abs(Fraction(printed))) / abs(Fraction(printed))
        sign_ok = (v > 0) == (printed > 0) if (l1 + l2) % 2 == 0 else None
        appendix.append({"transition": [n1, l1, m1, n2, l2], "printed": printed, "hydroff": str(f),
                         "relative_difference_of_magnitude": float(rel), "sign_agrees": sign_ok,
                         "purely_imaginary": (l1 + l2) % 2 == 1})
        print(appendix[-1])
    tables = []
    for name, table in (("table 1", TABLE_1), ("table 2", TABLE_2)):
        for (n1, l1, m1, n2, l2, rho, q), printed in table.items():
            f = hydroff.form_factor(n1, l1, m1, n2, l2, m1, rho, q, digits=12)
            tables.append({"table": name, "transition": [n1, l1, m1, n2, l2], "rho": rho, "q": q,
                           "printed_abs": printed, "hydroff": str(f), "abs_hydroff": f"{abs(complex(f)):.6e}"})
            print(tables[-1])
    write("earlier_program_comparison.json", {
        "environment": environment(),
        "listing_max_relative_difference": max(r["relative_difference_of_magnitude"] for r in appendix),
        "listing_all_signs_agree": all(r["sign_agrees"] in (True, None) for r in appendix),
        "listing": appendix, "tables": tables})


if __name__ == "__main__":
    main()
