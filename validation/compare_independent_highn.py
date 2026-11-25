"""Compare hydroff with Codex's independent high-n reference (both principal quantum numbers large).

The reference (independent_codex_highn/) evaluates the defining integral with Laguerre polynomials
by recurrence at the nodes (not expanded), a rotated radial contour with Gauss-Laguerre quadrature
and direct Gauss-Legendre angular integration: no expanded Laguerre sums, hypergeometric moments or
3j symbols. Its five cases include (40,0,0) -> (40,1,0) at q = 0.1, where the series cancels by
about 10^20. Its errors are estimates from runs at 100, 140 and 180 digits; hydroff's are rigorous.

Run from the package root:  python validation/compare_independent_highn.py
"""

from __future__ import annotations

import json
from fractions import Fraction

from _common import HERE, environment, write
import hydroff


def main():
    ref = json.loads((HERE / "independent_codex_highn" / "results.json").read_text(encoding="utf-8"))
    rows, worst = [], Fraction(0)
    for rec in ref["records"]:
        initial, final = tuple(rec["initial"]), tuple(rec["final"])
        f = hydroff.compute(initial, final, rec["rho"], rec["q"], digits=45).form_factor_aligned
        theirs = complex(float(Fraction(rec["F"]["real"])), float(Fraction(rec["F"]["imag"])))
        d_re = Fraction(f.real) - Fraction(rec["F"]["real"])
        d_im = Fraction(f.imag) - Fraction(rec["F"]["imag"])
        diff = abs(complex(float(d_re), float(d_im)))
        rel = Fraction(diff) / Fraction(abs(theirs))
        allowed = float(Fraction(f.error_bound)) + float(Fraction(rec["error_estimate"]["absolute"]))
        worst = max(worst, rel)
        rows.append({"initial": initial, "final": final, "rho": rec["rho"], "q": rec["q"],
                     "hydroff": str(f), "codex": rec["F"], "relative_difference": float(rel),
                     "within_bound_plus_estimate": diff <= allowed, "hydroff_target_met": f.target_met})
        print(initial, final, f"rel. difference {float(rel):.1e}", "ok" if diff <= allowed else "OUTSIDE")
    write("compare_independent_highn.json", {"environment": environment(), "worst_relative_difference": float(worst),
                                              "rows": rows})


if __name__ == "__main__":
    main()
