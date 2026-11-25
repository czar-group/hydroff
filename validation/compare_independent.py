"""Compare hydroff with Codex's independent numerical integration of Eq. (1) of the paper.

The reference (independent_codex/results.json) evaluates the defining integral with
Cartesian harmonics, analytic radial and azimuthal integrals and Gauss-Legendre polar
quadrature; it uses no Rayleigh expansion, 3j symbols or hypergeometric functions.
Its errors are estimates; hydroff's are rigorous.

Run from hydroff/:  python validation/compare_independent.py
"""

from __future__ import annotations

import json
from fractions import Fraction

from _common import HERE, environment, write
import hydroff


def main():
    ref = json.loads((HERE / "independent_codex" / "results.json").read_text())
    rows, worst = [], Fraction(0)
    for case in ref["results"]:
        inp = case["inputs"]
        finest = case["runs"][-1]  # order-72 Gauss-Legendre at 90 digits, printed to ~45 digits
        res = hydroff.compute(tuple(inp["initial"]), tuple(inp["final"]), inp["rho"], inp["q"],
                              ("form_factor_general",), digits=40)
        ours = res.form_factor_general.evaluate(inp["theta_q"], inp["phi_q"], digits=40)
        d_re = Fraction(ours.real) - Fraction(finest["re"])
        d_im = Fraction(ours.imag) - Fraction(finest["im"])
        diff = (float(d_re) ** 2 + float(d_im) ** 2) ** 0.5
        scale = (float(Fraction(finest["re"])) ** 2 + float(Fraction(finest["im"])) ** 2) ** 0.5
        # Codex's quadrature + round-off estimate, without its 21-digit serialization term,
        # plus 1e-44 relative for the 45-digit printing of the finest run.
        est = case["error_estimate"]
        quad = sum(float(Fraction(est[c]["absolute_estimate"]) - Fraction(est[c]["serialization_difference"]))
                   for c in ("re", "im"))
        allowed = float(Fraction(ours.error_bound)) + quad + 1e-44 * scale
        rel = Fraction(diff) / Fraction(scale)
        worst = max(worst, rel)
        rows.append({"id": case["id"], **inp, "hydroff": str(ours), "reference_re": finest["re"],
                     "reference_im": finest["im"], "abs_difference": diff, "rel_difference": float(rel),
                     "allowed": allowed, "within_bound_plus_estimate": diff <= allowed})
        print(case["id"], ours, f"rel.diff={float(rel):.2e}", "OK" if diff <= allowed else "OUTSIDE")
    write("compare_independent.json", {"environment": environment(), "reference_script_sha256": ref["script_sha256"],
                                       "max_relative_difference": float(worst), "cases": rows})


if __name__ == "__main__":
    main()
