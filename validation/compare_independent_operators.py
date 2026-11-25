"""Compare hydroff's operator form factors with Codex's independent numerical integration.

The reference (independent_codex_operators/results.json, written by Codex) differentiates
explicit Cartesian hydrogenic wave functions, integrates radius and azimuth analytically and
uses Gauss-Legendre polar quadrature.  It uses neither the Schrodinger equation nor
integration-by-parts identities, and no Rayleigh expansion, 3j symbols, vector spherical
harmonics or hypergeometric functions.  Its errors are estimates; hydroff's are rigorous.

Run from hydroff/:  python validation/compare_independent_operators.py
"""

from __future__ import annotations

import json
from fractions import Fraction

from _common import HERE, environment, write
import hydroff


def ours(inp: dict) -> dict:
    s1, s2, rho, q = tuple(inp["initial"]), tuple(inp["final"]), inp["rho"], inp["q"]
    th, ph = inp["theta_q"], inp["phi_q"]
    res = hydroff.compute(s1, s2, rho, q, ("form_factor_general", "gradient", "gradient_final", "kinetic",
                                            "kinetic_final"), digits=40, radial_powers=(-1, 2))
    out = {"F": res.form_factor_general.evaluate(th, ph),
           "W_m1": res.radial_power[-1].evaluate(th, ph), "W_2": res.radial_power[2].evaluate(th, ph),
           "T_init": res.kinetic.evaluate(th, ph), "T_final": res.kinetic_final.evaluate(th, ph)}
    for name, g in (("G_init", res.gradient), ("G_final", res.gradient_final)):
        for axis, value in g.evaluate(th, ph).items():
            out[f"{name}_{axis}"] = value
    return out


def main():
    ref = json.loads((HERE / "independent_codex_operators" / "results.json").read_text())
    rows, worst, outside = [], 0.0, 0
    for case in ref["results"]:
        inp = case["inputs"]
        finest = case["runs"][-1]["values"]  # order 72 at 110 digits, printed to about 45 digits
        values = ours(inp)
        for name, quantity in case["quantities"].items():
            mine, theirs = values[name], finest[name]
            d_re = Fraction(mine.real) - Fraction(theirs["re"])
            d_im = Fraction(mine.imag) - Fraction(theirs["im"])
            diff = (float(d_re) ** 2 + float(d_im) ** 2) ** 0.5
            scale = (float(Fraction(theirs["re"])) ** 2 + float(Fraction(theirs["im"])) ** 2) ** 0.5
            # Codex's quadrature + round-off estimate without its 21-digit serialization term,
            # plus 1e-44 relative for the printing of the finest run.
            est = quantity["error_estimate"]
            quad = sum(float(Fraction(est[c]["absolute_estimate"]) - Fraction(est[c]["serialization_difference"]))
                       for c in ("re", "im"))
            allowed = float(Fraction(mine.error_bound)) + quad + 1e-44 * scale
            rel = diff / scale if scale else None
            if rel is not None:
                worst = max(worst, rel)
            ok = diff <= allowed
            outside += not ok
            rows.append({"id": case["id"], "quantity": name, "hydroff": str(mine), "exact_zero": mine.exact_zero,
                         "target_met": mine.target_met, "reference_re": theirs["re"], "reference_im": theirs["im"],
                         "abs_difference": diff, "rel_difference": rel, "allowed": allowed,
                         "within_bound_plus_estimate": ok})
            if not ok or name == "F":
                print(case["id"], name, mine, f"rel.diff={rel}", "OK" if ok else "OUTSIDE")
    summary = {"comparisons": len(rows), "outside": outside, "max_relative_difference_nonzero": worst}
    print(summary)
    write("compare_independent_operators.json", {"environment": environment(),
                                                 "reference_source_sha256": ref["source_sha256"],
                                                 **summary, "rows": rows})


if __name__ == "__main__":
    main()
