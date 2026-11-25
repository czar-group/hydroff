"""hydroff against Codex's independent high-n reference (validation/independent_codex_highn/).

The reference integrates the defining integral with unexpanded Laguerre recurrences, a rotated radial
contour and direct angular quadrature at 100-180 digits, and stores 40 digits. Its five cases have both
principal quantum numbers large (25 to 50), including (40,0,0) -> (40,1,0) at q = 0.1, where the
series that hydroff sums exactly cancels by about 10^20.
"""

import json
from fractions import Fraction
from pathlib import Path

from hydroff import compute

REFERENCE = Path(__file__).resolve().parents[1] / "validation" / "independent_codex_highn" / "results.json"


def test_high_n_cases_agree_with_independent_quadrature():
    records = json.loads(REFERENCE.read_text(encoding="utf-8"))["records"]
    assert len(records) == 5
    for rec in records:
        f = compute(tuple(rec["initial"]), tuple(rec["final"]), rec["rho"], rec["q"], digits=42).form_factor_aligned
        assert f.target_met and not f.exact_zero
        re_ref, im_ref = Fraction(rec["F"]["real"]), Fraction(rec["F"]["imag"])
        diff = abs(complex(float(Fraction(f.real) - re_ref), float(Fraction(f.imag) - im_ref)))
        scale = abs(complex(float(re_ref), float(im_ref)))
        assert diff <= 1e-38 * scale, (rec["initial"], rec["final"], diff / scale)
