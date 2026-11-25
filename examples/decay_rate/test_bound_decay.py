"""Tests of the decay-rate example.  Run from the package root:
    python -m pytest -q examples/decay_rate
"""

import json
import sys
from fractions import Fraction
from pathlib import Path

import mpmath
import pytest
from flint import fmpq

sys.path.insert(0, str(Path(__file__).resolve().parent))
import bound_decay as bd  # noqa: E402
import hydroff  # noqa: E402

KIN = bd.kinematics()
RHO, Q = bd._fmpq(KIN.rho), bd._fmpq(KIN.q)


def test_kinematics_match_the_physics_report():
    d = {k: float(v) for k, v in KIN.to_dict()["decimal"].items()}
    assert abs(d["e_nu"] - 33.7633) < 1e-4 and abs(d["big_q"] - 32.8326) < 1e-4
    assert abs(d["rho"] - 1.30937) < 1e-5 and abs(d["q"] - 16.722) < 1e-3
    assert abs(d["p_free"] - 29.792) < 1e-3 and abs(float(KIN.r) - 1.2731) < 1e-4


@pytest.mark.parametrize("n1,l1,n2,l2,m1_values", [
    (17, 16, 1, 0, (16, 0, -7)),
    (17, 16, 3, 2, (16, 3)),
    (5, 3, 4, 2, (3, 1, -2, 0)),
    (4, 1, 6, 3, (1, 0, -1)),
])
def test_scalar_block_is_the_m2_sum_of_hydroff_averages_for_every_m1(n1, l1, n2, l2, m1_values):
    a, _ = bd.scalar_block(n1, l1, n2, l2, KIN.rho, KIN.q)
    for m1 in m1_values:
        total = hydroff.Exact.total([
            hydroff.compute((n1, l1, m1), (n2, l2, m2), RHO, Q, ("form_factor_general",))
            .form_factor_general.direction_average_abs_squared().exact for m2 in range(-l2, l2 + 1)])
        assert bd._real_rational(total) == a, m1


@pytest.mark.parametrize("n1,l1,n2,l2,m1_values", [
    (17, 16, 1, 0, (16, -3)),
    (17, 16, 2, 1, (0, 9)),
    (17, 16, 5, 4, (16,)),
    (6, 2, 3, 1, (2, 0, -1)),
    (4, 3, 7, 5, (3, -2)),
])
def test_identity_route_equals_the_direct_gradient_route(n1, l1, n2, l2, m1_values):
    """A and C from the rational sums and the operator identity equal the m2 sums of the full
    F and gradient form factors, exactly, for every m1 tried."""
    b = bd.block(n1, l1, n2, l2, KIN)
    for m1 in m1_values:
        assert bd.direct_block(n1, l1, m1, n2, l2, KIN.rho, KIN.q) == (b.a, b.c), m1


@pytest.mark.parametrize("n1", [2, 5, 16, 17])
def test_circular_to_1s_closed_forms(n1):
    """A = [(2/n)^(2n+1) (4/rho^3) 4^n (n!)^2 beta^2 q^(2n-2)] / [(2n)! (beta^2 + q^2)^(2n+2)] and
    C = (-c_L - q) A with c_L = (1/rho) [L beta^2/q - (L+2) q] / (2 (L+1) beta) (Codex's derivation)."""
    from math import factorial
    big_l, beta = n1 - 1, fmpq(1, n1) + 1 / RHO
    a = (fmpq(2, n1) ** (2 * n1 + 1) * 4 / RHO**3 * 4**n1 * factorial(n1) ** 2 * beta**2 * Q ** (2 * n1 - 2)
         / (factorial(2 * n1) * (beta**2 + Q**2) ** (2 * n1 + 2)))
    c_l = (1 / RHO) * (big_l * beta**2 / Q - (big_l + 2) * Q) / (2 * (big_l + 1) * beta)
    b = bd.block(n1, big_l, 1, 0, KIN)
    assert b.a == a and b.c == (-c_l - Q) * a


def _float(x: fmpq) -> float:
    return float(Fraction(int(x.p), int(x.q)))


def test_benchmark_16_15_to_1s():
    """Codex's analytic first-order value: Gamma/(Gamma_free <|F|^2>) = 1.4782."""
    b = bd.block(16, 15, 1, 0, KIN)
    r = bd.rates(b.a, b.c, KIN)
    assert abs(_float(r["scalar_plus_vector"] / b.a) - 1.4782) < 1e-4
    assert r["scalar"] / b.a == bd._fmpq(KIN.r)


def test_17_16_to_1s_against_codex_independent_values():
    """Codex's independent calculation (analytic circular -> 1s formulas at 80 and
    120 digits), rounded to 18 significant digits."""
    d = lambda x: bd.decimal(x, 18)  # noqa: E731
    assert d(KIN.e_nu) == "3.37633152943737861e+1" and d(KIN.big_q) == "3.28326234401693676e+1"
    assert d(KIN.q) == "1.67217567349000581e+1" and d(KIN.rho) == "1.30937465203476670e+0"
    assert d(KIN.s) == "1.96346735338185149e+0" and d(KIN.p_free) == "2.97921409098774452e+1"
    assert d(KIN.j) == "9.91268747456029160e-1" and d(KIN.r) == "1.27314584185821511e+0"
    b = bd.block(17, 16, 1, 0, KIN)
    r = bd.rates(b.a, b.c, KIN)
    assert d(b.a) == "2.81487010891061731e-81"
    assert d(r["scalar"]) == "3.58374017453053352e-81"
    assert d(r["scalar_plus_vector"]) == "4.16153317968138128e-81"
    assert d(r["ratio"]) == "1.16122625441911064e+0"


def test_ranges_channels_and_output(tmp_path):
    assert bd.parse_values("1-3,5") == [1, 2, 3, 5] and bd.parse_values("all") is None
    out = tmp_path / "r.json"
    result = bd.main(["--initial", "5", "3", "--n2", "1-4", "--l2", "0-1", "--channel", "6", "5",
                      "--channel", "1", "0", "-o", str(out)])
    assert result["inputs"]["blocks_summed"] == 1 + 2 + 2 + 2
    assert [c["label"] for c in result["channels"]] == ["(6,5)", "(1,0)"]
    saved = json.loads(out.read_text())
    assert saved["total"] == result["total"]
    blocks = {(b["n2"], b["l2"]): b for b in saved["blocks"]}
    total = sum(mpmath.mpf(b["A"]) for b in blocks.values())
    assert abs(total - mpmath.mpf(saved["total"]["A"])) <= 1e-13 * total
    rate = lambda row, k: mpmath.mpf(row[k])  # noqa: E731
    for k in ("rate_scalar", "rate_scalar_plus_vector"):
        total = sum(rate(b, k) for b in blocks.values())
        assert abs(total - rate(saved["total"], k)) <= 1e-11 * total
    with pytest.raises(ValueError):
        bd.compute(5, 3, [1], [3])  # l2 = 3 is not allowed for n2 = 1


def test_repeated_values_and_iterators():
    once = bd.compute(5, 3, [1, 2], [0, 1], channels=())
    assert bd.compute(5, 3, [2, 1, 1], [0, 0, 1], channels=())["total"] == once["total"]
    lazy = bd.compute(5, 3, iter([1, 2]), iter([0, 1]), channels=iter([(1, 0)]))
    assert lazy["total"] == once["total"] and lazy["inputs"]["channels"] == [[1, 0]]


def test_forbidden_decay_is_rejected():
    with pytest.raises(ValueError):
        bd.kinematics(bd.Constants(m_pi="100"))
    with pytest.raises(ValueError):
        bd.kinematics(bd.Constants(z=0))


def test_other_constants_change_the_kinematics():
    kin = bd.kinematics(bd.Constants(z=1))
    assert kin.q == 2 * KIN.q and kin.rho == KIN.rho
    assert Fraction(bd.Constants().m_pi) == Fraction("139.57039")
