"""Tests added after Codex's review of the core implementation."""

import json
from fractions import Fraction
from pathlib import Path

import mpmath
from flint import acb, arb, fmpq

from conftest import to_mpc
from hydroff import compute, exact_pieces, form_factor, to_rational
from hydroff.config import build_jobs, run_config
from hydroff.exact import Exact, Number, Precision, Radicand

REFERENCE = Path(__file__).resolve().parents[1] / "validation" / "independent_codex" / "results.json"


def full(number):
    return to_mpc(number.ball)


def covers(number, true) -> bool:
    printed = mpmath.mpc(mpmath.mpf(number.real), mpmath.mpf(number.imag))
    return abs(printed - true) <= mpmath.mpf(number.error_bound)


def test_independent_numerical_integration_references():
    """Codex's integration of Eq. (1) of the paper (no Rayleigh, 3j or 2F1): ten general-direction cases."""
    mpmath.mp.dps = 60
    for case in json.loads(REFERENCE.read_text())["results"]:
        inp, finest = case["inputs"], case["runs"][-1]
        res = compute(tuple(inp["initial"]), tuple(inp["final"]), inp["rho"], inp["q"], ("form_factor_general",), 40)
        ours = res.form_factor_general.evaluate(inp["theta_q"], inp["phi_q"], digits=40)
        ref = mpmath.mpc(mpmath.mpf(finest["re"]), mpmath.mpf(finest["im"]))
        est = case["error_estimate"]
        quad = sum(mpmath.mpf(est[c]["absolute_estimate"]) - mpmath.mpf(est[c]["serialization_difference"])
                   for c in ("re", "im"))
        allowed = mpmath.mpf(ours.error_bound) + quad + mpmath.mpf(10) ** -44 * abs(ref)
        assert abs(full(ours) - ref) <= allowed, case["id"]


def test_bound_covers_negative_imaginary_complex_and_cancelling_values():
    mpmath.mp.dps = 120
    sqrt2, sqrt3 = mpmath.sqrt(2), mpmath.sqrt(3)
    cases = [
        (Exact.term(fmpq(-1, 3), Radicand().times_int(2)), -sqrt2 / 3),
        (Exact.term(fmpq(5, 7), Radicand().times_int(3), ipow=1), 1j * 5 * sqrt3 / 7),
        (Exact.term(fmpq(5, 7), Radicand().times_int(3), ipow=3, pi2=-1), -1j * 5 * sqrt3 / (7 * mpmath.sqrt(mpmath.pi))),
    ]
    # Heavy cancellation: sqrt(2) - a sqrt(3) with a = 34-digit rational approximation of sqrt(2/3).
    a = Fraction(str(mpmath.nstr(mpmath.sqrt(mpmath.mpf(2) / 3), 34)))
    cancel = Exact.total([Exact.term(fmpq(1), Radicand().times_int(2)),
                          Exact.term(-fmpq(a.numerator, a.denominator), Radicand().times_int(3))])
    cases.append((cancel, sqrt2 - mpmath.mpf(a.numerator) / a.denominator * sqrt3))
    for value, true in cases:
        for digits in (10, 40):
            num = Number.from_exact(value, Precision(digits=digits))
            assert num.target_met and covers(num, true), (value, digits)
    # A genuinely complex evaluated value.
    num = Number.from_evaluator(lambda: acb(arb(1) / 3, -arb(2).sqrt()), Precision(digits=30))
    assert num.target_met and covers(num, mpmath.mpc(mpmath.mpf(1) / 3, -sqrt2))


def test_floor_dominated_and_unmet_precision_exits():
    mpmath.mp.dps = 120
    tiny = Exact.term(fmpq(1, 10**60), Radicand().times_int(2))  # sqrt(2) * 1e-60
    floor = Number.from_exact(tiny, Precision(digits=10, abs_floor=Fraction(1, 10**50)))
    assert floor.target_met and covers(floor, mpmath.sqrt(2) * mpmath.mpf(10) ** -60)
    capped = Number.from_exact(Exact.term(fmpq(1), Radicand().times_int(2)), Precision(digits=40, max_bits=64))
    assert not capped.target_met and capped.rigorous and covers(capped, mpmath.sqrt(2))


def test_default_accuracy_is_purely_relative():
    mpmath.mp.dps = 60
    f = form_factor(50, 49, 49, 50, 49, 49, "1.31", "15")  # about 3e-269
    assert f.target_met
    assert mpmath.mpf(f.error_bound) <= mpmath.mpf(10) ** -10 * abs(full(f))
    hundred = form_factor(16, 15, 3, 14, 3, 3, "1.30937", "16.72", digits=100)
    assert hundred.target_met and len(hundred.real.split("e")[0].replace("-", "").replace(".", "")) == 102


def test_unprovable_zero_at_an_angle_stops_honestly():
    """F(2p0 -> 1s) ~ cos(theta) vanishes at pi/2, which Arb cannot prove; the loop must stop at its cap."""
    import time
    res = compute((2, 1, 0), (1, 0, 0), "1.31", "2", ("form_factor_general",))
    start = time.perf_counter()
    at = res.form_factor_general.evaluate("pi/2", 0)
    assert time.perf_counter() - start < 10
    assert not at.target_met and not at.exact_zero and at.rigorous
    assert mpmath.mpf(at.error_bound) < mpmath.mpf(10) ** -10000  # an absolute bound near 2^-65536


def test_q0_overlap_with_unequal_radii():
    """<2s, a2 | 1s, a1> = (sqrt 2 / rho^(3/2)) (2/d^3 - 3/(rho d^4)), d = 1 + 1/(2 rho); zero at rho = 1."""
    mpmath.mp.dps = 40
    for rho in ("0.5", "1.31", "3"):
        r = mpmath.mpf(rho)
        d = 1 + 1 / (2 * r)
        expected = mpmath.sqrt(2) / r ** mpmath.mpf(1.5) * (2 / d**3 - 3 / (r * d**4))
        assert abs(full(form_factor(1, 0, 0, 2, 0, 0, rho, 0, digits=30)) - expected) < mpmath.mpf(10) ** -30
    assert exact_pieces((1, 0, 0), (2, 0, 0), 1, 0).form_factor_aligned.is_zero


def test_float_inputs_are_exact_binary_and_settings_round_trip():
    assert to_rational(1.31) != to_rational("1.31") == fmpq(131, 100)
    assert to_rational(1.31) == fmpq(*Fraction(1.31).as_integer_ratio())
    res = compute((2, 1, 0), (2, 1, 0), 1.31, "0.66", ("form_factor_aligned",), abs_floor="1.23456789e-50")
    assert res.to_dict()["abs_floor"] == "1.23456789e-50"
    assert res.to_dict()["rho"] == str(to_rational(1.31))


def test_general_swap_symmetry():
    """C'_l(s2 -> s1; 1/rho, q rho) = (-1)^(l+m) conj(C_l(s1 -> s2; rho, q)), m = m1 - m2."""
    mpmath.mp.dps = 40
    for s1, s2 in [((3, 2, 1), (2, 1, 0)), ((5, 3, -2), (4, 3, 1)), ((4, 1, 1), (2, 1, -1))]:
        rho, q = fmpq(131, 100), fmpq(7, 10)
        a = compute(s1, s2, rho, q, ("form_factor_general",), 30).form_factor_general
        b = compute(s2, s1, 1 / rho, q * rho, ("form_factor_general",), 30).form_factor_general
        assert b.m == -a.m
        for ta, tb in zip(a.terms, b.terms):
            expected = (-1) ** (ta.l + a.m) * mpmath.conj(full(ta.coefficient))
            assert abs(full(tb.coefficient) - expected) <= mpmath.mpf(10) ** -28 * max(abs(expected), 1)


def test_abs_squared_and_direction_average():
    """Exact |F|^2, and (1/4pi) int |F|^2 for 1s -> 2p(+1): A^2 * 2/3, A = 4 d q / (rho^(5/2) (d^2+q^2)^3)."""
    mpmath.mp.dps = 40
    f = form_factor(3, 2, 1, 2, 1, 1, "1.31", "2", digits=30)
    assert abs(full(f.abs_squared(digits=30)) - abs(full(f)) ** 2) < mpmath.mpf(10) ** -32
    for rho, q in (("1.31", "15"), ("0.4", "2")):
        r, qq = mpmath.mpf(rho), mpmath.mpf(q)
        d = 1 + 1 / (2 * r)
        amp = 4 * d * qq / (r ** mpmath.mpf(2.5) * (d * d + qq * qq) ** 3)
        avg = compute((1, 0, 0), (2, 1, 1), rho, q, ("form_factor_general",), 30) \
            .form_factor_general.direction_average_abs_squared(digits=30)
        assert avg.target_met and abs(full(avg) - amp**2 * 2 / 3) <= mpmath.mpf(10) ** -30 * amp**2
    # Exact values from different final states add exactly.
    parts = [compute((2, 1, 0), (2, 1, m2), "1.31", "2", ("form_factor_general",)).form_factor_general
             .direction_average_abs_squared().exact for m2 in (-1, 0, 1)]
    total = Number.from_exact(Exact.total(parts), Precision(digits=20))
    assert total.target_met and not total.exact_zero


def test_targets_compute_only_what_is_needed():
    p = exact_pieces((3, 2, 1), (2, 1, 0), "1.31", "2", ("normalization",))
    assert p.normalization is not None and p.radial_integral is None and p.wigner_product is None
    p = exact_pieces((3, 2, 1), (2, 1, 0), "1.31", "2", ("form_factor_aligned",))  # m1 != m2: known zero
    assert p.form_factor_aligned.is_zero and p.radial_integral is None


def test_config_drops_duplicate_jobs():
    cfg = {"parameters": {"rho": "1.31", "q": "2"},
           "transition": [{"initial": [2, 1, 0], "final": [2, 1, 0]}],
           "sweep": [{"initial": [2, 1, 0], "n2": [2, 2]}],
           "run": {"targets": ["form_factor_aligned"]}}
    jobs, duplicates = build_jobs(cfg)
    assert duplicates == 1 and len(jobs) == 4  # sweep n2 = 2: (2,0,0), (2,1,-1), (2,1,0), (2,1,1)
    assert run_config(cfg)["duplicate_jobs_removed"] == 1
