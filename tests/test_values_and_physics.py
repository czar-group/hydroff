"""Checks against an earlier program's printed values (earlier_reference.py) and against closed
forms derived independently of the package."""

import itertools

import mpmath
import pytest
from flint import fmpq

from conftest import to_mpc
from hydroff import FORM_FACTOR_TARGETS, INTERMEDIATE_TARGETS, compute, exact_pieces, form_factor
from earlier_reference import LISTING, TABLE_1, TABLE_2


def full(number) -> mpmath.mpc:
    return to_mpc(number.ball)


@pytest.mark.parametrize("key", sorted(LISTING))
def test_earlier_listing_signed_values(key):
    n1, l1, m1, n2, l2 = key
    mpmath.mp.dps = 30
    got = full(form_factor(n1, l1, m1, n2, l2, m1, "1", "0.66", digits=20))
    ref = LISTING[key]
    if (l1 + l2) % 2 == 0:
        assert got.imag == 0
        assert abs(got.real - ref) <= 1e-12 * abs(ref)
    else:
        # Odd l1 + l2: F = i^l (...) is purely imaginary.  The earlier program
        # prints a real number here; only the magnitude is comparable.
        assert got.real == 0
        assert abs(abs(got.imag) - abs(ref)) <= 1e-12 * abs(ref)


@pytest.mark.parametrize("key", sorted(TABLE_1) + sorted(TABLE_2))
def test_printed_magnitudes(key):
    n1, l1, m1, n2, l2, rho, q = key
    printed = TABLE_1.get(key, TABLE_2.get(key))
    got = abs(complex(form_factor(n1, l1, m1, n2, l2, m1, rho, q)))
    digits = 2 if printed == 6.6e-7 else 3
    assert f"{got:.{digits - 1}e}" == f"{printed:.{digits - 1}e}"


def states(nmax):
    for n in range(1, nmax + 1):
        for l in range(n):
            for m in range(-l, l + 1):
                yield (n, l, m)


def test_orthonormality_at_q0_exact():
    for s1, s2 in itertools.product(list(states(4)), repeat=2):
        pieces = exact_pieces(s1, s2, 1, 0)
        f = pieces.form_factor_aligned
        if s1 == s2:
            assert f.terms == ((1, fmpq(1)),) and f.ipow == 0, (s1, s2)
        else:
            assert f.is_zero, (s1, s2)
        general = {l: c for l, c in pieces.general_coefficients.items() if not c.is_zero}
        assert list(general) == ([0] if s1 == s2 else []), (s1, s2)


def test_1s_to_1s_closed_form_unequal_radii():
    """F = 8 delta / (rho^(3/2) (delta^2 + q^2)^2), delta = 1 + 1/rho."""
    mpmath.mp.dps = 40
    for rho, q in [("1", "0.66"), ("1.31", "15"), ("0.1", "0.1"), ("10", "100"), ("2.5", "0")]:
        r, qq = mpmath.mpf(rho), mpmath.mpf(q)
        d = 1 + 1 / r
        expected = 8 * d / (r ** mpmath.mpf(1.5) * (d * d + qq * qq) ** 2)
        got = full(form_factor(1, 0, 0, 1, 0, 0, rho, q, digits=30))
        assert abs(got - expected) <= mpmath.mpf(10) ** -32 * abs(expected), (rho, q)


def f_1s_2p0(rho, q):
    """<2p0, a2 | exp(i q z) | 1s, a1> = i 8 q delta / (sqrt(2) rho^(5/2) (delta^2+q^2)^3), delta = 1 + 1/(2 rho).

    Derived by hand from phi_100 = exp(-r)/sqrt(pi) and
    phi_210 = r exp(-r/(2 rho)) cos(theta) / (4 sqrt(2 pi) rho^(5/2)).
    """
    d = 1 + 1 / (2 * rho)
    return 1j * 8 * q * d / (mpmath.sqrt(2) * rho ** mpmath.mpf(2.5) * (d * d + q * q) ** 3)


def test_1s_to_2p_aligned_and_general_phase():
    """General direction: F(q_hat) = F_aligned(1s->2p0) sqrt(4 pi/3) conj(Y_1m2(q_hat))."""
    mpmath.mp.dps = 40
    for rho, q in [("1", "0.66"), ("1.31", "15"), ("0.4", "2")]:
        r, qq = mpmath.mpf(rho), mpmath.mpf(q)
        aligned = f_1s_2p0(r, qq)
        got = full(form_factor(1, 0, 0, 2, 1, 0, rho, q, digits=30))
        assert abs(got - aligned) <= mpmath.mpf(10) ** -32 * abs(aligned)
        for m2 in (-1, 0, 1):
            res = compute((1, 0, 0), (2, 1, m2), rho, q, ("form_factor_general",), digits=30)
            (term,) = [t for t in res.form_factor_general.terms if not t.coefficient.exact_zero]
            assert (term.l, term.m) == (1, -m2)
            expected = (-1) ** m2 * mpmath.sqrt(4 * mpmath.pi / 3) * aligned  # conj(Y_1m2) = (-1)^m2 Y_1,-m2
            assert abs(full(term.coefficient) - expected) <= mpmath.mpf(10) ** -30 * abs(expected)
            theta, phi = mpmath.mpf(1) / 2, mpmath.mpf(1) / 3
            at = full(res.form_factor_general.evaluate("1/2", "1/3", digits=25))
            ref = aligned * mpmath.sqrt(4 * mpmath.pi / 3) * mpmath.conj(mpmath.spherharm(1, m2, theta, phi))
            assert abs(at - ref) <= mpmath.mpf(10) ** -24 * abs(ref)


def test_closed_forms_from_codex_audit():
    """Closed forms derived independently by Codex in its audit of the equations."""
    mpmath.mp.dps = 40
    for q in ("0.66", "3", "0.1"):
        qq = mpmath.mpf(q)
        # 2p0 -> 2p0, rho = 1, general direction: (1 + q^2 - 6 q_z^2) / (1 + q^2)^4
        res = compute((2, 1, 0), (2, 1, 0), "1", q, ("form_factor_general",), 30)
        for theta in ("0", "1/3", "2"):
            qz = qq * mpmath.cos(mpmath.mpf(Fraction_text(theta)))
            expected = (1 + qq**2 - 6 * qz**2) / (1 + qq**2) ** 4
            got = full(res.form_factor_general.evaluate(theta, "0.4", digits=28))
            assert abs(got - expected) <= mpmath.mpf(10) ** -26 * max(abs(expected), 1), (q, theta)
        # 2p(+-1) -> 2p(+-1), aligned: (1 + q^2)^-3
        for m in (-1, 1):
            got = full(form_factor(2, 1, m, 2, 1, m, "1", q, digits=30))
            assert abs(got - (1 + qq**2) ** -3) <= mpmath.mpf(10) ** -30
        # (3,2,-1) -> (2,1,-1), aligned: i 16 d q / (27 (d^2 + q^2)^4), d = 5/6
        d = mpmath.mpf(5) / 6
        expected = 1j * 16 * d * qq / (27 * (d * d + qq * qq) ** 4)
        got = full(form_factor(3, 2, -1, 2, 1, -1, "1", q, digits=30))
        assert abs(got - expected) <= mpmath.mpf(10) ** -30 * abs(expected)


def Fraction_text(x: str):
    num, _, den = x.partition("/")
    return mpmath.mpf(num) / (mpmath.mpf(den) if den else 1)


def test_swap_symmetry():
    """F(s2 -> s1; 1/rho, q rho) = (-1)^(l1+l2) conj(F(s1 -> s2; rho, q)) for the aligned case."""
    mpmath.mp.dps = 40
    cases = [((3, 2, 1), (2, 1, 1)), ((5, 3, -2), (4, 2, -2)), ((6, 1, 0), (2, 0, 0)), ((7, 4, 3), (5, 4, 3))]
    for (s1, s2), (rho, q) in itertools.product(cases, [(fmpq(131, 100), fmpq(15)), (fmpq(1, 3), fmpq(7, 10))]):
        a = full(compute(s1, s2, rho, q, ("form_factor_aligned",), 30).form_factor_aligned)
        b = full(compute(s2, s1, 1 / rho, q * rho, ("form_factor_aligned",), 30).form_factor_aligned)
        sign = (-1) ** (s1[1] + s2[1])
        assert abs(b - sign * mpmath.conj(a)) <= mpmath.mpf(10) ** -30 * abs(a), (s1, s2, rho, q)


def test_general_reduces_to_aligned_at_theta_zero():
    mpmath.mp.dps = 30
    for s1, s2 in [((4, 3, 1), (3, 2, 1)), ((6, 5, -2), (6, 3, -2)), ((5, 2, 1), (3, 1, 0)), ((8, 7, 7), (8, 6, 5))]:
        res = compute(s1, s2, "1.31", "15", ("form_factor_aligned", "form_factor_general"), 20)
        at_pole = full(res.form_factor_general.evaluate(0, "0.7", digits=20))
        aligned = full(res.form_factor_aligned)
        assert abs(at_pole - aligned) <= mpmath.mpf(10) ** -18 * max(abs(aligned), mpmath.mpf(10) ** -60)
        if s1[2] != s2[2]:
            assert res.form_factor_aligned.exact_zero


def test_returned_intermediates_recompose():
    """N sum_l A_l I_l = F_aligned, N b_l I_l = C_l and b_l Y_lm(0) = A_l, using the returned Numbers."""
    from flint import acb, arb, ctx
    ctx.prec = 256  # ball products below must not be done at the default 53 bits
    for s1, s2, rho, q in [((3, 2, 1), (2, 1, 1), "1.31", "2"), ((5, 3, 0), (4, 1, 0), "0.5", "0.66"),
                           ((6, 4, -2), (5, 3, 1), "2", "15")]:
        res = compute(s1, s2, rho, q, FORM_FACTOR_TARGETS + INTERMEDIATE_TARGETS, digits=30)
        n = res.normalization.ball
        aligned = sum((res.angular_aligned[l].ball * res.radial_integral[l].ball for l in res.ls), acb(0)) * n
        assert (aligned - res.form_factor_aligned.ball).abs_upper() < arb(10) ** -28
        for t in res.form_factor_general.terms:
            b = res.angular_general[t.l].coefficient.ball
            assert (n * b * res.radial_integral[t.l].ball - t.coefficient.ball).abs_upper() < arb(10) ** -28
            if t.m == 0:
                y0 = acb.spherical_y(t.l, 0, arb(0), arb(0))
                assert (b * y0 - res.angular_aligned[t.l].ball).abs_upper() < arb(10) ** -28
        for l in res.ls:  # A_l = delta(m1,m2) i^l (-1)^m1 (2l+1)/(4 pi) sqrt((2l1+1)(2l2+1)) I
            expected = 0 if s1[2] != s2[2] else (1j ** l) * (-1) ** s1[2] * (2 * l + 1) / (4 * mpmath.pi) \
                * mpmath.sqrt((2 * s1[1] + 1) * (2 * s2[1] + 1)) * full(res.wigner_product[l])
            assert abs(full(res.angular_aligned[l]) - expected) < mpmath.mpf(10) ** -14
    ctx.prec = 53


def test_angle_inputs_and_proven_zeros():
    from flint import arb, ctx
    res = compute((3, 2, 1), (2, 1, 0), "1.31", "2", ("form_factor_general",))
    # m = 1: exactly zero along the quantization axis, proven by an exact Arb ball
    assert res.form_factor_general.evaluate(0, "0.3").exact_zero
    # pi multiples as strings are re-evaluated at every precision: 40 digits reachable
    at = res.form_factor_general.evaluate("2*pi/3", "-pi/4", digits=40)
    assert at.target_met and at.rigorous
    mpmath.mp.dps = 50
    ref = res.form_factor_general.evaluate(str(mpmath.mpf(2) * mpmath.pi / 3), str(-mpmath.pi / 4), digits=30)
    assert abs(full(at) - full(ref)) < mpmath.mpf(10) ** -28
    # an arb angle is used as given: its 53-bit width caps the accuracy, reported honestly
    ctx.prec = 53
    capped = res.form_factor_general.evaluate(arb.pi() / 3, 0, digits=40)
    assert not capped.target_met and capped.rigorous


def test_selection_rule_zeros_and_status():
    res = compute((3, 1, 1), (3, 2, 0), "1.31", "2")
    assert res.form_factor_aligned.exact_zero and res.form_factor_aligned.target_met
    res = compute((2, 0, 0), (2, 1, 0), "1", "0")  # parity forbids l = 0 at q = 0
    assert res.form_factor_aligned.exact_zero


def test_large_n_runs_and_meets_target():
    for s1, s2 in [((50, 0, 0), (50, 0, 0)), ((50, 49, 7), (50, 49, 7)), ((60, 30, 3), (55, 20, 3))]:
        f = compute(s1, s2, "1.31", "0.1", ("form_factor_aligned",), 15).form_factor_aligned
        assert f.target_met and f.rigorous and not f.exact_zero
