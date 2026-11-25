from fractions import Fraction
import itertools

import mpmath
from flint import fmpq

from conftest import to_mpc
from hydroff.exact import Exact, Number, Precision, Radicand
from hydroff.wigner import three_j


def three_j_exact(*args) -> Exact:
    r, p = three_j(*args)
    return Exact.term(r, Radicand(p))


def test_sqrt_split():
    assert Radicand().times_int(12).sqrt_split() == (fmpq(2), 3)
    assert Radicand().times_int(8, -1).sqrt_split() == (fmpq(1, 4), 2)
    assert Radicand().times_factorial(5).sqrt_split() == (fmpq(2), 30)  # 120 = 4 * 30


def test_number_bound_covers_true_value():
    mpmath.mp.dps = 80
    value = Exact.term(fmpq(1, 3), Radicand().times_int(2), pi2=1)  # sqrt(2 pi)/3
    for digits in (10, 30, 60):
        num = Number.from_exact(value, Precision(digits=digits))
        true = mpmath.sqrt(2 * mpmath.pi) / 3
        printed = mpmath.mpf(num.real)
        assert abs(printed - true) <= mpmath.mpf(num.error_bound)
        assert num.target_met and num.rigorous and not num.exact_zero
        assert abs(to_mpc(num.ball) - true) < mpmath.mpf(10) ** (-digits - 5)


def test_exact_zero_detection():
    a = Exact.term(fmpq(1), Radicand().times_int(2))
    b = Exact.term(fmpq(-1), Radicand().times_int(8)).scaled(fmpq(1, 2))  # -sqrt(8)/2 = -sqrt(2)
    assert Exact.total([a, b]).is_zero
    assert not Exact.total([a, Exact.term(fmpq(-1), Radicand().times_int(3))]).is_zero
    assert Number.from_exact(Exact.zero(), Precision()).exact_zero


def test_three_j_known_values():
    mpmath.mp.dps = 40
    cases = {
        (1, 1, 0, 0, 0, 0): -1 / mpmath.sqrt(3),
        (1, 1, 2, 0, 0, 0): mpmath.sqrt(mpmath.mpf(2) / 15),
        (2, 2, 2, 0, 0, 0): -mpmath.sqrt(mpmath.mpf(2) / 35),
        (1, 1, 1, 1, -1, 0): 1 / mpmath.sqrt(6),
        (2, 1, 1, 0, 0, 0): mpmath.sqrt(mpmath.mpf(2) / 15),
    }
    for args, expected in cases.items():
        got = Number.from_exact(three_j_exact(*args), Precision(digits=30))
        assert abs(mpmath.mpf(got.real) - expected) < mpmath.mpf(10) ** -28, args
    for j in range(6):
        for m in range(-j, j + 1):
            got = Number.from_exact(three_j_exact(j, j, 0, m, -m, 0), Precision(digits=30))
            expected = (-1) ** (j - m) / mpmath.sqrt(2 * j + 1)
            assert abs(mpmath.mpf(got.real) - expected) < mpmath.mpf(10) ** -28


def test_three_j_orthogonality_exact():
    """sum_{m1,m2} (2j3+1) 3j(j1 j2 j3; m1 m2 m3) 3j(j1 j2 j3'; m1 m2 m3') = delta delta, exactly."""
    for j1, j2 in [(1, 1), (2, 1), (2, 2), (3, 2), (4, 3)]:
        for j3, j3p in itertools.product(range(abs(j1 - j2), j1 + j2 + 1), repeat=2):
            for m3 in range(-min(j3, j3p), min(j3, j3p) + 1):
                terms = []
                for m1 in range(-j1, j1 + 1):
                    m2 = -m1 - m3
                    if abs(m2) > j2:
                        continue
                    r, p = three_j(j1, j2, j3, m1, m2, m3)
                    rp, pp = three_j(j1, j2, j3p, m1, m2, m3)
                    terms.append(Exact.term((2 * j3 + 1) * r * rp, Radicand(p).times(pp)))
                total = Exact.total(terms)
                if j3 == j3p:
                    assert total.terms == ((1, fmpq(1)),), (j1, j2, j3, m3)
                else:
                    assert total.is_zero


def test_three_j_permutation_symmetry():
    for j1, j2, j3 in [(2, 3, 4), (1, 2, 3), (3, 3, 2)]:
        for m1, m2 in itertools.product(range(-j1, j1 + 1), range(-j2, j2 + 1)):
            m3 = -m1 - m2
            if abs(m3) > j3:
                continue
            r, p = three_j(j1, j2, j3, m1, m2, m3)
            r_odd, p_odd = three_j(j2, j1, j3, m2, m1, m3)
            r_cyc, p_cyc = three_j(j2, j3, j1, m2, m3, m1)
            sign = -1 if (j1 + j2 + j3) % 2 else 1
            assert r_odd == sign * r and r_cyc == r
            if r != 0:
                assert Radicand(p).sqrt_split() == Radicand(p_odd).sqrt_split() == Radicand(p_cyc).sqrt_split()


def test_non_finite_ball_raises_precision():
    """Arb gives NaN for Y_lm with l above about 260 at the starting precision; the adaptive loop
    must raise the precision instead of failing (found with circular n = 200 states, 2026-11-16)."""
    from flint import acb, arb, ctx

    from hydroff.formfactor import HarmonicExpansion, HarmonicTerm

    calls = []

    def evaluate():
        calls.append(ctx.prec)
        return acb("nan") if ctx.prec < 200 else acb(arb(1) / 3)

    num = Number.from_evaluator(evaluate, Precision(digits=10))
    assert num.target_met and len(calls) >= 2 and num.real == "3.33333333333e-1"

    one = Number.from_exact(Exact.term(fmpq(1), Radicand()), Precision(digits=10))
    expansion = HarmonicExpansion(-1, (HarmonicTerm(399, -1, one),), Precision(digits=10))
    value = expansion.evaluate("pi/2")
    mpmath.mp.dps = 40
    true = mpmath.spherharm(399, -1, mpmath.pi / 2, 0)
    assert value.target_met
    assert abs(mpmath.mpc(mpmath.mpf(value.real), mpmath.mpf(value.imag)) - true) <= mpmath.mpf(value.error_bound)
