"""Tests added after Codex's review of the operator form factors."""

from decimal import Decimal

import mpmath
import pytest
from flint import arb, ctx, fmpq

from conftest import to_mpc
from hydroff import Exact, HarmonicExpansion, compute, gradient_form_factor
from hydroff.config import run_config
from hydroff.exact import Radicand
from hydroff.radial import gradient_radial_integrals


def full(number) -> mpmath.mpc:
    return to_mpc(number.ball)


def printed(number) -> mpmath.mpc:
    return mpmath.mpc(mpmath.mpf(number.real), mpmath.mpf(number.imag))


def test_exact_total_ignores_inert_rho_and_folds_even_rho_powers():
    f = compute((1, 0, 0), (1, 0, 0), "1.31", "0.7", ("form_factor_general",)).form_factor_general
    a = f.direction_average_abs_squared().exact  # rho2 = 0, rho tag 131/100
    one = Exact.term(fmpq(1), Radicand())         # rho2 = 0, rho tag 1
    assert Exact.total([a, one.times(a).scaled(fmpq(-1))]).is_zero
    rho = fmpq(131, 100)
    half = Exact.term(fmpq(1), Radicand(), rho2=1, rho=rho)            # rho^(1/2)
    same = Exact.term(rho, Radicand(), rho2=-1, rho=rho)               # rho * rho^(-1/2)
    assert Exact.total([half, same.scaled(fmpq(-1))]).is_zero
    with pytest.raises(ValueError):
        Exact.total([half, Exact.term(fmpq(1), Radicand(), rho2=1, rho=fmpq(2))])


def test_direction_average_adds_repeated_harmonic_terms():
    f = compute((1, 0, 0), (1, 0, 0), "1.31", "0.7", ("form_factor_general",)).form_factor_general
    twice = HarmonicExpansion(f.m, f.terms + f.terms, f.precision)
    a = f.direction_average_abs_squared().exact
    for value, factor in [(f.direction_average_product(twice), 2), (twice.direction_average_product(f), 2),
                          (twice.direction_average_abs_squared(), 4)]:
        assert Exact.total([value.exact, a.scaled(fmpq(-factor))]).is_zero


@pytest.mark.parametrize("powers", [[Decimal("2.9")], [Decimal("-1.0")], [True], [-2], ["1"]])
def test_config_rejects_radial_powers_that_are_not_integers_from_minus_one(powers):
    with pytest.raises(ValueError):
        run_config({"parameters": {"rho": "1", "q": "1"}, "run": {"radial_powers": powers},
                    "transition": [{"initial": [2, 1, 0], "final": [1, 0, 0]}]})


def test_cached_gradient_radial_integrals_are_read_only():
    cached = gradient_radial_integrals(1, 0, 1, 0, fmpq(131, 100), fmpq(7, 10), "initial")
    with pytest.raises(TypeError):
        cached[(1, 1)] = fmpq(0)


def _circular_case(n1, m1, rho, q, theta, phi, theta_mp):
    """Expected G_final and G for circular (n1, n1-1, m1) -> 1s (Codex's derivation):

    G_final = -c_L q_hat F - c_T grad_Omega F,  G = G_final - q q_hat F,
    c_L = kappa [L beta^2/q - (L+2) q] / (2 (L+1) beta),  c_T = kappa (q^2 + beta^2) / (2 (L+1) beta q),
    kappa = 1/rho, beta = 1/n1 + 1/rho, grad_Omega F = theta_hat dF/dtheta + phi_hat i m F / sin(theta).
    """
    big_l = n1 - 1
    r, qq = mpmath.mpf(rho), mpmath.mpf(q)
    beta = 1 / mpmath.mpf(n1) + 1 / r
    c_l = (1 / r) * (big_l * beta**2 / qq - (big_l + 2) * qq) / (2 * (big_l + 1) * beta)
    c_t = (1 / r) * (qq**2 + beta**2) / (2 * (big_l + 1) * beta * qq)
    f = compute((n1, big_l, m1), (1, 0, 0), rho, q, ("form_factor_general",), digits=45).form_factor_general
    h = mpmath.mpf(10) ** -12
    up, down = (full(f.evaluate(mpmath.nstr(theta_mp + s * h, 60), phi, 45)) for s in (1, -1))
    d_theta = (up - down) / (2 * h)
    value = full(f.evaluate(theta, phi, 45))
    th, ph = theta_mp, mpmath.mpf(phi)
    q_hat = [mpmath.sin(th) * mpmath.cos(ph), mpmath.sin(th) * mpmath.sin(ph), mpmath.cos(th)]
    theta_hat = [mpmath.cos(th) * mpmath.cos(ph), mpmath.cos(th) * mpmath.sin(ph), -mpmath.sin(th)]
    phi_hat = [-mpmath.sin(ph), mpmath.cos(ph), 0]
    grad = [t * d_theta + p * 1j * m1 * value / mpmath.sin(th) for t, p in zip(theta_hat, phi_hat)]
    final = [-c_l * u * value - c_t * g for u, g in zip(q_hat, grad)]
    initial = [g - qq * u * value for g, u in zip(final, q_hat)]
    return final, initial


@pytest.mark.parametrize("n1,m1,rho,q,theta,phi", [
    (3, -2, "1.30937", "16.722", "0.7", "0.3"),
    (3, 0, "0.8", "2.5", "0.7", "0.3"),
    (3, 1, "0.8", "2.5", "pi/2", "0.4"),   # F = 0 here (Y_21 vanishes), the transverse part does not
    (16, -15, "1.30937", "16.722", "1.1", "-0.6"),
    (16, -1, "0.8", "2.5", "0.4", "2.0"),
    (16, 7, "1.30937", "16.722", "2.3", "0.9"),
])
def test_circular_to_1s_full_vector_benchmark(n1, m1, rho, q, theta, phi):
    mpmath.mp.dps = 50
    theta_mp = mpmath.pi / 2 if theta == "pi/2" else mpmath.mpf(theta)
    final, initial = _circular_case(n1, m1, rho, q, theta, phi, theta_mp)
    scale = max(abs(c) for c in final + initial)
    for side, expected in (("final", final), ("initial", initial)):
        got = gradient_form_factor((n1, n1 - 1, m1), (1, 0, 0), rho, q, side, digits=30).evaluate(theta, phi)
        for axis, want in zip("xyz", expected):
            assert abs(full(got[axis]) - want) <= mpmath.mpf(10) ** -18 * scale, (side, axis)


def test_cartesian_bounds_cover_across_precisions_angles_and_cancellation_zeros():
    mpmath.mp.dps = 60
    g = gradient_form_factor((3, 2, 1), (2, 1, 0), "1.31", "1.5")
    reference = g.evaluate("1.1", "0.4", digits=40)
    ctx.prec = 53
    fixed_width = arb("1.1")  # a 53-bit ball around 1.1: its width limits the accuracy
    for low in (g.evaluate("1.1", "0.4"), g.evaluate(fixed_width, "0.4"), g.evaluate("1.1", "0.4", digits=25)):
        for axis in "xyz":
            gap = abs(printed(low[axis]) - printed(reference[axis]))
            assert gap <= mpmath.mpf(low[axis].error_bound) + mpmath.mpf(reference[axis].error_bound), axis
    zero = gradient_form_factor((2, 1, 0), (1, 0, 0), "1.31", "2.5").evaluate("0.7", 0)
    assert not zero["y"].target_met and not zero["y"].exact_zero
    assert abs(printed(zero["y"])) <= mpmath.mpf(zero["y"].error_bound)
    assert zero["x"].target_met and zero["z"].target_met
