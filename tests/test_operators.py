"""Operator form factors (gradient, r^k, p^2): closed forms, exact identities and consistency checks."""

import itertools
import json

import mpmath
import pytest
from flint import arb, ctx, fmpq

from conftest import to_mpc
from hydroff import (
    compute,
    gradient_form_factor,
    kinetic_form_factor,
    radial_power_form_factor,
    to_rational,
)
from hydroff import operators as op
from hydroff.config import run_config
from hydroff.exact import Exact, Radicand
from hydroff.formfactor import State
from hydroff.wigner import three_j


def full(number) -> mpmath.mpc:
    return to_mpc(number.ball)


def all_states(n_max):
    return [State(n, l, m) for n in range(1, n_max + 1) for l in range(n) for m in range(-l, l + 1)]


def same(a: dict, b: dict) -> bool:
    """Two coefficient dicts {l: Exact} are equal exactly (missing keys count as zero)."""
    return all(Exact.total([a.get(l, Exact.zero()), b.get(l, Exact.zero()).scaled(fmpq(-1))]).is_zero
               for l in set(a) | set(b))


def q_component_times(coeffs: dict, m: int, mu: int, q: fmpq) -> dict:
    """Coefficients of q_mu F, an expansion in Y_{L, m+mu}, for F = sum_l coeffs[l] Y_{l m}.

    q_mu = q sqrt(4 pi/3) Y_{1 mu}(q_hat), and
    sqrt(4 pi/3) Y_{1 mu} Y_{l m} = sum_L (-1)^(m+mu) sqrt((2l+1)(2L+1)) (1 l L; 0 0 0)(1 l L; mu m -m-mu) Y_{L, m+mu}.
    """
    out = {}
    for l, c in coeffs.items():
        for big_l in (l - 1, l + 1):
            if big_l < abs(m + mu):
                continue
            r0, p0 = three_j(1, l, big_l, 0, 0, 0)
            r1, p1 = three_j(1, l, big_l, mu, m, -m - mu)
            r = r0 * r1 * (-1 if (m + mu) % 2 else 1)
            if r:
                rad = Radicand(p0).times(p1).times_int(2 * l + 1).times_int(2 * big_l + 1)
                out.setdefault(big_l, []).append(c.times(Exact.term(q * r, rad)))
    return {big_l: Exact.total(v) for big_l, v in out.items()}


IDENTITY_POINTS = [(fmpq(131, 100), fmpq(7, 10)), (fmpq(1, 3), fmpq(15)), (fmpq(2), fmpq(0))]


@pytest.mark.parametrize("rho,q", IDENTITY_POINTS)
def test_momentum_ordering_identities_exact(rho, q):
    """<f| p e^{iq.r} |i> = G + q F and <f| p^2 e^{iq.r} |i> = T + 2 q q_hat.G + q^2 F, exactly.

    The left sides differentiate the final state and use its Schrodinger equation;
    the right sides differentiate the initial state.  All pairs with n <= 3.
    """
    for s1, s2 in itertools.product(all_states(3), repeat=2):
        m = s1.m - s2.m
        f = op.scalar_coefficients(s1, s2, rho, q, 0)
        g = op.gradient_coefficients(s1, s2, rho, q, "initial")
        g_final = op.gradient_coefficients(s1, s2, rho, q, "final")
        for mu in (-1, 0, 1):
            qf = q_component_times(f, m, mu, q)
            rhs = {l: Exact.total([g[mu].get(l, Exact.zero()), qf.get(l, Exact.zero())]) for l in set(g[mu]) | set(qf)}
            assert same(g_final[mu], rhs), (s1, s2, mu)
        t = op.kinetic_coefficients(s1, s2, rho, q, "initial")
        t_final = op.kinetic_coefficients(s1, s2, rho, q, "final")
        lon = op.longitudinal_coefficients(g, m)
        rhs = {l: Exact.total([t.get(l, Exact.zero()), lon.get(l, Exact.zero()).scaled(2 * q),
                               f.get(l, Exact.zero()).scaled(q * q)]) for l in set(t) | set(lon) | set(f)}
        assert same(t_final, rhs), (s1, s2)


def test_1s_to_1s_closed_forms():
    """For 1s -> 1s with delta = 1 + 1/rho:
    G = -8 q q_hat / (rho^(3/2) (delta^2+q^2)^2),
    W_k = 4 (k+1)! Im[(delta - i q)^-(k+2)] / (q rho^(3/2))  (W_-1 = 4 / (rho^(3/2) (delta^2+q^2))).
    """
    mpmath.mp.dps = 40
    for rho, q in [("1", "0.66"), ("1.31", "15"), ("0.1", "0.1"), ("10", "3")]:
        r, qq = mpmath.mpf(rho), mpmath.mpf(q)
        d = 1 + 1 / r
        g = gradient_form_factor((1, 0, 0), (1, 0, 0), rho, q, digits=30)
        aligned = g.aligned(digits=30)
        assert aligned["x"].exact_zero and aligned["y"].exact_zero
        expected = -8 * qq / (r ** mpmath.mpf(1.5) * (d * d + qq * qq) ** 2)
        assert abs(full(aligned["z"]) - expected) <= mpmath.mpf(10) ** -30 * abs(expected)
        at = g.evaluate("0.9", "0.4", digits=30)
        th, ph = mpmath.mpf("0.9"), mpmath.mpf("0.4")
        direction = [mpmath.sin(th) * mpmath.cos(ph), mpmath.sin(th) * mpmath.sin(ph), mpmath.cos(th)]
        for axis, component in zip("xyz", direction):
            assert abs(full(at[axis]) - expected * component) <= mpmath.mpf(10) ** -28 * abs(expected), axis
        assert abs(full(g.longitudinal.evaluate("0.9", "0.4", 30)) - expected) <= mpmath.mpf(10) ** -28 * abs(expected)
        for k in range(-1, 4):
            w = radial_power_form_factor((1, 0, 0), (1, 0, 0), rho, q, k, digits=30).aligned()
            expected_w = 4 * mpmath.factorial(k + 1) * mpmath.im((d - 1j * qq) ** -(k + 2)) / (qq * r ** mpmath.mpf(1.5))
            assert abs(full(w) - expected_w) <= mpmath.mpf(10) ** -30 * abs(expected_w), (rho, q, k)


def test_radial_power_zero_is_the_form_factor():
    for s1, s2 in [((3, 2, 1), (2, 1, 0)), ((5, 4, -3), (4, 2, -2)), ((2, 0, 0), (3, 1, 1))]:
        res = compute(s1, s2, "1.31", "2.5", ("form_factor_general",), radial_powers=(0,))
        a = {t.l: t.coefficient.exact for t in res.form_factor_general.terms}
        b = {t.l: t.coefficient.exact for t in res.radial_power[0].terms}
        assert same(a, b)


def test_circular_to_1s_analytic_benchmark_from_codex():
    """Circular (n1 = L+1, l1 = L) -> 1s: q_hat.G_final = -c_L F for every m1 and every direction, with
    c_L = kappa_mu [L beta^2/q - (L+2) q] / (2 (L+1) beta), kappa_mu = 1/rho, beta = 1/n1 + 1/rho.

    At the pionic-helium point c_L(16,15) = -8.1939 hbar/a1, i.e. -16.088 MeV with hbar/a1 = 1.9634 MeV.
    """
    rho, q = fmpq(130937, 100000), fmpq(16722, 1000)
    for n1 in (2, 3, 7, 16):
        big_l = n1 - 1
        beta = fmpq(1, n1) + 1 / rho
        c_l = (1 / rho) * (big_l * beta**2 / q - (big_l + 2) * q) / (2 * (big_l + 1) * beta)
        for m1 in range(-big_l, big_l + 1):
            s1, s2 = State(n1, big_l, m1), State(1, 0, 0)
            f = op.scalar_coefficients(s1, s2, rho, q, 0)
            lon = op.longitudinal_coefficients(op.gradient_coefficients(s1, s2, rho, q, "final"), m1)
            assert same(lon, {l: c.scaled(-c_l) for l, c in f.items()}), (n1, m1)
        if n1 == 16:
            assert abs(int(c_l.p) / int(c_l.q) + 8.193875584) < 1e-8  # float(fmpq) needs python-flint >= 0.7


def test_q0_relations():
    """At q = 0 and rho = 1, in units hbar/a1: <i|p^2|i> = <i|1/r|i> = 1/n^2 (virial theorem);
    <f|p|i> = i (E_f - E_i) <f|r|i> vanishes between degenerate states, and
    <1s|p_z|2p0> = i (E_1s - E_2p) <1s|z|2p0> = -i (3/8) 128 sqrt(2)/243 = -i 16 sqrt(2)/81."""
    mpmath.mp.dps = 40
    for s in all_states(4):
        t = kinetic_form_factor(s, s, 1, 0)
        w = radial_power_form_factor(s, s, 1, 0, -1)
        expected = Exact.term(fmpq(1, s.n**2), Radicand(), rho2=-1)  # rho^(-1/2) = 1 here
        assert Exact.total([t.aligned_exact(), expected.scaled(fmpq(-1))]).is_zero, s
        assert Exact.total([w.aligned_exact(), expected.scaled(fmpq(-1))]).is_zero, s
    for s1, s2 in itertools.product(all_states(4), repeat=2):
        if s1.n == s2.n:
            g = op.gradient_coefficients(s1, s2, fmpq(1), fmpq(0))
            assert all(c.is_zero for comp in g.values() for c in comp.values()), (s1, s2)
    g = gradient_form_factor((2, 1, 0), (1, 0, 0), 1, 0).aligned(digits=30)
    assert abs(full(g["z"]) - (-16j * mpmath.sqrt(2) / 81)) < mpmath.mpf(10) ** -30
    assert g["x"].exact_zero and g["y"].exact_zero


@pytest.mark.parametrize("s1,s2,rho,q", [
    ((2, 1, 1), (1, 0, 0), "1.31", "2.5"),
    ((3, 2, 1), (2, 1, 0), "0.5", "1.5"),
    ((3, 1, -1), (3, 2, 1), "1.31", "0.4"),
    ((4, 3, 2), (4, 1, 0), "2", "1"),
])
def test_final_side_matches_swapped_initial_side(s1, s2, rho, q):
    """<f| p e^{iq.r} |i> (units hbar/a1) = conj(<i| e^{-iq.r} p |f>) / rho, where the right side is
    the initial-side gradient of the swapped transition in units of a2: rho -> 1/rho, q -> q rho,
    direction -> -q_hat."""
    mpmath.mp.dps = 40
    ctx.prec = 400
    theta, phi = arb("0.7"), arb("0.3")
    a = gradient_form_factor(s1, s2, rho, q, "final", digits=25).evaluate(theta, phi)
    rho_q, q_q = to_rational(rho), to_rational(q)
    b = gradient_form_factor(s2, s1, 1 / rho_q, q_q * rho_q, "initial", digits=25).evaluate(
        arb.pi() - theta, phi + arb.pi())
    ctx.prec = 53
    for axis in "xyz":
        lhs, rhs = full(a[axis]), mpmath.conj(full(b[axis])) / mpmath.mpf(rho)
        assert abs(lhs - rhs) <= mpmath.mpf(10) ** -20 * max(abs(lhs), mpmath.mpf(10) ** -30), (axis, lhs, rhs)


def test_direction_averages_match_quadrature():
    """(1/4 pi) int conj(A) B dOmega from the exact coefficients against Gauss-Legendre quadrature."""
    from mpmath.calculus.quadrature import GaussLegendre
    mpmath.mp.dps = 30
    nodes = GaussLegendre(mpmath.mp).calc_nodes(3, mpmath.mp.prec)  # 12 nodes: exact up to degree 23
    res = compute((3, 2, 1), (2, 1, 0), "1.31", "1.5", ("form_factor_general", "gradient"), digits=25)
    f, g = res.form_factor_general, res.gradient

    def average(fn):  # integrands below do not depend on phi
        return sum(w * fn(mpmath.nstr(mpmath.acos(x), 40)) for x, w in nodes) / 2

    exact = full(f.direction_average_product(g.longitudinal))
    quad = average(lambda th: mpmath.conj(full(f.evaluate(th, 0, 25))) * full(g.longitudinal.evaluate(th, 0, 25)))
    assert abs(exact - quad) <= mpmath.mpf(10) ** -20 * abs(exact)
    assert abs(mpmath.im(exact)) == 0  # conj(F) q_hat.G is real here

    exact = full(g.direction_average_norm_squared())
    quad = average(lambda th: sum(abs(full(g.components[mu].evaluate(th, 0, 25))) ** 2 for mu in (-1, 0, 1)))
    assert abs(exact - quad) <= mpmath.mpf(10) ** -20 * abs(exact)


def test_aligned_matches_evaluation_at_the_pole():
    mpmath.mp.dps = 30
    for s1, s2 in [((3, 2, 1), (2, 1, 0)), ((3, 2, 0), (2, 1, 0)), ((4, 3, -1), (3, 1, 0))]:
        g = gradient_form_factor(s1, s2, "1.31", "1.5", digits=20)
        aligned, pole = g.aligned(), g.evaluate(0, "0.4")
        for axis in "xyz":
            assert abs(full(aligned[axis]) - full(pole[axis])) <= mpmath.mpf(10) ** -18 * max(
                abs(full(aligned[axis])), mpmath.mpf(10) ** -40), (s1, s2, axis)
            if aligned[axis].exact_zero:
                assert pole[axis].exact_zero


def test_compute_targets_serialize_and_config(tmp_path):
    res = compute((3, 2, 1), (2, 1, 0), "1.31", "2", ("gradient", "gradient_final", "kinetic", "kinetic_final"),
                  radial_powers=(-1, 2))
    out = json.loads(json.dumps(res.to_dict(include_exact=True)))
    assert [c["mu"] for c in out["gradient"]["components"]] == [-1, 0, 1]
    assert out["gradient"]["components"][0]["terms"][0]["m"] == res.m - 1
    assert [p["k"] for p in out["radial_power"]] == [-1, 2]
    assert "kinetic_final" in out and "form_factor_aligned" not in out
    report = run_config({
        "parameters": {"rho": "1.31", "q": "2"},
        "run": {"targets": ["gradient", "kinetic"], "radial_powers": [-1]},
        "transition": [{"initial": [3, 2, 1], "final": [2, 1, 0]}],
    })
    row, plain = report["results"][0], res.to_dict()
    assert report["settings"]["radial_powers"] == [-1]
    assert row["gradient"] == plain["gradient"] and row["kinetic"] == plain["kinetic"]
    assert row["radial_power"] == plain["radial_power"][:1]


def test_invalid_operator_inputs():
    with pytest.raises(ValueError):
        radial_power_form_factor((2, 1, 0), (1, 0, 0), 1, 1, -2)
    with pytest.raises(ValueError):
        radial_power_form_factor((2, 1, 0), (1, 0, 0), 1, 1, True)
    with pytest.raises(ValueError):
        gradient_form_factor((2, 1, 0), (1, 0, 0), 1, 1, side="left")
    with pytest.raises(ValueError):
        compute((2, 1, 0), (1, 0, 0), 1, 1, ("gradient_left",))


def test_independent_operator_references_from_codex():
    """Codex's independent Cartesian integration: differentiated wave functions,
    no Schrodinger equation, no integration by parts, no 3j symbols.  12 cases x 11 quantities."""
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "validation"))
    from compare_independent_operators import ours

    mpmath.mp.dps = 50
    path = Path(__file__).resolve().parents[1] / "validation" / "independent_codex_operators" / "results.json"
    for case in json.loads(path.read_text())["results"]:
        finest = case["runs"][-1]["values"]
        for name, value in ours(case["inputs"]).items():
            ref = mpmath.mpc(mpmath.mpf(finest[name]["re"]), mpmath.mpf(finest[name]["im"]))
            got = mpmath.mpc(mpmath.mpf(value.real), mpmath.mpf(value.imag))
            assert abs(got - ref) <= mpmath.mpf(10) ** -35 * max(abs(ref), mpmath.mpf(10) ** -60), (case["id"], name)
