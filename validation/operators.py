"""Operator form factors (gradient, r^k, p^2): exact identities over a state matrix, the circular -> 1s
benchmark derived by Codex, Cartesian evaluation status, and timings.

Run from hydroff/:  python validation/operators.py
One process, one FLINT thread.
"""

from __future__ import annotations

import itertools
import statistics

from _common import Timer, environment, peak_rss_mib, write
from flint import fmpq

import hydroff
from hydroff import operators as op
from hydroff.exact import Exact, Radicand
from hydroff.formfactor import State
from hydroff.wigner import three_j

PHYSICAL = (fmpq(130937, 100000), fmpq(16722, 1000))  # pionic helium, Z = 2 (kinematics in examples/decay_rate/README.md)


def states(n_max):
    return [State(n, l, m) for n in range(1, n_max + 1) for l in range(n) for m in range(-l, l + 1)]


def same(a, b):
    return all(Exact.total([a.get(l, Exact.zero()), b.get(l, Exact.zero()).scaled(fmpq(-1))]).is_zero
               for l in set(a) | set(b))


def q_component_times(coeffs, m, mu, q):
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


def identities(s1, s2, rho, q):
    """(G_final == G + q F for all mu, T_final == T + 2 q q_hat.G + q^2 F), both exact."""
    m = s1.m - s2.m
    f = op.scalar_coefficients(s1, s2, rho, q, 0)
    g = op.gradient_coefficients(s1, s2, rho, q, "initial")
    g_final = op.gradient_coefficients(s1, s2, rho, q, "final")
    first = all(same(g_final[mu], {l: Exact.total([g[mu].get(l, Exact.zero()), c.get(l, Exact.zero())])
                                   for c in [q_component_times(f, m, mu, q)] for l in set(g[mu]) | set(c)})
                for mu in (-1, 0, 1))
    t = op.kinetic_coefficients(s1, s2, rho, q, "initial")
    t_final = op.kinetic_coefficients(s1, s2, rho, q, "final")
    lon = op.longitudinal_coefficients(g, m)
    second = same(t_final, {l: Exact.total([t.get(l, Exact.zero()), lon.get(l, Exact.zero()).scaled(2 * q),
                                            f.get(l, Exact.zero()).scaled(q * q)]) for l in set(t) | set(lon) | set(f)})
    nonzero = sum(not c.is_zero for comp in g.values() for c in comp.values())
    return first, second, nonzero


def identity_matrix():
    out = []
    points = [(fmpq(131, 100), fmpq(66, 100)), (fmpq(1, 10), fmpq(100)), (fmpq(10), fmpq(1, 10)), (fmpq(1), fmpq(0)),
              PHYSICAL]
    for rho, q in points:
        with Timer() as t:
            pairs = failures = nonzero = 0
            for s1, s2 in itertools.product(states(5), repeat=2):
                a, b, k = identities(s1, s2, rho, q)
                pairs += 1
                failures += (not a) + (not b)
                nonzero += k
        out.append({"rho": str(rho), "q": str(q), "pairs": pairs, "identity_failures": failures,
                    "nonzero_gradient_coefficients": nonzero, "wall_s": round(t.wall, 3)})
        print(out[-1])
    return out


def stress_identities():
    rho, q = PHYSICAL
    initials = [State(16, 15, 3), State(16, 0, 0), State(20, 10, 5), State(30, 29, 0)]
    out = []
    for s1 in initials:
        finals = [State(n2, l2, m2) for n2 in (1, 2, 5, 10, 16, 20) for l2 in sorted({0, n2 // 2, n2 - 1})
                  for m2 in sorted({-l2, 0, l2, s1.m}) if abs(m2) <= l2]
        with Timer() as t:
            failures = sum((not a) + (not b) for a, b, _ in (identities(s1, s2, rho, q) for s2 in finals))
        out.append({"initial": [s1.n, s1.l, s1.m], "finals": len(finals), "identity_failures": failures,
                    "wall_s": round(t.wall, 3)})
        print(out[-1])
    return out


def circular_benchmark():
    """q_hat.G_final = -c_L F for circular -> 1s, every m1 (Codex's derivation)."""
    rho, q = PHYSICAL
    out = []
    for n1 in (2, 5, 10, 16, 20, 30):
        big_l = n1 - 1
        beta = fmpq(1, n1) + 1 / rho
        c_l = (1 / rho) * (big_l * beta**2 / q - (big_l + 2) * q) / (2 * (big_l + 1) * beta)
        failures = 0
        for m1 in range(-big_l, big_l + 1):
            s1, s2 = State(n1, big_l, m1), State(1, 0, 0)
            f = op.scalar_coefficients(s1, s2, rho, q, 0)
            lon = op.longitudinal_coefficients(op.gradient_coefficients(s1, s2, rho, q, "final"), m1)
            failures += not same(lon, {l: c.scaled(-c_l) for l, c in f.items()})
        out.append({"n1": n1, "l1": big_l, "m1_checked": 2 * big_l + 1, "failures": failures,
                    "c_L_hbar_over_a1": f"{int(c_l.p) / int(c_l.q):.10g}"})
        print(out[-1])
    return out


def cartesian_status():
    """Target status of Cartesian evaluation, including components that vanish only by cancellation."""
    out = []
    for s1, s2, theta, phi in [((2, 1, 0), (1, 0, 0), "0.7", "0"), ((2, 1, 0), (1, 0, 0), "0.7", "0.3"),
                               ((3, 2, 1), (2, 1, 0), "1.1", "0.4"), ((16, 15, 3), (1, 0, 0), "0.4", "0.2"),
                               ((16, 15, 3), (16, 14, 2), "pi/2", "pi/4")]:
        g = hydroff.gradient_form_factor(s1, s2, PHYSICAL[0], PHYSICAL[1])
        with Timer() as t:
            values = g.evaluate(theta, phi)
        out.append({"initial": s1, "final": s2, "theta": theta, "phi": phi, "wall_s": round(t.wall, 4),
                    **{axis: {"value": str(v), "target_met": v.target_met, "bits": v.prec_bits}
                       for axis, v in values.items()}})
        print(out[-1])
    return out


SINGLE = [((3, 2, 1), (2, 1, 1)), ((10, 5, 2), (9, 3, 2)), ((16, 15, 3), (16, 15, 3)), ((16, 0, 0), (15, 1, 0)),
          ((20, 10, 5), (20, 12, 4)), ((20, 19, 19), (20, 19, 19)), ((50, 25, 3), (50, 24, 3)),
          ((50, 0, 0), (50, 1, 0))]


def single_timings():
    out = []
    for s1, s2 in SINGLE:
        row = {"initial": s1, "final": s2}
        for label, run in [
            ("form_factor_general", lambda: hydroff.compute(s1, s2, "1.31", "15", ("form_factor_general",))),
            ("gradient", lambda: hydroff.gradient_form_factor(s1, s2, "1.31", "15")),
            ("gradient_final", lambda: hydroff.gradient_form_factor(s1, s2, "1.31", "15", "final")),
            ("kinetic", lambda: hydroff.kinetic_form_factor(s1, s2, "1.31", "15")),
        ]:
            hydroff.clear_caches()
            with Timer() as cold:
                run()
            warm = []
            for _ in range(3):
                with Timer() as t:
                    run()
                warm.append(t.wall)
            row[label] = {"cold_wall_s": round(cold.wall, 5), "warm_median_wall_s": round(statistics.median(warm), 5)}
        out.append(row)
        print(row)
    return out


def sweep_timing():
    """(16,15,3) -> every final state with n2 <= 16 at the physical point: the vector overlap the
    decay rate needs, and its direction averages, summed exactly over final states."""
    rho, q = PHYSICAL
    finals = [(n, l, m) for n in range(1, 17) for l in range(n) for m in range(-l, l + 1)]
    hydroff.clear_caches()
    with Timer() as t:
        ff_sq, cross, g_sq = [], [], []
        for s2 in finals:
            res = hydroff.compute((16, 15, 3), s2, rho, q, ("form_factor_general", "gradient"))
            f, g = res.form_factor_general, res.gradient
            ff_sq.append(f.direction_average_abs_squared().exact)
            cross.append(f.direction_average_product(g.longitudinal).exact)
            g_sq.append(g.direction_average_norm_squared().exact)
        totals = {name: hydroff.Number.from_exact(Exact.total(v), hydroff.Precision(15))
                  for name, v in (("avg_abs_F_squared", ff_sq), ("avg_conj_F_qhat_G", cross),
                                  ("avg_abs_G_squared", g_sq))}
    out = {"initial": [16, 15, 3], "finals": len(finals), "rho": str(rho), "q": str(q),
           "targets": ["form_factor_general", "gradient"], "wall_s": round(t.wall, 3), "cpu_s": round(t.cpu, 3),
           "sums_over_finals": {k: str(v) for k, v in totals.items()},
           "note": "Overlap sums, not rates; units hbar/a1 for G."}
    print(out)
    return out


def main():
    payload = {"environment": environment(), "workers": 1}
    payload["identity_matrix_n_le_5"] = identity_matrix()
    payload["identity_stress"] = stress_identities()
    payload["circular_to_1s_benchmark"] = circular_benchmark()
    payload["cartesian_status"] = cartesian_status()
    payload["single_transition_timings"] = single_timings()
    payload["sweep_16_15_3"] = sweep_timing()
    payload["peak_rss_mib"] = round(peak_rss_mib(), 1)
    print("written", write("operators.json", payload))


if __name__ == "__main__":
    main()
