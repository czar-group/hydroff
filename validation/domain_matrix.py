"""Deterministic validation matrix: primary domain, parameter and precision stress.

Checks applied to every case (results and failures are kept in domain_matrix.json):
- every requested output meets its accuracy target with a rigorous bound;
- the general expansion at theta = 0 equals the aligned form factor (within the two bounds);
- swap symmetry: F(s2 -> s1; 1/rho, q rho) = (-1)^(l1+l2) conj F(s1 -> s2; rho, q), aligned case;
- exhaustively for all aligned pairs with n1, n2 <= 10 at three (rho, q) points;
- for every final state n2 <= 20 from n = 16, l = 15 initial states at the pionic-helium point;
- at q = 0 and rho = 1, exact orthonormality (all aligned pairs with n <= 7);
- 10-digit and 40-digit results agree within the sum of their bounds (honesty of the bound).

Run from hydroff/:  python validation/domain_matrix.py
"""

from __future__ import annotations

import itertools
from fractions import Fraction

from flint import fmpq

from _common import Timer, environment, mid, peak_rss_mib, write
import hydroff

RHO = ["0.1", "0.5", "1", "1.31", "2", "10"]
Q = ["0", "0.1", "0.66", "3", "15", "100"]
PAIRS = [
    ((1, 0, 0), (1, 0, 0)), ((2, 1, 1), (2, 1, 0)), ((3, 2, -1), (2, 1, -1)), ((3, 0, 0), (5, 2, 0)),
    ((4, 3, 3), (4, 3, 3)), ((5, 1, 0), (6, 0, 0)), ((6, 5, -4), (4, 2, -1)), ((7, 3, 2), (7, 4, 2)),
    ((8, 0, 0), (8, 1, 1)), ((9, 8, 5), (10, 9, 5)), ((10, 4, -3), (12, 6, -2)), ((12, 11, 11), (11, 10, 10)),
    ((14, 0, 0), (14, 1, 0)), ((14, 13, 0), (15, 14, 0)), ((16, 15, 3), (16, 15, 3)), ((16, 15, 15), (14, 13, 13)),
    ((16, 14, 2), (17, 16, -1)), ((17, 16, 0), (16, 0, 0)), ((18, 9, 4), (18, 9, 4)), ((19, 2, 1), (20, 3, 1)),
    ((20, 19, 19), (20, 19, 19)), ((20, 0, 0), (20, 19, 0)), ((20, 10, -5), (19, 12, -5)), ((13, 11, 9), (12, 11, 9)),
]
STRESS_RHO = ["0.01", "100"]
STRESS_Q = ["0.000001", "1000"]
STRESS_PAIRS = [((25, 0, 0), (25, 1, 0)), ((30, 29, 5), (30, 28, 5)), ((50, 25, 3), (50, 24, 3)),
                ((50, 49, 49), (49, 48, 48)), ((40, 3, 1), (45, 4, -2))]


def bound(number) -> Fraction:
    return Fraction(number.error_bound)


def as_fraction_pair(number) -> tuple[Fraction, Fraction]:
    return Fraction(number.real), Fraction(number.imag)


def close(a, b) -> bool:
    """|a - b| <= bound(a) + bound(b), comparing printed values."""
    (ar, ai), (br, bi) = as_fraction_pair(a), as_fraction_pair(b)
    diff = abs(ar - br) + abs(ai - bi)
    return diff <= bound(a) + bound(b)


def all_outputs(res: hydroff.FormFactorResult):
    yield res.form_factor_aligned
    yield res.normalization
    for t in res.form_factor_general.terms:
        yield t.coefficient
    for d in (res.angular_aligned, res.radial_integral, res.wigner_product):
        yield from d.values()
    for t in res.angular_general.values():
        yield t.coefficient


def check_case(s1, s2, rho, q, digits=10):
    rec = {"initial": s1, "final": s2, "rho": rho, "q": q, "digits": digits}
    with Timer() as t:
        res = hydroff.compute(s1, s2, rho, q, hydroff.FORM_FACTOR_TARGETS + hydroff.INTERMEDIATE_TARGETS, digits=digits)
    rec["seconds"] = round(t.wall, 5)
    outs = list(all_outputs(res))
    rec["outputs"] = len(outs)
    rec["all_targets_met"] = all(o.target_met for o in outs)
    rec["all_rigorous"] = all(o.rigorous for o in outs)
    rec["exact_zero_outputs"] = sum(o.exact_zero for o in outs)
    f = res.form_factor_aligned
    rec["F_aligned"] = str(f)
    at_pole = res.form_factor_general.evaluate(0, 0, digits=digits)
    rec["general_at_pole_matches_aligned"] = close(at_pole, f)
    if s1[2] == s2[2]:
        r, qq = hydroff.to_rational(rho), hydroff.to_rational(q)
        g = hydroff.compute(s2, s1, 1 / r, qq * r, ("form_factor_aligned",), digits).form_factor_aligned
        sign = -1 if (s1[1] + s2[1]) % 2 else 1
        fr, fi = as_fraction_pair(f)
        gr, gi = as_fraction_pair(g)
        diff = abs(gr - sign * fr) + abs(gi + sign * fi)  # conj flips the imaginary part
        rec["swap_symmetry_holds"] = diff <= bound(f) + bound(g)
    return rec, res


def main():
    records, failures = [], []

    def keep(rec):
        records.append(rec)
        ok = rec["all_targets_met"] and rec["all_rigorous"] and rec["general_at_pole_matches_aligned"] \
            and rec.get("swap_symmetry_holds", True)
        if not ok:
            failures.append(rec)
            print("FAIL", rec)

    with Timer() as t_primary:
        for (s1, s2), rho, q in itertools.product(PAIRS, RHO, Q):
            keep(check_case(s1, s2, rho, q)[0])
    print(f"primary: {len(records)} cases in {t_primary.wall:.1f}s, failures {len(failures)}")

    with Timer() as t_stress:
        for (s1, s2), rho, q in itertools.product(STRESS_PAIRS, RHO[1:5] + STRESS_RHO, ["0.1", "15"] + STRESS_Q):
            rec, _ = check_case(s1, s2, rho, q)
            rec["stress"] = True
            keep(rec)
    print(f"parameter stress done in {t_stress.wall:.1f}s, failures {len(failures)}")

    # Exhaustive aligned pairs n <= 10 at three points, with pole and swap checks.
    states10 = [(n, l, m) for n in range(1, 11) for l in range(n) for m in range(-l, l + 1)]
    exhaustive = 0
    with Timer() as t_exh:
        for (rho, q) in [("1.31", "15"), ("1", "0.66"), ("0.1", "100")]:
            for s1, s2 in itertools.product(states10, repeat=2):
                if s1[2] != s2[2]:
                    continue
                exhaustive += 1
                rec, _ = check_case(s1, s2, rho, q)
                if not (rec["all_targets_met"] and rec["general_at_pole_matches_aligned"]
                        and rec["swap_symmetry_holds"]):
                    failures.append(dict(rec, exhaustive=True))
    print(f"exhaustive n<=10: {exhaustive} aligned pairs in {t_exh.wall:.1f}s, failures {len(failures)}")

    # Pionic-helium scenario: every final state with n2 <= 20 from n = 16, l = 15 initial
    # states, general direction.  rho = mu_pi/mu_mu for 4He (1.30937); q for bound -> bound decay:
    # E_nu = 33.763 MeV (atom recoil, no muon kinetic energy), Q = E_nu M/(M + m_mu), q = Q/(mu_pi alpha Z):
    # 16.72 for Z = 2 and 33.44 for a screened Z_eff = 1 (kinematics in examples/decay_rate/README.md).
    finals20 = [(n, l, m) for n in range(1, 21) for l in range(n) for m in range(-l, l + 1)]
    physical = 0
    with Timer() as t_phys:
        for initial, q in itertools.product([(16, 15, 0), (16, 15, 3), (16, 15, 15)], ["16.72", "33.44"]):
            for s2 in finals20:
                res = hydroff.compute(initial, s2, "1.30937", q, ("form_factor_general",))
                physical += 1
                if not all(t.coefficient.target_met for t in res.form_factor_general.terms):
                    failures.append({"physical": True, "initial": initial, "final": s2, "q": q})
    print(f"physical sweep: {physical} transitions in {t_phys.wall:.1f}s, failures {len(failures)}")

    # Exact orthonormality at q = 0, rho = 1, n <= 7.
    states7 = [(n, l, m) for n in range(1, 8) for l in range(n) for m in range(-l, l + 1)]
    ortho = ortho_fail = 0
    for s1, s2 in itertools.product(states7, repeat=2):
        if s1[2] != s2[2]:
            continue
        f = hydroff.exact_pieces(s1, s2, 1, 0).form_factor_aligned
        ok = (f.terms == ((1, fmpq(1)),) and f.ipow == 0) if s1 == s2 else f.is_zero
        ortho += 1
        if not ok:
            ortho_fail += 1
            failures.append({"orthonormality": True, "initial": s1, "final": s2})
    print(f"orthonormality: {ortho} pairs, failures {ortho_fail}")

    # Bound honesty: 10 vs 40 digits, and 50-digit stress requests.
    precision_records = []
    for (s1, s2), (rho, q) in itertools.product(PAIRS[::3] + STRESS_PAIRS, [("1.31", "0.1"), ("0.5", "15")]):
        lo = hydroff.compute(s1, s2, rho, q, ("form_factor_aligned", "form_factor_general"), digits=10)
        with Timer() as t:
            hi = hydroff.compute(s1, s2, rho, q, ("form_factor_aligned", "form_factor_general"), digits=50)
        pairs = [(lo.form_factor_aligned, hi.form_factor_aligned)] + [
            (a.coefficient, b.coefficient) for a, b in zip(lo.form_factor_general.terms, hi.form_factor_general.terms)]
        ok = all(close(a, b) and b.target_met for a, b in pairs)
        precision_records.append({"initial": s1, "final": s2, "rho": rho, "q": q, "consistent": ok,
                                  "seconds_50_digits": round(t.wall, 4), "F_50_digits": str(hi.form_factor_aligned)})
        if not ok:
            failures.append(precision_records[-1])
    print(f"precision: {len(precision_records)} cases, failures {sum(not r['consistent'] for r in precision_records)}")

    write("domain_matrix.json", {
        "environment": environment(),
        "summary": {
            "primary_and_stress_cases": len(records),
            "primary_cases": sum(not r.get("stress") for r in records),
            "stress_cases": sum(bool(r.get("stress")) for r in records),
            "exhaustive_aligned_pairs_n_le_10": exhaustive,
            "exhaustive_seconds": round(t_exh.wall, 1),
            "physical_sweep_transitions": physical,
            "physical_sweep_seconds": round(t_phys.wall, 1),
            "orthonormality_pairs_n_le_7": ortho,
            "precision_cases": len(precision_records),
            "failures": len(failures),
            "max_seconds_per_case": max(r["seconds"] for r in records),
            "peak_rss_mib": round(peak_rss_mib(), 1),
        },
        "failures": failures,
        "records": records,
        "precision": precision_records,
    })


if __name__ == "__main__":
    main()
