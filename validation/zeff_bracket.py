"""How strongly the bound-state overlap sum depends on Z_eff (a sensitivity test for the decay-rate stage).

For a pion in state (n1, l1, m1) this sums S = sum_f (1/4pi) int |F_if(Q)|^2 dOmega over the bound
muon states n2 <= 25, exactly, for Z_eff = 2 and Z_eff = 1, at a single fixed kick: the bound -> bound
kinematics of examples/decay_rate/README.md, rho = mu_pi/mu_mu = 1.30937 and q = 16.72 (Z = 2) or 33.44 (Z = 1).
By closure the sum over all final states, continuum included, is 1.  S is the sudden-approximation
overlap sum, NOT a branching fraction: the physical rate needs channel-dependent factors K_if
(phase space, neutrino energy per channel, weak-operator structure) not derived here.  Z_eff = 1 and
2 are sensitivity tests, not guaranteed bounds.

Run from hydroff/:  python validation/zeff_bracket.py
"""

from __future__ import annotations

from _common import Timer, environment, write
import hydroff
from hydroff import Exact, Number, Precision

RHO = "1.30937"
Q_BY_Z = {2: "16.72", 1: "33.44"}
INITIAL = [(16, 15, 0), (17, 16, 0), (16, 0, 0)]
N2_MAX, N2_PARTIAL = 25, 20


def overlap_sum(initial, q):
    partial, parts = None, []
    for n2 in range(1, N2_MAX + 1):
        for l2 in range(n2):
            for m2 in range(-l2, l2 + 1):
                res = hydroff.compute(initial, (n2, l2, m2), RHO, q, ("form_factor_general",))
                parts.append(res.form_factor_general.direction_average_abs_squared().exact)
        if n2 == N2_PARTIAL:
            partial = Number.from_exact(Exact.total(parts), Precision(digits=12))
    return partial, Number.from_exact(Exact.total(parts), Precision(digits=12))


def main():
    rows = []
    for initial in INITIAL:
        for z, q in Q_BY_Z.items():
            hydroff.clear_caches()
            with Timer() as t:
                partial, total = overlap_sum(initial, q)
            rows.append({"initial": initial, "Z_eff": z, "rho": RHO, "q": q,
                         f"overlap_sum_n2_le_{N2_PARTIAL}": str(partial), f"overlap_sum_n2_le_{N2_MAX}": str(total),
                         "seconds": round(t.wall, 2)})
            print(rows[-1])
    write("zeff_bracket.json", {"environment": environment(), "note": __doc__, "rows": rows})


if __name__ == "__main__":
    main()
