"""Operator form factors: the momentum (gradient), 1/r and p^2 overlaps, version 0.3.0.

    G       = <f| exp(i q.r) p |i>        p = -i grad on the initial state, units hbar/a1
    G_final = <f| p exp(i q.r) |i>        p on the final state
    W_k     = <f| exp(i q.r) r^k |i>      integer k >= -1, units a1^k
    T       = <f| exp(i q.r) p^2 |i>      through the Schrodinger equation

The weak vector overlap of a bound pion -> bound muon decay (examples/decay_rate/) is built from G and F.  This
example shows the objects, two exact identities, and exact direction averages summed over
final states.

Run:  python examples/operator_form_factors.py
"""

import time

import hydroff
from hydroff import Exact, Number, Precision

rho, q = "1.30937", "16.722"   # pionic helium, Z = 2: bound -> bound kinematics
initial, final = (16, 15, 3), (1, 0, 0)

# All operator targets for one transition.
res = hydroff.compute(initial, final, rho, q,
                      ("form_factor_general", "gradient", "gradient_final", "kinetic"), radial_powers=(-1,))
g = res.gradient
print("G_z = sum_l c_l Y_{l,m}:", [(t.l, str(t.coefficient)) for t in g.components[0].terms][:2], "...")
print("G at (theta, phi) = (0.4, 0.2):", {axis: str(v) for axis, v in g.evaluate("0.4", "0.2").items()})
print("q_hat.G at the same direction:", g.longitudinal.evaluate("0.4", "0.2"))

# G_final = G + q F holds exactly; check it numerically along the direction (0.4, 0.2).
lhs = res.gradient_final.longitudinal.evaluate("0.4", "0.2", digits=30)
rhs_g = g.longitudinal.evaluate("0.4", "0.2", digits=30)
f_at = res.form_factor_general.evaluate("0.4", "0.2", digits=30)
print("q_hat.G_final - q_hat.G - q F =", complex(lhs) - complex(rhs_g) - float(q) * complex(f_at),
      "(machine-precision check)")

# For a circular state decaying to 1s, q_hat.G_final = -c_L F exactly (an analytic benchmark).
print("q_hat.G_final / F =", complex(lhs) / complex(f_at), "(= -c_L = 8.19387558 hbar/a1)")

# Direction averages, summed exactly over all final states with n2 <= 6.
start = time.perf_counter()
sums = {"<|F|^2>": [], "<conj(F) q_hat.G>": [], "<|G|^2>": []}
for n2 in range(1, 7):
    for l2 in range(n2):
        for m2 in range(-l2, l2 + 1):
            r = hydroff.compute(initial, (n2, l2, m2), rho, q, ("form_factor_general", "gradient"))
            f, grad = r.form_factor_general, r.gradient
            sums["<|F|^2>"].append(f.direction_average_abs_squared().exact)
            sums["<conj(F) q_hat.G>"].append(f.direction_average_product(grad.longitudinal).exact)
            sums["<|G|^2>"].append(grad.direction_average_norm_squared().exact)
print(f"final states with n2 <= 6 ({len(sums['<|F|^2>'])}) in {time.perf_counter() - start:.2f} s:")
for name, values in sums.items():
    print(f"  sum of {name}:", Number.from_exact(Exact.total(values), Precision(12)))
