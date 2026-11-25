"""Many final states for one initial state: the pattern a decay-rate calculation needs.

For a general direction, F(q_hat) = sum_l C_l Y_{l m}(q_hat) with a single m, so the
orthonormality of spherical harmonics gives the direction average exactly:

    (1/4 pi) * integral |F|^2 dOmega_q = (1/4 pi) * sum_l |C_l|^2.

direction_average_abs_squared() returns that average with an exact value attached, so the
sum over final states below is exact and its printed value has a rigorous bound.

Run:  python examples/final_state_sweep.py
"""

import time

import hydroff
from hydroff import Exact, Number, Precision

initial = (16, 15, 3)        # a pionic-helium-like circular state
rho, q = "1.30937", "16.72"  # pi-/mu- reduced-mass ratio for 4He; bound -> bound q for Z = 2

start = time.perf_counter()
averages = {}
for n2 in range(1, 21):
    for l2 in range(n2):
        for m2 in range(-l2, l2 + 1):
            res = hydroff.compute(initial, (n2, l2, m2), rho, q, ("form_factor_general",))
            averages[(n2, l2, m2)] = res.form_factor_general.direction_average_abs_squared()
elapsed = time.perf_counter() - start

total = Number.from_exact(Exact.total([a.exact for a in averages.values()]), Precision(digits=12))
print(f"{len(averages)} final states with n2 <= 20 in {elapsed:.1f} s")
print("sum over these final states of the direction-averaged |F|^2:", total)
print("largest contributions:")
for state, avg in sorted(averages.items(), key=lambda kv: -float(kv[1].real))[:5]:
    print("  final", state, avg)
