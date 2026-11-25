"""One transition at one momentum: the aligned and general-direction form factors.

Run:  python examples/single_transition.py
"""

import hydroff

# 3d(m=1) -> 2p(m=1); final Bohr radius 1.31 times the initial one; q = |Q| a1 / hbar.
# Pass rho and q as strings so that decimals stay exact.
res = hydroff.compute(initial=(3, 2, 1), final=(2, 1, 1), rho="1.31", q="2",
                      targets=["form_factor_aligned", "form_factor_general"])

print("aligned F (q along the quantization axis):", res.form_factor_aligned)

# General direction: F(theta, phi) = sum_l C_l Y_{l m}(theta, phi), m = m1 - m2.
print("general expansion, m =", res.form_factor_general.m)
for term in res.form_factor_general.terms:
    print(f"  C_{term.l} * Y_{term.l},{term.m}:  C = {term.coefficient}")
print("F at theta = pi/3, phi = 0.25:", res.form_factor_general.evaluate("pi/3", "0.25"))
print("F at theta = 0 equals the aligned value:", res.form_factor_general.evaluate(0, 0))

# Each value carries a rigorous bound on |printed - true| and status flags.
f = res.form_factor_aligned
print("error bound:", f.error_bound, "| rigorous:", f.rigorous, "| target met:", f.target_met,
      "| exact zero:", f.exact_zero)
print("as a Python complex:", complex(f))

# A selection-rule zero is reported as exact, not as a small number.
print("m1 != m2, aligned:", hydroff.form_factor(3, 2, 1, 2, 1, 0, "1.31", "2"))
