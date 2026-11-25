"""Fifty digits, exact algebraic values, and large n.

Run:  python examples/high_precision_and_exact.py
"""

import hydroff

# 50 significant digits: the work is exact until the final rounding, so this is cheap.
print(hydroff.form_factor(2, 1, 1, 2, 1, 1, "1", "0.66", digits=50))

# The exact value behind every output: i^k pi^(a/2) rho^(b/2) sum_d c_d sqrt(d).
pieces = hydroff.exact_pieces((2, 1, 1), (2, 1, 1), "1", "0.66")
print(pieces.form_factor_aligned.to_dict())

# Large n: n = 50 and n = 100 run in well under a second, with the same rigorous bound.
print(hydroff.form_factor(50, 0, 0, 50, 1, 0, "1.31", "0.1"))
print(hydroff.form_factor(100, 2, 0, 99, 1, 0, "1.31", "0.1"))

# Accuracy is relative by default, so even tiny values get their full significant digits.
print(hydroff.form_factor(50, 49, 49, 50, 49, 49, "1.31", "15", digits=30))
# 1000 significant digits cost little more than 10.
print(hydroff.form_factor(16, 15, 3, 14, 3, 3, "1.30937", "16.72", digits=1000).error_bound)
