"""Exact Wigner 3j symbols for integer angular momenta (Racah formula)."""

from __future__ import annotations

from functools import lru_cache
from math import factorial

from flint import fmpq

from .exact import Radicand


@lru_cache(maxsize=1 << 16)
def three_j(j1: int, j2: int, j3: int, m1: int, m2: int, m3: int) -> tuple[fmpq, Radicand]:
    """Return (r, P) with (j1 j2 j3; m1 m2 m3) = r * sqrt(P), exactly.

    The radicand P is returned as prime exponents; callers must not mutate it.
    """
    if (m1 + m2 + m3 != 0 or not abs(j1 - j2) <= j3 <= j1 + j2
            or abs(m1) > j1 or abs(m2) > j2 or abs(m3) > j3):
        return fmpq(0), Radicand()
    if m1 == m2 == m3 == 0 and (j1 + j2 + j3) % 2:
        return fmpq(0), Radicand()

    kmin = max(0, j2 - j3 - m1, j1 - j3 + m2)
    kmax = min(j1 + j2 - j3, j1 - m1, j2 + m2)
    total = fmpq(0)
    for k in range(kmin, kmax + 1):
        den = (factorial(k) * factorial(j3 - j2 + k + m1) * factorial(j3 - j1 + k - m2)
               * factorial(j1 + j2 - j3 - k) * factorial(j1 - k - m1) * factorial(j2 - k + m2))
        total += fmpq(-1 if k % 2 else 1, den)
    if total == 0:
        return fmpq(0), Radicand()
    if (j1 - j2 - m3) % 2:
        total = -total

    rad = Radicand()
    rad.times_factorial(j1 + j2 - j3).times_factorial(j1 - j2 + j3).times_factorial(-j1 + j2 + j3)
    rad.times_factorial(j1 + j2 + j3 + 1, -1)
    for n in (j1 + m1, j1 - m1, j2 + m2, j2 - m2, j3 + m3, j3 - m3):
        rad.times_factorial(n)
    return total, rad
