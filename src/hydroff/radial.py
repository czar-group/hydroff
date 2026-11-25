"""Exact evaluation of the radial integral I_l (the paper, Section 2.1).

I_l = int_0^inf r^(2+l1+l2) exp(-delta r) L1(2r/n1) j_l(q r) L2(2r/(rho n2)) dr,
delta = 1/n1 + 1/(rho n2).

Expanding both Laguerre polynomials in powers of r (the paper, Section 2.2) and
multiplying the two coefficient arrays gives I_l = sum_j c_j J_{l, s0+j} with
s0 = l1 + l2 - l and the moments

J_{l,s} = int_0^inf r^(l+s+2) exp(-delta r) j_l(q r) dr
        = 2^(l+1) (l+1)! q^l (2l+s+2)! / ((2l+2)! delta^(2l+s+3)) H_{l,s}(u),

where u = q^2/delta^2 and H_{l,s}(u) = 2F1(l+3/2+s/2, l+2+s/2; l+3/2; -u) is
the hypergeometric factor of the Laguerre-Bessel integral.  H satisfies the exact
three-term recurrence (derived in the accompanying paper)

H_{l,0} = (1+u)^(-l-2),   H_{l,1} = (1 - u/(2l+3)) (1+u)^(-l-3),
H_{l,s+1} = (2(s+l+2) H_{l,s} - (s+1) H_{l,s-1}) / ((s+2l+3)(1+u)).

The recurrence also holds at s = 0 with H_{l,-1} = (1+u)^(-l-1), the moment
J_{l,-1} = 2^l l! q^l / (delta^2 + q^2)^(l+1) that the operator form factors
need (r^-1 weights and the gradient's (R' - l R/r) component).

For rational rho and q every quantity here is rational, so I_l is computed
exactly; cancellation in the sums costs nothing.
"""

from __future__ import annotations

from collections.abc import Mapping
from functools import lru_cache
from math import factorial
from types import MappingProxyType

from flint import fmpq


@lru_cache(maxsize=4096)
def laguerre_coefficients(n: int, l: int, scale: fmpq) -> tuple[fmpq, ...]:
    """Coefficients a_k of r^k in L^{2l+1}_{n-l-1}(scale * r): lambda_k(n, l, scale) of the paper, Section 2.2."""
    big_n, alpha = n - l - 1, 2 * l + 1
    top = factorial(big_n + alpha)
    out = []
    power = fmpq(1)
    for k in range(big_n + 1):
        out.append(fmpq(top, factorial(k) * factorial(big_n - k) * factorial(k + alpha)) * power)
        power *= -scale
    return tuple(out)


def product_coefficients(n1: int, l1: int, n2: int, l2: int, rho: fmpq) -> tuple[fmpq, ...]:
    """Coefficients c_j of r^j in L1(2r/n1) * L2(2r/(rho n2))."""
    a = laguerre_coefficients(n1, l1, fmpq(2, n1))
    b = laguerre_coefficients(n2, l2, fmpq(2) / (rho * n2))
    return tuple(convolve(a, b))


_H_CACHE: dict[tuple[int, fmpq], list[fmpq]] = {}
DEFAULT_HYPERGEOMETRIC_CACHE_LIMIT = 4096
_H_CACHE_LIMIT = DEFAULT_HYPERGEOMETRIC_CACHE_LIMIT


def hypergeometric_cache_limit() -> int:
    """The largest number of hypergeometric sequences H_{l,s} kept between calls."""
    return _H_CACHE_LIMIT


def set_hypergeometric_cache_limit(limit: int) -> int:
    """Keep at most `limit` hypergeometric sequences H_{l,s}; return the previous limit.

    One sequence is kept per (l, u), u = q^2/delta^2, and when the cache is full it is
    emptied.  The default, DEFAULT_HYPERGEOMETRIC_CACHE_LIMIT = 4096, speeds up sweeps over
    final states that share rho, q and n1, n2.  A single transition uses each sequence
    once, so at large n the cache only holds memory: about 2.9-3.5 GiB at n = 700 with
    the default, against under 0.5 GiB with a limit of 1 or 0, at the same speed.
    0 keeps none.  Results do not depend on the limit.  It applies to this process;
    configuration runs pass it to their workers ([run] hypergeometric_cache).
    """
    global _H_CACHE_LIMIT
    if isinstance(limit, bool) or not isinstance(limit, int):
        raise TypeError(f"the cache limit must be an integer, got {limit!r}")
    if limit < 0:
        raise ValueError(f"the cache limit must be >= 0, got {limit}")
    previous, _H_CACHE_LIMIT = _H_CACHE_LIMIT, limit
    if len(_H_CACHE) > limit:
        _H_CACHE.clear()
    return previous


def hypergeometric_factors(l: int, smax: int, u: fmpq) -> list[fmpq]:
    """H_{l,s}(u) for s = 0..smax, exactly (cached and extended on demand)."""
    key = (l, u)
    w = 1 / (1 + u)
    h = _H_CACHE.get(key)
    if h is None:
        h = [w ** (l + 2), (1 - u / (2 * l + 3)) * w ** (l + 3)]
        if _H_CACHE_LIMIT > 0:
            if len(_H_CACHE) >= _H_CACHE_LIMIT:
                _H_CACHE.clear()
            _H_CACHE[key] = h
    while len(h) <= smax:
        s = len(h) - 1
        h.append((2 * (s + l + 2) * h[s] - (s + 1) * h[s - 1]) * w / (s + 2 * l + 3))
    return h


def moments(l: int, s_first: int, count: int, delta: fmpq, q: fmpq) -> list[fmpq]:
    """J_{l,s} for s = s_first .. s_first+count-1 (s_first >= -1), exactly."""
    if s_first < -1:
        raise ValueError("s >= -1 required: J_{l,s} with s < -1 is not rational in delta and q")
    u = q * q / (delta * delta)
    h = hypergeometric_factors(l, max(s_first + count - 1, 0), u)
    if s_first == -1:
        h = {-1: (1 / (1 + u)) ** (l + 1), **dict(enumerate(h))}
    prefactor = fmpq(2 ** (l + 1) * factorial(l + 1), factorial(2 * l + 2)) * q**l
    inv_delta = 1 / delta
    out = []
    scale = prefactor * factorial(2 * l + s_first + 2) * inv_delta ** (2 * l + s_first + 3)
    for s in range(s_first, s_first + count):
        out.append(scale * h[s])
        scale *= (2 * l + s + 3) * inv_delta
    return out


def convolve(a, b) -> list[fmpq]:
    """Coefficients of the product of two polynomials given by coefficient lists."""
    c = [fmpq(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i + j] += x * y
    return c


def moment_sum(c, power: int, l: int, delta: fmpq, q: fmpq) -> fmpq:
    """sum_j c_j int_0^inf r^(2+power+j) exp(-delta r) j_l(q r) dr = sum_j c_j J_{l, power+j-l}."""
    if q == 0 and l > 0:
        return fmpq(0)
    return sum((cj * jm for cj, jm in zip(c, moments(l, power - l, len(c), delta, q))), fmpq(0))


@lru_cache(maxsize=4096)
def radial_integrals(n1: int, l1: int, n2: int, l2: int, rho: fmpq, q: fmpq,
                     k: int = 0) -> tuple[fmpq, ...]:
    """Exact I_l (the paper, Section 2.1), with an extra factor r^k (k >= -1) in the integrand,
    for l = |l1-l2|, |l1-l2|+2, ..., l1+l2.

    Independent of m1 and m2, so sweeps over magnetic numbers reuse it (cached).
    """
    c = product_coefficients(n1, l1, n2, l2, rho)
    delta = fmpq(1, n1) + 1 / (rho * n2)
    return tuple(moment_sum(c, l1 + l2 + k, l, delta, q) for l in range(abs(l1 - l2), l1 + l2 + 1, 2))


def derivative_polynomials(a, l: int, rate: fmpq) -> tuple[list[fmpq], list[fmpq]]:
    """The radial parts of the gradient of R = r^l exp(-rate r) P(r), P = sum_k a_k r^k:

    R' - l R/r     = r^l     exp(-rate r) P_plus(r),   P_plus  = P' - rate P,
    R' + (l+1) R/r = r^(l-1) exp(-rate r) P_minus(r),  P_minus = (2l+1) P + r (P' - rate P).
    """
    n = len(a)
    plus = [(k + 1) * a[k + 1] - rate * a[k] for k in range(n - 1)] + [-rate * a[-1]]
    minus = [(2 * l + 1 + k) * a[k] - (rate * a[k - 1] if k else 0) for k in range(n)] + [-rate * a[-1]]
    return plus, minus


@lru_cache(maxsize=4096)
def gradient_radial_integrals(n1: int, l1: int, n2: int, l2: int, rho: fmpq, q: fmpq,
                              side: str = "initial") -> Mapping[tuple[int, int], fmpq]:
    """Radial integrals of the gradient of one state against the other, exactly.

    side = "initial" differentiates R1 = R_{n1 l1}(r; 1), "final" differentiates
    R2 = R_{n2 l2}(r; rho).  Keys (L, l): L = l_d + 1 uses R_d' - l_d R_d/r and
    L = l_d - 1 uses R_d' + (l_d+1) R_d/r, where d is the differentiated state;
    l runs over |L - l_o|, ..., L + l_o in steps of 2, o being the other state.
    The values omit the normalization constants, as I_l does:

    int_0^inf r^2 [r^l_o e^{-r/(a_o n_o)} P_o] [D_L (r^l_d e^{-r/(a_d n_d)} P_d)] j_l(q r) dr.
    """
    a = laguerre_coefficients(n1, l1, fmpq(2, n1))
    b = laguerre_coefficients(n2, l2, fmpq(2) / (rho * n2))
    delta = fmpq(1, n1) + 1 / (rho * n2)
    if side == "initial":
        (pd, ld, rate), (po, lo) = (a, l1, fmpq(1, n1)), (b, l2)
    elif side == "final":
        (pd, ld, rate), (po, lo) = (b, l2, 1 / (rho * n2)), (a, l1)
    else:
        raise ValueError('side must be "initial" or "final"')
    plus, minus = derivative_polynomials(pd, ld, rate)
    out = {}
    for big_l, poly, power in ((ld + 1, plus, l1 + l2), (ld - 1, minus, l1 + l2 - 1)):
        if big_l < 0:
            continue
        c = convolve(poly, po)
        for l in range(abs(big_l - lo), big_l + lo + 1, 2):
            out[(big_l, l)] = moment_sum(c, power, l, delta, q)
    return MappingProxyType(out)  # cached: read-only


def clear_caches() -> None:
    """Release cached Laguerre coefficients, hypergeometric sequences and radial integrals.

    hydroff.clear_caches (operators.clear_caches) also releases the angular caches.
    """
    laguerre_coefficients.cache_clear()
    radial_integrals.cache_clear()
    gradient_radial_integrals.cache_clear()
    _H_CACHE.clear()
