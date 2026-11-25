"""The exact radial building blocks against independent mpmath evaluations."""

import mpmath
from flint import fmpq

from hydroff.radial import hypergeometric_factors, laguerre_coefficients, moments


def as_mpf(x: fmpq) -> mpmath.mpf:
    return mpmath.mpf(int(x.p)) / int(x.q)


def test_hypergeometric_recurrence_matches_2f1():
    mpmath.mp.dps = 60
    for u in (fmpq(1, 100), fmpq(1), fmpq(7, 3), fmpq(100), fmpq(250000)):
        for l in range(5):
            h = hypergeometric_factors(l, 14, u)
            for s in range(15):
                if h[s] == 0:
                    # Exact zero, e.g. H_{0,2}(1): the equivalent Gegenbauer form
                    # t^(2l+s+3) C_{s+1}^{l+1}(t) / C_{s+1}^{l+1}(1), t = (1+u)^(-1/2), vanishes.
                    t = 1 / mpmath.sqrt(1 + as_mpf(u))
                    assert abs(mpmath.gegenbauer(s + 1, l + 1, t)) < mpmath.mpf(10) ** -50, (l, s, u)
                    continue
                expected = mpmath.hyp2f1(l + mpmath.mpf(3) / 2 + mpmath.mpf(s) / 2,
                                         l + 2 + mpmath.mpf(s) / 2, l + mpmath.mpf(3) / 2, -as_mpf(u))
                assert abs(as_mpf(h[s]) - expected) <= mpmath.mpf(10) ** -50 * abs(expected), (l, s, u)


def test_laguerre_coefficients_match_mpmath():
    mpmath.mp.dps = 40
    for n, l in [(1, 0), (3, 1), (7, 2), (12, 5)]:
        scale = fmpq(2, n)
        coeffs = laguerre_coefficients(n, l, scale)
        for x in (mpmath.mpf("0.3"), mpmath.mpf(2), mpmath.mpf(11)):
            poly = sum(as_mpf(c) * x**k for k, c in enumerate(coeffs))
            expected = mpmath.laguerre(n - l - 1, 2 * l + 1, as_mpf(scale) * x)
            assert abs(poly - expected) <= mpmath.mpf(10) ** -30 * max(1, abs(expected))


def test_moments_match_quadrature():
    mpmath.mp.dps = 30
    for delta, q in [(fmpq(3, 2), fmpq(1, 3)), (fmpq(7, 10), fmpq(2)), (fmpq(1, 4), fmpq(1, 10))]:
        for l in range(4):
            got = moments(l, -1, 5, delta, q)  # s = -1 .. 3; s = -1 is needed by the operator form factors
            for s in range(-1, 4):
                d, qq = as_mpf(delta), as_mpf(q)
                f = lambda r: r ** (l + s + 2) * mpmath.exp(-d * r) * mpmath.sqrt(mpmath.pi / (2 * qq * r)) \
                    * mpmath.besselj(l + mpmath.mpf(1) / 2, qq * r)
                ref = mpmath.quad(f, [0, 5, 20, 80, mpmath.inf])
                assert abs(as_mpf(got[s + 1]) - ref) <= mpmath.mpf(10) ** -20 * abs(ref), (l, s, delta, q)


def test_hypergeometric_cache_limit():
    """The cache limit is a user option: results do not depend on it, 0 keeps nothing,
    lowering it releases the cache, and the default stays 4096."""
    import hydroff
    from hydroff import radial

    assert hydroff.hypergeometric_cache_limit() == radial.DEFAULT_HYPERGEOMETRIC_CACHE_LIMIT == 4096
    rho, q = fmpq(131, 100), fmpq(2, 3)
    cases = [((12, 5, 0), (13, 6, 0)), ((9, 8, 0), (10, 9, 0)), ((7, 0, 0), (8, 0, 0))]

    def integrals():
        hydroff.clear_caches()
        return [(radial.radial_integrals(*i[:2], *f[:2], rho, q),
                 dict(radial.gradient_radial_integrals(*i[:2], *f[:2], rho, q)))  # uses s = -1 too
                for i, f in cases]

    try:
        reference = integrals()
        assert len(radial._H_CACHE) > 1
        assert hydroff.set_hypergeometric_cache_limit(1) == 4096
        assert len(radial._H_CACHE) == 0  # lowering the limit below the content releases it
        assert integrals() == reference and len(radial._H_CACHE) == 1
        assert hydroff.set_hypergeometric_cache_limit(0) == 1
        assert integrals() == reference and len(radial._H_CACHE) == 0
        for bad, error in ((-1, ValueError), (2.0, TypeError), (True, TypeError)):
            try:
                hydroff.set_hypergeometric_cache_limit(bad)
            except error:
                pass
            else:
                raise AssertionError(f"{bad!r} accepted")
        assert hydroff.hypergeometric_cache_limit() == 0
    finally:
        hydroff.set_hypergeometric_cache_limit(radial.DEFAULT_HYPERGEOMETRIC_CACHE_LIMIT)
        hydroff.clear_caches()
