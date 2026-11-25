"""Operator form factors: exp(i q.r) combined with the momentum p = -i grad, r^k and p^2.

Units and conventions are those of formfactor.py: lengths in the initial Bohr
radius a1, momenta (q and p) in hbar/a1, rho = a2/a1, Condon-Shortley
spherical harmonics.  Every result is an exact harmonic expansion in the
direction of q, like the general form factor F.

Gradient (momentum) form factors, with spherical components
V_{+1} = -(V_x + i V_y)/sqrt2, V_0 = V_z, V_{-1} = (V_x - i V_y)/sqrt2:

    G       = <f| exp(i q.r) p |i>   (p acts on the initial state),
    G_final = <f| p exp(i q.r) |i>   (p acts on the final state) = G + q F.

The gradient of R(r) Y_lm has components with orbital momentum l +- 1,

    grad_mu (R Y_lm) =  sqrt((l+1)/(2l+3)) (R' - l R/r)     <l m 1 mu | l+1 m+mu> Y_{l+1, m+mu}
                      - sqrt(l/(2l-1))    (R' + (l+1) R/r) <l m 1 mu | l-1 m+mu> Y_{l-1, m+mu},

so G_mu is a finite expansion in Y_{l, m1-m2+mu}(q_hat).  Its radial integrals
are the moments J_{l,s} of radial.py, now including s = -1.  The longitudinal
projection q_hat.G = sum_mu (-1)^mu q_hat_{-mu} G_mu, with
q_hat_nu = sqrt(4 pi/3) Y_{1 nu}(q_hat), is again an expansion in Y_{l, m1-m2}.

Radial-power form factors W_k = <f| exp(i q.r) r^k |i>, for integers k >= -1,
use the radial integrals of F with r^k in the integrand.

Kinetic form factors follow from the Schrodinger equation of each state,
-lap phi_i = (-1/n1^2 + 2/r) phi_i and -lap phi_f = (-1/(rho n2)^2 + 2/(rho r)) phi_f:

    T       = <f| exp(i q.r) p^2 |i> = -F/n1^2 + 2 W_{-1},
    T_final = <f| p^2 exp(i q.r) |i> = -F/(rho n2)^2 + (2/rho) W_{-1}.

Not provided: the traceless second-derivative tensor (it contains
arctan(q/delta) terms, outside the exact algebraic form used here), r^-2, and
third or higher derivatives.  docs/manual.md explains why.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache

from flint import acb, arb, fmpq

from .exact import Exact, Number, Precision, Radicand
from .formfactor import (
    HarmonicExpansion,
    HarmonicTerm,
    State,
    _angle,
    as_precision,
    average_product_exact,
    normalization_parts,
    validated,
)
from . import radial
from .radial import gradient_radial_integrals, radial_integrals
from .wigner import three_j

SIDES = ("initial", "final")


def clear_caches() -> None:
    """Release every cache: Laguerre coefficients, hypergeometric sequences, radial integrals,
    3j symbols and angular couplings."""
    radial.clear_caches()
    three_j.cache_clear()
    for cached in (_gaunt, _gradient_couplings, _projection):
        cached.cache_clear()


# ---------------------------------------------------------------------------
# Angular couplings

@lru_cache(maxsize=1 << 16)
def _gaunt(lk: int, mk: int, lb: int, mb: int, l: int) -> Exact:
    """(-1)^mk sqrt((2lk+1)(2lb+1)(2l+1)) (lk lb l; 0 0 0)(lk lb l; mk -mb mb-mk), exactly.

    The coefficient of j_l(q r) Y_{l, mk-mb}(q_hat) in the angular integral of
    Y*_{lb mb} exp(i q.r) Y_{lk mk} is 4 pi i^l / sqrt(4 pi) = 2 sqrt(pi) i^l times this.
    """
    r0, p0 = three_j(lk, lb, l, 0, 0, 0)
    rm, pm = three_j(lk, lb, l, mk, -mb, mb - mk)
    r = r0 * rm
    if r == 0:
        return Exact.zero()
    rad = Radicand(p0).times(pm).times_int(2 * lk + 1).times_int(2 * lb + 1).times_int(2 * l + 1)
    return Exact.term(-r if mk % 2 else r, rad)


def _clebsch_gordan(j1: int, m1: int, j2: int, m2: int, j: int, m: int) -> tuple[fmpq, Radicand]:
    """<j1 m1 j2 m2 | j m> = (-1)^(j1-j2+m) sqrt(2j+1) (j1 j2 j; m1 m2 -m), as r * sqrt(P)."""
    r, p = three_j(j1, j2, j, m1, m2, -m)
    if r == 0:
        return fmpq(0), Radicand()
    return (-r if (j1 - j2 + m) % 2 else r), Radicand(p).times_int(2 * j + 1)


@lru_cache(maxsize=1 << 14)
def _gradient_couplings(l: int, m: int, mu: int) -> tuple[tuple[int, Exact], ...]:
    """((L, c), ...) with grad_mu (R Y_lm) = sum c (D_L R) Y_{L, m+mu}, c exact.

    D_{l+1} R = R' - l R/r and D_{l-1} R = R' + (l+1) R/r.
    """
    out = []
    for big_l in (l + 1, l - 1):
        if big_l < 0:
            continue
        r, p = _clebsch_gordan(l, m, 1, mu, big_l, m + mu)
        if r == 0:
            continue
        if big_l == l + 1:
            out.append((big_l, Exact.term(r, Radicand(p).times_int(l + 1).times_int(2 * l + 3, -1))))
        else:
            out.append((big_l, Exact.term(-r, Radicand(p).times_int(l).times_int(2 * l - 1, -1))))
    return tuple(out)


@lru_cache(maxsize=1 << 16)
def _projection(mu: int, l: int, big_l: int, m: int) -> Exact:
    """(-1)^mu sqrt(4 pi/3) Y_{1,-mu} Y_{l, m+mu} -> coefficient of Y_{L m}:
    (-1)^(mu+m) sqrt((2l+1)(2L+1)) (1 l L; 0 0 0)(1 l L; -mu m+mu -m)."""
    r0, p0 = three_j(1, l, big_l, 0, 0, 0)
    r1, p1 = three_j(1, l, big_l, -mu, m + mu, -m)
    r = r0 * r1
    if r == 0:
        return Exact.zero()
    rad = Radicand(p0).times(p1).times_int(2 * l + 1).times_int(2 * big_l + 1)
    return Exact.term(-r if (mu + m) % 2 else r, rad)


# ---------------------------------------------------------------------------
# Exact coefficients

def _normalization(s1: State, s2: State, rho: fmpq) -> Exact:
    """2 sqrt(pi) N_{n1 l1} N_{n2 l2}: the radial normalization times 4 pi / sqrt(4 pi)."""
    n_rat, rad_n = normalization_parts(s1, s2, rho)
    return Exact.term(2 * n_rat, rad_n, pi2=1, rho2=-1, rho=rho)


def scalar_coefficients(s1: State, s2: State, rho: fmpq, q: fmpq, k: int = 0) -> dict[int, Exact]:
    """{l: coefficient of Y_{l, m1-m2}(q_hat)} of <f| exp(i q.r) r^k |i>; k = 0 gives F."""
    if isinstance(k, bool) or not isinstance(k, int) or k < -1:
        raise ValueError("k must be an integer >= -1")
    norm = _normalization(s1, s2, rho)
    m = s1.m - s2.m
    radial = radial_integrals(s1.n, s1.l, s2.n, s2.l, rho, q, k)
    return {l: norm.times(_gaunt(s1.l, s1.m, s2.l, s2.m, l)).scaled(value).rotated(l)
            for l, value in zip(range(abs(s1.l - s2.l), s1.l + s2.l + 1, 2), radial) if l >= abs(m)}


def gradient_coefficients(s1: State, s2: State, rho: fmpq, q: fmpq,
                          side: str = "initial") -> dict[int, dict[int, Exact]]:
    """{mu: {l: coefficient of Y_{l, m1-m2+mu}(q_hat)}} of the gradient form factor.

    side "initial": <f| exp(i q.r) p |i> = -i int phi_f* exp(i q.r) grad phi_i.
    side "final":   <f| p exp(i q.r) |i> = i int (grad phi_f*) exp(i q.r) phi_i, using
    grad_mu phi_f* = (-1)^mu sum_L c_L <l2 -m2 1 mu | L mu-m2> (D_L R2) Y*_{L, m2-mu}.
    """
    if side not in SIDES:
        raise ValueError(f"side must be one of {SIDES}")
    norm = _normalization(s1, s2, rho)
    radial = gradient_radial_integrals(s1.n, s1.l, s2.n, s2.l, rho, q, side)
    m = s1.m - s2.m
    out = {}
    for mu in (-1, 0, 1):
        collected: dict[int, list[Exact]] = {}
        if side == "initial":  # -i = i^3
            couplings, other_l, ipow, sign = _gradient_couplings(s1.l, s1.m, mu), s2.l, 3, 1
        else:
            couplings, other_l, ipow, sign = _gradient_couplings(s2.l, -s2.m, mu), s1.l, 1, -1 if mu % 2 else 1
        for big_l, coupling in couplings:
            base = norm.times(coupling).scaled(fmpq(sign))
            for l in range(max(abs(big_l - other_l), abs(m + mu)), big_l + other_l + 1):
                if (l - big_l - other_l) % 2:
                    continue
                if side == "initial":
                    angular = _gaunt(big_l, s1.m + mu, s2.l, s2.m, l)
                else:
                    angular = _gaunt(s1.l, s1.m, big_l, s2.m - mu, l)
                collected.setdefault(l, []).append(base.times(angular).scaled(radial[(big_l, l)]).rotated(l + ipow))
        out[mu] = {l: Exact.total(v) for l, v in sorted(collected.items())}
    return out


def longitudinal_coefficients(components: dict[int, dict[int, Exact]], m: int) -> dict[int, Exact]:
    """{L: coefficient of Y_{L m}(q_hat)} of q_hat.V = sum_mu (-1)^mu q_hat_{-mu} V_mu.

    V_mu = sum_l V_{mu,l} Y_{l, m+mu}, and sqrt(4 pi/3) Y_{1,-mu} Y_{l, m+mu}
    = sum_L (-1)^m sqrt((2l+1)(2L+1)) (1 l L; 0 0 0)(1 l L; -mu m+mu -m) Y_{L m}.
    """
    collected: dict[int, list[Exact]] = {}
    for mu, coeffs in components.items():
        for l, c in coeffs.items():
            for big_l in (l - 1, l + 1):
                if big_l >= abs(m):
                    collected.setdefault(big_l, []).append(c.times(_projection(mu, l, big_l, m)))
    return {big_l: Exact.total(v) for big_l, v in sorted(collected.items())}


def kinetic_coefficients(s1: State, s2: State, rho: fmpq, q: fmpq,
                         side: str = "initial") -> dict[int, Exact]:
    """{l: coefficient of Y_{l, m1-m2}(q_hat)} of <f| exp(i q.r) p^2 |i> (side "initial")
    or <f| p^2 exp(i q.r) |i> (side "final"), through the Schrodinger equation."""
    if side not in SIDES:
        raise ValueError(f"side must be one of {SIDES}")
    f = scalar_coefficients(s1, s2, rho, q, 0)
    w = scalar_coefficients(s1, s2, rho, q, -1)
    if side == "initial":
        a, b = -fmpq(1, s1.n**2), fmpq(2)
    else:
        a, b = -1 / (rho * s2.n) ** 2, 2 / rho
    return {l: Exact.total([f[l].scaled(a), w[l].scaled(b)]) for l in f}


# ---------------------------------------------------------------------------
# Results

def _expansion(m: int, coefficients: dict[int, Exact], precision: Precision) -> HarmonicExpansion:
    return HarmonicExpansion(m, tuple(HarmonicTerm(l, m, Number.from_exact(c, precision))
                                      for l, c in coefficients.items()), precision)


_ROOT_HALF = Exact.term(fmpq(1), Radicand().times_int(2, -1))


@dataclass(frozen=True)
class GradientFormFactor:
    """A vector form factor as exact harmonic expansions.

    components[mu] (mu = -1, 0, 1) is the spherical component V_mu, an expansion
    in Y_{l, m+mu}(q_hat) with m = m1 - m2; longitudinal is q_hat.V, an expansion
    in Y_{l m}(q_hat).  Units: hbar/a1.
    """

    side: str
    m: int
    components: dict[int, HarmonicExpansion]
    longitudinal: HarmonicExpansion
    precision: Precision

    def _precision(self, digits: int | None) -> Precision:
        return self.precision if digits is None else Precision(digits, self.precision.abs_floor)

    def evaluate(self, theta, phi=0, digits: int | None = None) -> dict[str, Number]:
        """Cartesian components {"x", "y", "z"} at the direction (theta, phi), with rigorous bounds.

        Angles are given as for HarmonicExpansion.evaluate.  A Cartesian component
        that vanishes at this direction only through cancellation between the
        mu = +1 and mu = -1 parts (for example V_y at phi = 0 for m = 0) cannot be
        proven zero numerically: it escalates to the precision cap and reports a
        tiny bound with target_met = False.  Use the spherical components, the
        longitudinal projection or aligned() for exact zeros, or set abs_floor.
        """
        precision = self._precision(digits)
        theta_at, phi_at = _angle(theta), _angle(phi)
        plus, zero, minus = self.components[1], self.components[0], self.components[-1]

        def x() -> acb:
            return (minus.ball(theta_at, phi_at) - plus.ball(theta_at, phi_at)) * arb(fmpq(1, 2)).sqrt()

        def y() -> acb:
            return (minus.ball(theta_at, phi_at) + plus.ball(theta_at, phi_at)) * acb(0, arb(fmpq(1, 2)).sqrt())

        return {"x": Number.from_evaluator(x, precision),
                "y": Number.from_evaluator(y, precision),
                "z": zero.evaluate(theta, phi, digits)}

    def aligned(self, digits: int | None = None) -> dict[str, Number]:
        """Cartesian components for q along the quantization axis (theta_q = 0), exactly."""
        precision = self._precision(digits)
        plus, minus = self.components[1].aligned_exact(), self.components[-1].aligned_exact()
        x = Exact.total([minus, plus.scaled(fmpq(-1))]).times(_ROOT_HALF)
        y = Exact.total([minus, plus]).times(Exact.term(fmpq(1), Radicand().times_int(2, -1), ipow=1))
        return {"x": Number.from_exact(x, precision),
                "y": Number.from_exact(y, precision),
                "z": self.components[0].aligned(digits)}

    def direction_average_product(self, other: "GradientFormFactor", digits: int | None = None) -> Number:
        """(1/4 pi) integral conj(V).W dOmega_q = sum_mu (1/4 pi) integral conj(V_mu) W_mu, exactly."""
        total = Exact.total([average_product_exact(self.components[mu], other.components[mu])
                             for mu in (-1, 0, 1)])
        return Number.from_exact(total, self._precision(digits))

    def direction_average_norm_squared(self, digits: int | None = None) -> Number:
        """(1/4 pi) integral |V|^2 dOmega_q, exactly, with a rigorous bound."""
        return self.direction_average_product(self, digits)


def _gradient_result(s1, s2, rho, q, side, precision) -> GradientFormFactor:
    m = s1.m - s2.m
    coefficients = gradient_coefficients(s1, s2, rho, q, side)
    components = {mu: _expansion(m + mu, c, precision) for mu, c in coefficients.items()}
    longitudinal = _expansion(m, longitudinal_coefficients(coefficients, m), precision)
    return GradientFormFactor(side, m, components, longitudinal, precision)


def gradient_form_factor(initial, final, rho, q, side: str = "initial", digits: int = 10,
                         abs_floor="0") -> GradientFormFactor:
    """<f| exp(i q.r) p |i> (side "initial") or <f| p exp(i q.r) |i> (side "final"), in hbar/a1.

    initial, final: (n, l, m) tuples or State objects; rho = a2/a1 > 0 and q >= 0
    are exact inputs (prefer strings such as "1.31"), as for compute().
    """
    s1, s2, rho, q = validated(initial, final, rho, q)
    if side not in SIDES:
        raise ValueError(f"side must be one of {SIDES}")
    return _gradient_result(s1, s2, rho, q, side, as_precision(digits, abs_floor))


def radial_power_form_factor(initial, final, rho, q, k: int, digits: int = 10,
                             abs_floor="0") -> HarmonicExpansion:
    """<f| exp(i q.r) r^k |i> for an integer k >= -1, in units a1^k; k = 0 gives F."""
    s1, s2, rho, q = validated(initial, final, rho, q)
    return _expansion(s1.m - s2.m, scalar_coefficients(s1, s2, rho, q, k), as_precision(digits, abs_floor))


def kinetic_form_factor(initial, final, rho, q, side: str = "initial", digits: int = 10,
                        abs_floor="0") -> HarmonicExpansion:
    """<f| exp(i q.r) p^2 |i> (side "initial") or <f| p^2 exp(i q.r) |i> (side "final"), in (hbar/a1)^2."""
    s1, s2, rho, q = validated(initial, final, rho, q)
    return _expansion(s1.m - s2.m, kinetic_coefficients(s1, s2, rho, q, side), as_precision(digits, abs_floor))
