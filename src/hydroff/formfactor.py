"""Hydrogenic discrete-to-discrete form factor, Eq. (1) of the paper on hydroff:

F = int d^3r  phi*_{n2 l2 m2}(r; a2) exp(i q.r) phi_{n1 l1 m1}(r; a1),

in units of the initial Bohr radius a1, with rho = a2/a1 and dimensionless
q = |Q| a1 / hbar.  Spherical harmonics follow the Condon-Shortley convention
and radial functions are the standard hydrogenic ones, positive near the origin.
The formulas are derived in the paper, Section 2 and Appendix A.

Structure (m = m1 - m2):

F(q_hat) = sum_l C_l Y_{l m}(theta_q, phi_q),   C_l = N B_l' I_l,
F_aligned = F(theta_q = 0) = N sum_l A_l I_l       (zero unless m1 == m2),

with N and I_l as in Section 2.1 of the paper, I the product of the two 3j symbols there,
A_l = i^l (-1)^m1 (2l+1)/(4 pi) sqrt((2l1+1)(2l2+1)) I        (the terms of the paper's F_aligned),
B_l' = i^l (-1)^m1 sqrt((2l1+1)(2l2+1)(2l+1)/(4 pi)) I        (the paper's b_l).
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from decimal import Decimal
from fractions import Fraction
from typing import TYPE_CHECKING, Iterable

from flint import acb, arb, fmpq

from .exact import Exact, Number, Precision, Radicand, exact_text
from .radial import radial_integrals
from .wigner import three_j

if TYPE_CHECKING:
    from .operators import GradientFormFactor

# The form factor: q along the quantization axis, and the expansion for a general direction.
FORM_FACTOR_TARGETS = (
    "form_factor_aligned",
    "form_factor_general",
)

# Operator form factors (operators.py); computed only when requested.
OPERATOR_TARGETS = (
    "gradient",        # <f| exp(i q.r) p |i>
    "gradient_final",  # <f| p exp(i q.r) |i>
    "kinetic",         # <f| exp(i q.r) p^2 |i>
    "kinetic_final",   # <f| p^2 exp(i q.r) |i>
)

# Intermediate quantities of the evaluation, for checks or for building other quantities.
INTERMEDIATE_TARGETS = (
    "normalization",
    "angular_aligned",
    "radial_integral",
    "wigner_product",
    "angular_general",
)

# What compute() and configuration files return when no targets are given: F with q along the
# quantization axis.
DEFAULT_TARGETS = ("form_factor_aligned",)

# The targets that exact_pieces() evaluates, and every target name compute() accepts.
_PIECE_TARGETS = FORM_FACTOR_TARGETS + INTERMEDIATE_TARGETS
_ALL_TARGETS = FORM_FACTOR_TARGETS + OPERATOR_TARGETS + INTERMEDIATE_TARGETS


# ---------------------------------------------------------------------------
# Inputs

def to_rational(x) -> fmpq:
    """Exact rational from int, str ('1.31', '131/100', '1e-3'), Fraction, Decimal, fmpq or float.

    A float is taken at its exact binary value: 1.31 becomes
    1.310000000000000053290705182..., not 131/100.  Pass strings to keep decimals exact.
    """
    if isinstance(x, fmpq):
        return x
    if isinstance(x, bool):
        raise TypeError("expected a number, got bool")
    if isinstance(x, str):
        f = Fraction(x.strip())
    elif isinstance(x, (int, Fraction, Decimal, float)):
        f = Fraction(x)
    else:
        raise TypeError(f"cannot convert {type(x).__name__} to an exact rational")
    return fmpq(f.numerator, f.denominator)


@dataclass(frozen=True)
class State:
    """Hydrogenic state |n l m>."""

    n: int
    l: int
    m: int

    def __post_init__(self):
        for name in ("n", "l", "m"):
            if not isinstance(getattr(self, name), int) or isinstance(getattr(self, name), bool):
                raise TypeError(f"quantum number {name} must be an int")
        if self.n < 1 or not 0 <= self.l < self.n or abs(self.m) > self.l:
            raise ValueError(f"invalid quantum numbers (n, l, m) = ({self.n}, {self.l}, {self.m})")

    @classmethod
    def of(cls, s) -> "State":
        return s if isinstance(s, State) else cls(*s)


def as_precision(digits: int = 10, abs_floor="0") -> Precision:
    if digits < 1:
        raise ValueError("digits must be positive")
    floor = Fraction(abs_floor) if not isinstance(abs_floor, float) else Fraction(str(abs_floor))
    if floor < 0:
        raise ValueError("abs_floor must be nonnegative")
    return Precision(digits=digits, abs_floor=floor)


# ---------------------------------------------------------------------------
# Exact pieces

@dataclass(frozen=True)
class ExactPieces:
    """Quantities of the form-factor chain as exact algebraic values.

    Only the pieces needed for the requested targets are computed; the others
    are None.  With the default targets everything is present.
    """

    ls: tuple[int, ...]
    m: int
    normalization: Exact | None
    radial_integral: dict[int, Exact] | None
    wigner_product: dict[int, Exact] | None
    angular_aligned: dict[int, Exact] | None
    angular_general: dict[int, Exact] | None
    general_coefficients: dict[int, Exact] | None
    form_factor_aligned: Exact | None


def validated(initial, final, rho, q) -> tuple[State, State, fmpq, fmpq]:
    s1, s2 = State.of(initial), State.of(final)
    rho, q = to_rational(rho), to_rational(q)
    if rho <= 0:
        raise ValueError("rho must be positive")
    if q < 0:
        raise ValueError("q must be nonnegative")
    return s1, s2, rho, q


def normalization_parts(s1: State, s2: State, rho: fmpq) -> tuple[fmpq, Radicand]:
    """(n_rat, P) with N_{n1 l1} N_{n2 l2} = n_rat * sqrt(P) * rho^(-1/2); the paper's N (Section 2.1) is 4 pi times this."""
    n1, l1, n2, l2 = s1.n, s1.l, s2.n, s2.l
    n_rat = fmpq(2 ** (2 + l1 + l2)) / (rho ** (1 + l2) * fmpq(n1) ** (2 + l1) * fmpq(n2) ** (2 + l2))
    rad_n = Radicand().times_factorial(n1 - l1 - 1).times_factorial(n2 - l2 - 1)
    rad_n.times_factorial(n1 + l1, -1).times_factorial(n2 + l2, -1)
    return n_rat, rad_n


def exact_pieces(initial, final, rho, q, targets: Iterable[str] = _PIECE_TARGETS) -> ExactPieces:
    s1, s2, rho, q = validated(initial, final, rho, q)
    targets = set(targets)
    n1, l1, m1 = s1.n, s1.l, s1.m
    n2, l2, m2 = s2.n, s2.l, s2.m
    m = m1 - m2
    sign = -1 if m1 % 2 else 1
    ls = tuple(range(abs(l1 - l2), l1 + l2 + 1, 2))

    aligned = "form_factor_aligned" in targets
    aligned_nonzero = aligned and m == 0  # q along z forces m1 = m2
    general = "form_factor_general" in targets
    need_norm = aligned_nonzero or general or "normalization" in targets
    need_radial = aligned_nonzero or general or "radial_integral" in targets
    need_angular = aligned_nonzero or general or targets & {"wigner_product", "angular_aligned", "angular_general"}

    # N = 4 pi * n_rat * sqrt(rad_n) * rho^(-1/2), the paper's N (Section 2.1)
    n_rat, rad_n = normalization_parts(s1, s2, rho)
    normalization = Exact.term(4 * n_rat, Radicand(rad_n), pi2=2, rho2=-1, rho=rho) if need_norm else None

    radial = dict(zip(ls, radial_integrals(n1, l1, n2, l2, rho, q))) if need_radial else None

    wigner, ang_aligned, ang_general, coeff_general, aligned_terms = {}, {}, {}, {}, []
    for l in ls if need_angular else ():
        r0, p0 = three_j(l1, l2, l, 0, 0, 0)
        rm, pm = three_j(l1, l2, l, m1, -m2, m2 - m1)
        r_i = r0 * rm
        rad_i = Radicand(p0).times(pm)
        wigner[l] = Exact.term(r_i, Radicand(rad_i))

        rad_a = Radicand(rad_i).times_int(2 * l1 + 1).times_int(2 * l2 + 1)
        if m == 0:
            ang_aligned[l] = Exact.term(sign * fmpq(2 * l + 1, 4) * r_i, Radicand(rad_a), ipow=l, pi2=-2)
            if aligned_nonzero:
                aligned_terms.append(Exact.term(sign * (2 * l + 1) * n_rat * r_i * radial[l],
                                                Radicand(rad_a).times(rad_n), ipow=l, rho2=-1, rho=rho))
        else:
            ang_aligned[l] = Exact.zero()

        if l >= abs(m):
            rad_b = Radicand(rad_a).times_int(2 * l + 1)
            ang_general[l] = Exact.term(sign * r_i / 2, Radicand(rad_b), ipow=l, pi2=-1)
            if general:
                coeff_general[l] = Exact.term(2 * sign * n_rat * r_i * radial[l],
                                              Radicand(rad_b).times(rad_n), ipow=l, pi2=1, rho2=-1, rho=rho)

    return ExactPieces(
        ls=ls,
        m=m,
        normalization=normalization,
        radial_integral={l: Exact.term(v, Radicand()) for l, v in radial.items()} if radial is not None else None,
        wigner_product=wigner if need_angular else None,
        angular_aligned=ang_aligned if need_angular else None,
        angular_general=ang_general if need_angular else None,
        general_coefficients=coeff_general if general else None,
        form_factor_aligned=Exact.total(aligned_terms) if aligned else None,
    )


# ---------------------------------------------------------------------------
# Results

_PI_MULTIPLE = re.compile(r"^(?P<num>[+-]?(?:\d+(?:\.\d*)?|\.\d+)?(?:e[+-]?\d+)?)\*?pi(?:/(?P<den>\d+))?$")


def _angle(x):
    """A function returning the angle as an arb at the current working precision.

    Accepts exact numbers (as for rho and q), multiples of pi written as strings
    ("pi/3", "2*pi/3", "-0.5pi"), or an arb, which is used as given.
    """
    if isinstance(x, arb):
        return lambda: x
    if isinstance(x, str):
        match = _PI_MULTIPLE.match(x.strip().lower().replace(" ", ""))
        if match:
            num = match["num"] if match["num"] not in ("", "+", "-") else match["num"] + "1"
            coeff = to_rational(Fraction(num) / Fraction(match["den"] or 1))
            return lambda: arb.pi() * arb(coeff)
    value = to_rational(x)
    return lambda: arb(value)


@dataclass(frozen=True)
class HarmonicTerm:
    """coefficient * Y_{l m}(theta_q, phi_q), Condon-Shortley convention."""

    l: int
    m: int
    coefficient: Number


@dataclass(frozen=True)
class HarmonicExpansion:
    """F(theta_q, phi_q) = sum over terms of coefficient * Y_{l m}(theta_q, phi_q)."""

    m: int
    terms: tuple[HarmonicTerm, ...]
    precision: Precision

    def _precision(self, digits: int | None) -> Precision:
        return self.precision if digits is None else Precision(digits, self.precision.abs_floor)

    def ball(self, theta_at, phi_at) -> acb:
        """Enclosure at the current working precision; theta_at() and phi_at() return arb angles."""
        th, ph = theta_at(), phi_at()
        total = acb(0)
        for t in self.terms:
            if not t.coefficient.exact_zero:
                total += t.coefficient.exact.ball() * acb.spherical_y(t.l, t.m, th, ph)
        return total

    def evaluate(self, theta, phi=0, digits: int | None = None) -> Number:
        """Value at the direction (theta, phi) in radians, with a rigorous bound.

        Angles may be exact numbers ("0.7", "7/10"), multiples of pi as strings
        ("pi/3", "2*pi/3"), floats (taken at their binary value), or flint arb
        balls, which are used as given: their own width then limits the accuracy.
        """
        if all(t.coefficient.exact_zero for t in self.terms):
            return Number.from_exact(Exact.zero(), self.precision)
        theta_at, phi_at = _angle(theta), _angle(phi)
        return Number.from_evaluator(lambda: self.ball(theta_at, phi_at), self._precision(digits))

    def aligned_exact(self) -> Exact:
        """The value for q along the quantization axis (theta_q = 0), exactly.

        Y_lm(theta = 0) = delta_{m0} sqrt((2l+1)/(4 pi)).
        """
        if self.m != 0:
            return Exact.zero()
        return Exact.total([t.coefficient.exact.times(
            Exact.term(fmpq(1, 2), Radicand().times_int(2 * t.l + 1), pi2=-1)) for t in self.terms])

    def aligned(self, digits: int | None = None) -> Number:
        """The value for q along the quantization axis (theta_q = 0), with a rigorous bound."""
        return Number.from_exact(self.aligned_exact(), self._precision(digits))

    def direction_average_product(self, other: "HarmonicExpansion", digits: int | None = None) -> Number:
        """(1/4 pi) integral conj(self) other dOmega_q = (1/4 pi) sum_l conj(C_l) D_l, exactly.

        Its ``exact`` attribute can be summed over final states with Exact.total.
        """
        return Number.from_exact(average_product_exact(self, other), self._precision(digits))

    def direction_average_abs_squared(self, digits: int | None = None) -> Number:
        """(1/4 pi) integral |F|^2 dOmega_q = (1/4 pi) sum_l |C_l|^2, exactly, with a rigorous bound.

        Its ``exact`` attribute can be summed over final states with Exact.total
        (all such values share the same irrational factors).
        """
        return self.direction_average_product(self, digits)


_INV_4PI = Exact.term(fmpq(1, 4), Radicand(), pi2=-2)


def average_product_exact(a: HarmonicExpansion, b: HarmonicExpansion) -> Exact:
    """(1/4 pi) integral conj(a) b dOmega = (1/4 pi) sum_l conj(a_l) b_l (orthonormal Y_lm)."""
    if a.m != b.m:
        return Exact.zero()
    mine, theirs = _by_l(a), _by_l(b)
    products = [c.conjugate().times(theirs[l]) for l, c in mine.items() if l in theirs]
    return Exact.total(products).times(_INV_4PI)


def _by_l(expansion: HarmonicExpansion) -> dict[int, Exact]:
    """Exact coefficient of each Y_{l m}, adding terms that repeat an l."""
    collected: dict[int, list[Exact]] = {}
    for t in expansion.terms:
        collected.setdefault(t.l, []).append(t.coefficient.exact)
    return {l: Exact.total(v) for l, v in collected.items()}


@dataclass(frozen=True)
class FormFactorResult:
    initial: State
    final: State
    rho: fmpq
    q: fmpq
    precision: Precision
    ls: tuple[int, ...]
    m: int
    form_factor_aligned: Number | None = None
    form_factor_general: HarmonicExpansion | None = None
    normalization: Number | None = None
    angular_aligned: dict[int, Number] | None = None
    radial_integral: dict[int, Number] | None = None
    wigner_product: dict[int, Number] | None = None
    angular_general: dict[int, HarmonicTerm] | None = None
    gradient: GradientFormFactor | None = None
    gradient_final: GradientFormFactor | None = None
    kinetic: HarmonicExpansion | None = None
    kinetic_final: HarmonicExpansion | None = None
    radial_power: dict[int, HarmonicExpansion] | None = None
    exact: ExactPieces | None = field(default=None, repr=False)

    def to_dict(self, include_exact: bool = False) -> dict:
        out = {
            "initial": {"n": self.initial.n, "l": self.initial.l, "m": self.initial.m},
            "final": {"n": self.final.n, "l": self.final.l, "m": self.final.m},
            "rho": str(self.rho),
            "q": str(self.q),
            "digits": self.precision.digits,
            "abs_floor": exact_text(self.precision.abs_floor),
            "l_values": list(self.ls),
            "harmonic_m": self.m,
        }
        if self.form_factor_aligned is not None:
            out["form_factor_aligned"] = self.form_factor_aligned.to_dict(include_exact)
        if self.form_factor_general is not None:
            out["form_factor_general"] = _expansion_dict(self.form_factor_general, include_exact)
        if self.normalization is not None:
            out["normalization"] = self.normalization.to_dict(include_exact)
        for name in ("angular_aligned", "radial_integral", "wigner_product"):
            values = getattr(self, name)
            if values is not None:
                out[name] = [{"l": l, "value": v.to_dict(include_exact)} for l, v in values.items()]
        if self.angular_general is not None:
            out["angular_general"] = [
                {"l": t.l, "m": t.m, "coefficient": t.coefficient.to_dict(include_exact)}
                for t in self.angular_general.values()]
        for name in ("gradient", "gradient_final"):
            value = getattr(self, name)
            if value is not None:
                out[name] = {
                    "components": [{"mu": mu, "terms": _expansion_dict(value.components[mu], include_exact)}
                                   for mu in (-1, 0, 1)],
                    "longitudinal": _expansion_dict(value.longitudinal, include_exact),
                }
        for name in ("kinetic", "kinetic_final"):
            if getattr(self, name) is not None:
                out[name] = _expansion_dict(getattr(self, name), include_exact)
        if self.radial_power is not None:
            out["radial_power"] = [{"k": k, "terms": _expansion_dict(e, include_exact)}
                                   for k, e in self.radial_power.items()]
        return out


def _expansion_dict(expansion: HarmonicExpansion, include_exact: bool) -> list[dict]:
    return [{"l": t.l, "m": t.m, "coefficient": t.coefficient.to_dict(include_exact)}
            for t in expansion.terms]


def compute(initial, final, rho, q, targets: Iterable[str] = DEFAULT_TARGETS, digits: int = 10,
            abs_floor="0", radial_powers: Iterable[int] = ()) -> FormFactorResult:
    """Compute the requested targets for one transition.

    initial, final: (n, l, m) tuples or State objects.
    rho = a2/a1 > 0 and q >= 0: exact inputs; prefer strings such as "1.31".
    targets: names from FORM_FACTOR_TARGETS, OPERATOR_TARGETS and INTERMEDIATE_TARGETS. The
        default, DEFAULT_TARGETS, is the aligned form factor only.
    digits, abs_floor: accuracy target, absolute error <= max(10**-digits |value|, abs_floor).
    radial_powers: integers k >= -1; adds <f| exp(i q.r) r^k |i> for each.
    """
    from . import operators

    targets = tuple(targets)
    unknown = set(targets) - set(_ALL_TARGETS)
    if unknown:
        raise ValueError(f"unknown targets {sorted(unknown)}; choose from {_ALL_TARGETS}")
    precision = as_precision(digits, abs_floor)
    pieces = exact_pieces(initial, final, rho, q, [t for t in targets if t in _PIECE_TARGETS])
    s1, s2, rho_exact, q_exact = validated(initial, final, rho, q)
    num = lambda e: Number.from_exact(e, precision)  # noqa: E731

    kwargs = {}
    if "form_factor_aligned" in targets:
        kwargs["form_factor_aligned"] = num(pieces.form_factor_aligned)
    if "form_factor_general" in targets:
        kwargs["form_factor_general"] = HarmonicExpansion(pieces.m, tuple(
            HarmonicTerm(l, pieces.m, num(c)) for l, c in pieces.general_coefficients.items()), precision)
    if "normalization" in targets:
        kwargs["normalization"] = num(pieces.normalization)
    for name in ("angular_aligned", "radial_integral", "wigner_product"):
        if name in targets:
            kwargs[name] = {l: num(v) for l, v in getattr(pieces, name).items()}
    if "angular_general" in targets:
        kwargs["angular_general"] = {l: HarmonicTerm(l, pieces.m, num(v))
                                     for l, v in pieces.angular_general.items()}
    for name, side in (("gradient", "initial"), ("gradient_final", "final")):
        if name in targets:
            kwargs[name] = operators._gradient_result(s1, s2, rho_exact, q_exact, side, precision)
    for name, side in (("kinetic", "initial"), ("kinetic_final", "final")):
        if name in targets:
            kwargs[name] = operators._expansion(
                pieces.m, operators.kinetic_coefficients(s1, s2, rho_exact, q_exact, side), precision)
    radial_powers = tuple(radial_powers)
    if radial_powers:
        kwargs["radial_power"] = {k: operators._expansion(
            pieces.m, operators.scalar_coefficients(s1, s2, rho_exact, q_exact, k), precision)
            for k in radial_powers}
    return FormFactorResult(s1, s2, rho_exact, q_exact, precision, pieces.ls,
                            pieces.m, exact=pieces, **kwargs)


def form_factor(n1: int, l1: int, m1: int, n2: int, l2: int, m2: int, rho, q,
                digits: int = 10, abs_floor="0") -> Number:
    """Aligned form factor (q along the quantization axis), F_aligned of the paper (Section 2.1)."""
    return compute((n1, l1, m1), (n2, l2, m2), rho, q, ("form_factor_aligned",),
                   digits, abs_floor).form_factor_aligned
