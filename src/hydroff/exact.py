"""Exact algebraic values and their rigorous decimal enclosures.

Every quantity produced by this package has the form

    i**ipow * pi**(pi2/2) * rho**(rho2/2) * sum_d c_d * sqrt(d)

with rational c_d and distinct squarefree positive integers d.  The sum is
built with exact rational arithmetic, so the only numerical step is the final
evaluation of a few square roots, pi and sqrt(rho), which is done with Arb
ball arithmetic.  Square roots of distinct squarefree integers are linearly
independent over the rationals, so a value is exactly zero if and only if it
has no terms.
"""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
from decimal import ROUND_CEILING, Decimal, localcontext
from fractions import Fraction
from functools import lru_cache
import math

from flint import acb, arb, ctx, fmpq


# ---------------------------------------------------------------------------
# Prime-exponent bookkeeping for radicands built from factorials

@lru_cache(maxsize=None)
def _primes_upto(n: int) -> tuple[int, ...]:
    if n < 2:
        return ()
    sieve = bytearray([1]) * (n + 1)
    sieve[0:2] = b"\x00\x00"
    for p in range(2, math.isqrt(n) + 1):
        if sieve[p]:
            sieve[p * p :: p] = bytearray(len(sieve[p * p :: p]))
    return tuple(i for i, flag in enumerate(sieve) if flag)


@lru_cache(maxsize=None)
def factorial_exponents(n: int) -> tuple[tuple[int, int], ...]:
    """Prime factorization of n! by Legendre's formula."""
    out = []
    for p in _primes_upto(n):
        e, pk = 0, p
        while pk <= n:
            e += n // pk
            pk *= p
        out.append((p, e))
    return tuple(out)


def integer_exponents(k: int) -> Counter:
    """Prime factorization of a small positive integer by trial division."""
    if k < 1:
        raise ValueError("expected a positive integer")
    out: Counter = Counter()
    p = 2
    while p * p <= k:
        while k % p == 0:
            out[p] += 1
            k //= p
        p += 1
    if k > 1:
        out[k] += 1
    return out


class Radicand(Counter):
    """A positive rational stored as prime exponents (exponents may be negative)."""

    def times_factorial(self, n: int, power: int = 1) -> "Radicand":
        for p, e in factorial_exponents(n):
            self[p] += power * e
        return self

    def times_int(self, k: int, power: int = 1) -> "Radicand":
        for p, e in integer_exponents(k).items():
            self[p] += power * e
        return self

    def times(self, other: "Radicand") -> "Radicand":
        for p, e in other.items():
            self[p] += e
        return self

    def sqrt_split(self) -> tuple[fmpq, int]:
        """Return (r, d) with sqrt(self) = r * sqrt(d), r rational, d squarefree."""
        num = den = d = 1
        for p, e in self.items():
            if e == 0:
                continue
            half, odd = divmod(e, 2)  # floor division also for negative e
            if half > 0:
                num *= p**half
            elif half < 0:
                den *= p ** (-half)
            if odd:
                d *= p
        return fmpq(num, den), d


# ---------------------------------------------------------------------------
# Exact values

_UNIT_PARTS = {0: (1, 0), 1: (0, 1), 2: (-1, 0), 3: (0, -1)}


@dataclass(frozen=True)
class Exact:
    """i**ipow * pi**(pi2/2) * rho**(rho2/2) * sum(c * sqrt(d) for d, c in terms)."""

    terms: tuple[tuple[int, fmpq], ...]
    ipow: int = 0
    pi2: int = 0
    rho2: int = 0
    rho: fmpq = fmpq(1)

    @property
    def is_zero(self) -> bool:
        return not self.terms

    @classmethod
    def zero(cls) -> "Exact":
        return cls(())

    @classmethod
    def term(cls, coeff: fmpq, radicand: Radicand, ipow: int = 0, pi2: int = 0,
             rho2: int = 0, rho: fmpq = fmpq(1)) -> "Exact":
        if coeff == 0:
            return cls.zero()
        r, d = radicand.sqrt_split()
        return cls(((d, coeff * r),), ipow % 4, pi2, rho2, rho)

    @classmethod
    def total(cls, values: list["Exact"]) -> "Exact":
        """Exact sum of values sharing pi2 and the parities of ipow and rho2.

        rho2 may differ by even numbers (rho^(1/2) = rho * rho^(-1/2)); the rho of a
        value with rho2 = 0 plays no role.
        """
        values = [v for v in values if not v.is_zero]
        if not values:
            return cls.zero()
        if len(values) == 1:
            return values[0]
        ref = values[0]
        rho = next((v.rho for v in values if v.rho2), ref.rho)
        key = (ref.pi2, ref.rho2 % 2, ref.ipow % 2)
        acc: dict[int, fmpq] = {}
        for v in values:
            if (v.pi2, v.rho2 % 2, v.ipow % 2) != key or (v.rho2 and v.rho is not rho and v.rho != rho):
                raise ValueError("cannot add exact values with different irrational factors")
            negate = v.ipow != ref.ipow  # i**2 = -1
            factor = rho ** ((v.rho2 - ref.rho2) // 2) if v.rho2 != ref.rho2 else None
            for d, c in v.terms:
                if factor is not None:
                    c = c * factor
                if negate:
                    c = -c
                acc[d] = acc[d] + c if d in acc else c
        terms = tuple(sorted((d, c) for d, c in acc.items() if c != 0))
        return cls(terms, ref.ipow, ref.pi2, ref.rho2, rho) if terms else cls.zero()

    def scaled(self, factor: fmpq) -> "Exact":
        if factor == 0 or self.is_zero:
            return Exact.zero()
        return Exact(tuple((d, c * factor) for d, c in self.terms),
                     self.ipow, self.pi2, self.rho2, self.rho)

    def rotated(self, k: int) -> "Exact":
        """i**k * self."""
        return Exact(self.terms, (self.ipow + k) % 4, self.pi2, self.rho2, self.rho) if self.terms else self

    def conjugate(self) -> "Exact":
        return Exact(self.terms, (-self.ipow) % 4, self.pi2, self.rho2, self.rho) if self.terms else self

    def times(self, other: "Exact") -> "Exact":
        """Exact product: sqrt(d1) sqrt(d2) = g sqrt(d1 d2 / g^2) with g = gcd(d1, d2)."""
        if self.is_zero or other.is_zero:
            return Exact.zero()
        if self.rho2 and other.rho2 and self.rho != other.rho:
            raise ValueError("cannot multiply exact values with different rho")
        rho = other.rho if other.rho2 and not self.rho2 else self.rho  # the rho of a factor with rho2 = 0 is inert
        acc: dict[int, fmpq] = {}
        for d1, c1 in self.terms:
            for d2, c2 in other.terms:
                g = math.gcd(d1, d2)
                d = (d1 // g) * (d2 // g)
                acc[d] = acc.get(d, fmpq(0)) + c1 * c2 * g
        # rho^(rho2/2) = rho^half * rho^(rest/2): fold the rational part, keep rest in {-1, 0, 1}
        # with the sign of rho2, so products of like values share one representation.
        rho2 = self.rho2 + other.rho2
        half = (abs(rho2) // 2) * (1 if rho2 > 0 else -1)
        fold = rho ** half
        terms = tuple(sorted((d, c * fold) for d, c in acc.items() if c != 0))
        if not terms:
            return Exact.zero()
        return Exact(terms, (self.ipow + other.ipow) % 4, self.pi2 + other.pi2, rho2 - 2 * half, rho)

    def abs_squared(self) -> "Exact":
        """|self|^2, exactly."""
        return self.conjugate().times(self)

    def ball(self) -> acb:
        """Arb enclosure at the current working precision (flint.ctx.prec)."""
        if self.is_zero:
            return acb(0)
        s = arb(0)
        for d, c in self.terms:
            s += arb(c) * arb(d).sqrt()
        if self.pi2:
            s *= arb.pi().sqrt() ** self.pi2
        if self.rho2:
            s *= arb(self.rho).sqrt() ** self.rho2
        re, im = _UNIT_PARTS[self.ipow]
        return acb(s * re, s * im)

    def to_dict(self) -> dict:
        return {
            "i_power": self.ipow,
            "pi_half_power": self.pi2,
            "rho_half_power": self.rho2,
            "rho": str(self.rho),
            "terms": [{"sqrt": d, "coefficient": str(c)} for d, c in self.terms],
        }


# ---------------------------------------------------------------------------
# Rigorous decimal output

def _arb_to_fraction(x: arb) -> Fraction:
    """Exact value of an exact arb (radius zero), e.g. a midpoint or an upper bound."""
    m, e = x.man_exp()
    m, e = int(m), int(e)
    return Fraction(m) * (Fraction(2) ** e)


def _mid(x: arb) -> Fraction:
    return _arb_to_fraction(x.mid())


def _rad(x: arb) -> Fraction:
    return _arb_to_fraction(x.rad())


def _decimal_string(value: Fraction, sig: int) -> tuple[str, Fraction]:
    """Round value to sig significant digits; return the string and |string - value|."""
    if value == 0:
        return "0", Fraction(0)
    with localcontext() as dctx:
        dctx.prec = sig
        dec = Decimal(value.numerator) / Decimal(value.denominator)
    return _format_decimal(dec), abs(Fraction(dec) - value)


def _format_decimal(dec: Decimal) -> str:
    s = format(dec, "e")
    mant, exp = s.split("e")
    return f"{mant}e{int(exp)}"


def exact_text(value: Fraction) -> str:
    """An exact decimal string when one exists (e.g. '1.23456789e-50'), else 'p/q'."""
    den, k2, k5 = value.denominator, 0, 0
    while den % 2 == 0:
        den, k2 = den // 2, k2 + 1
    while den % 5 == 0:
        den, k5 = den // 5, k5 + 1
    if den != 1:
        return f"{value.numerator}/{value.denominator}"
    k = max(k2, k5)
    dec = Decimal(value.numerator * (10**k // value.denominator)).scaleb(-k).normalize()
    return _format_decimal(dec)


def format_bound(bound: Fraction) -> str:
    """An upper bound, rounded up to two significant digits."""
    if bound == 0:
        return "0"
    with localcontext() as dctx:
        dctx.prec = 2
        dctx.rounding = ROUND_CEILING
        dec = Decimal(bound.numerator) / Decimal(bound.denominator)
    return _format_decimal(dec)


@dataclass(frozen=True)
class Precision:
    """Accuracy request: absolute error <= max(10**-digits * |F|, abs_floor).

    abs_floor = 0 (the default) asks for purely relative accuracy.  Exact values
    always reach it: they are either proven zero or bounded away from zero.
    max_bits caps the working precision (default: at least 65536 bits, about
    19,700 digits, and 32 times the starting precision); it matters only for a
    value evaluated at an angle where it vanishes without Arb being able to prove it.
    """

    digits: int = 10
    abs_floor: Fraction = Fraction(0)
    max_bits: int | None = None

    def tolerance(self, magnitude_lower: Fraction) -> Fraction:
        return max(Fraction(1, 10**self.digits) * magnitude_lower, self.abs_floor)

    def start_bits(self) -> int:
        return int(self.digits * 3.33) + 40

    def bit_cap(self) -> int:
        return self.max_bits if self.max_bits is not None else max(1 << 16, 32 * self.start_bits())


@dataclass(frozen=True)
class Number:
    """A computed scalar: printed value, error bound for that printed value, and status.

    ``error_bound`` bounds |printed value - true value| (complex modulus) for the
    mathematical quantity as implemented.  It is rigorous when ``rigorous`` is
    true: the bound then follows from exact rational arithmetic and Arb ball
    arithmetic.  ``ball`` keeps the full-precision enclosure for further use.
    """

    real: str
    imag: str
    error_bound: str
    target_met: bool
    rigorous: bool
    exact_zero: bool
    prec_bits: int
    ball: acb
    exact: Exact | None = None

    def __str__(self) -> str:
        if self.exact_zero:
            return "0 (exact)"
        if self.imag == "0":
            body = self.real
        elif self.real == "0":
            body = f"{self.imag}j"
        else:
            sign = "" if self.imag.startswith("-") else "+"
            body = f"{self.real}{sign}{self.imag}j"
        return f"{body} (|error| <= {self.error_bound})"

    def __complex__(self) -> complex:
        """Machine-precision value, for convenience only; use abs_squared() or the exact value for sums."""
        return complex(float(self.real), float(self.imag))

    def abs_squared(self, digits: int = 10, abs_floor="0") -> "Number":
        """|value|^2 with its own rigorous bound (exactly, when the exact value is known)."""
        precision = Precision(digits, Fraction(abs_floor))
        if self.exact is not None:
            return Number.from_exact(self.exact.abs_squared(), precision)
        ball = self.ball  # an evaluated value: its fixed width limits the attainable accuracy
        return Number.from_evaluator(lambda: acb(abs(ball) ** 2), precision)

    def to_dict(self, include_exact: bool = False) -> dict:
        out = {
            "real": self.real,
            "imag": self.imag,
            "error_bound": self.error_bound,
            "error_bound_kind": "rigorous" if self.rigorous else "estimate",
            "target_met": self.target_met,
            "exact_zero": self.exact_zero,
            "working_precision_bits": self.prec_bits,
        }
        if include_exact and self.exact is not None:
            out["exact"] = self.exact.to_dict()
        return out

    @classmethod
    def from_exact(cls, value: Exact, precision: Precision) -> "Number":
        if value.is_zero:
            return cls("0", "0", "0", True, True, True, 0, acb(0), value)
        return _adaptive(value.ball, precision, exact=value)

    @classmethod
    def from_evaluator(cls, evaluate, precision: Precision) -> "Number":
        """Enclose a value given by evaluate() -> acb at the current ctx.prec."""
        return _adaptive(evaluate, precision, exact=None)


def _adaptive(evaluate, precision: Precision, exact: Exact | None) -> Number:
    sig = precision.digits + 2  # printed digits; the reported bound covers rounding
    cap = precision.bit_cap()
    bits = min(precision.start_bits(), cap)
    old = ctx.prec
    previous_rad = None
    try:
        while True:
            ctx.prec = bits
            ball = evaluate()
            if not ball.is_finite():
                # Arb returns NaN when the working precision is too low for a subexpression,
                # e.g. Y_lm for l above about 260 at the 73-bit start: raise the precision and retry.
                if bits >= cap:
                    raise ArithmeticError(f"no finite enclosure at the precision cap of {cap} bits")
                bits = min(2 * bits, cap)
                continue
            re_mid, im_mid = _mid(ball.real), _mid(ball.imag)
            rad = _rad(ball.real) + _rad(ball.imag)
            if rad == 0 and re_mid == 0 and im_mid == 0:  # an exact ball is a proof
                return Number("0", "0", "0", True, True, True, bits, ball, exact)
            re_s, re_err = _decimal_string(re_mid, sig)
            im_s, im_err = _decimal_string(im_mid, sig)
            total = rad + re_err + im_err
            magnitude_lower = max(abs(re_mid) + abs(im_mid) - rad, Fraction(0)) / 2
            met = total <= precision.tolerance(magnitude_lower)
            # Only the ball radius shrinks with precision.  Stop when it is met,
            # exact, or no longer shrinking (an input of fixed width, e.g. an arb
            # angle computed at low precision): then report target_met honestly.
            stalled = previous_rad is not None and rad > previous_rad / 2
            if met or rad == 0 or stalled or bits >= cap:
                return Number(re_s, im_s, format_bound(total), met, True, False,
                              bits, ball, exact)
            previous_rad = rad
            bits = min(2 * bits, cap)
    finally:
        ctx.prec = old
