"""Bound pion -> bound muon decay rate in hydrogen-like pionic helium, relative to the free width.

Model (described in the accompanying paper and in README.md):
hydrogen-like pion and muon states around a bare nucleus of charge Z (no electron), no
radiative decay, nonrelativistic hydrogenic wave functions from hydroff.

Weak operator: the leading-order chiral Lagrangian g (D_a phi_pi) mubar gamma^a (1-gamma5) nu,
reduced with the bound muon's Dirac equation to g m_mu phi_pi mubar (1-gamma5) nu and expanded to
first order in p/m_mu (derivation in the accompanying paper).  For one channel (n1 l1) -> (n2 l2), averaged over m1
and summed over m2 and the muon spin:

    Gamma / Gamma_free = R A                                     (scalar)
    Gamma / Gamma_free = R [ (1 + P/m_mu) A + (s/m_mu) C ]       (scalar + vector)

    A = sum_m2 <|F|^2>,                F = <f| exp(i q.r) |i>
    C = sum_m2 Re <conj(F) q_hat.G>,   G = <f| exp(i q.r) p |i>, p on the pion, in hbar/a1

<...> averages over the neutrino direction n = -q_hat.  Both sums are independent of m1, so they
equal the m1 average.  P = E_nu, s = hbar/a1 = mu_pi Z alpha, and R = J (E_nu/p_free)^2 with the
recoil Jacobian J = 1/(1 + E_nu/E_f) = (M_i - E_nu)/M_i, since E_f = M_i - E_nu.  Per-channel
kinematics are neglected: one E_nu, Q and R for every channel, from the masses with binding
energies neglected.  With decimal inputs every quantity is rational, so the rates are exact
rationals and the printed decimals are correctly rounded.

Exact evaluation.  A and B = sum_m2 Re <conj(F) W_-1> are rational,

    A = N^2 (2 l2 + 1) sum_l (2l+1) (l1 l2 l; 0 0 0)^2 I_l I_l,
    B = N^2 (2 l2 + 1) sum_l (2l+1) (l1 l2 l; 0 0 0)^2 I_l I_l^(-1),

with N the product of the radial normalizations and I_l^(k) hydroff's radial integrals with r^k
in the integrand.  The operator identity of hydroff 0.3.0 then gives, for q > 0,

    C = { [1/n1^2 - 1/(rho n2)^2 - q^2] A + 2 (1/rho - 1) B } / (2 q).

direct_block() computes A and C instead from the full gradient form factor, for one m1; the tests
check that both routes agree exactly.

Run from the package root:  python examples/decay_rate/bound_decay.py --help
"""

from __future__ import annotations

import argparse
import json
import platform
import sys
import time
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from decimal import Decimal, localcontext
from fractions import Fraction
from pathlib import Path

from flint import fmpq

import hydroff
from hydroff import operators
from hydroff.exact import Exact, Radicand
from hydroff.formfactor import State, normalization_parts
from hydroff.radial import radial_integrals
from hydroff.wigner import three_j

MODEL = ("bare Z nucleus, point-Coulomb nonrelativistic orbitals; no electron, no radiative decay; "
         "one set of kinematics for all channels, binding neglected; normalized to the free nonradiative "
         "pi -> mu nu width; averaged over m1, summed over m2 and the muon spin. "
         "scalar: R A. scalar_plus_vector: R [(1 + P/m_mu) A + (s/m_mu) C], first order in p/m_mu. "
         "A finite sum over bound muon states; not a yield per stopped pion")


@dataclass(frozen=True)
class Constants:
    """Masses in MeV.  Defaults: m_pi from PDG 2024; m_mu, the alpha-particle mass and alpha from CODATA 2022."""

    m_pi: str = "139.57039"
    m_mu: str = "105.6583755"
    m_nucleus: str = "3727.3794118"
    alpha: str = "0.0072973525643"
    z: int = 2


@dataclass(frozen=True)
class Kinematics:
    """One set of kinematics for every channel (binding energies neglected)."""

    rho: Fraction      # a2/a1 = mu_pi/mu_mu
    q: Fraction        # Q a1/hbar
    e_nu: Fraction     # neutrino energy P = E_nu, MeV
    big_q: Fraction    # momentum transfer in the relative coordinate, Q = E_nu M/(M + m_mu), MeV
    s: Fraction        # hbar/a1 = mu_pi Z alpha, MeV
    p_free: Fraction   # neutrino momentum in free decay, MeV
    m_mu: Fraction
    j: Fraction        # recoil Jacobian 1/(1 + E_nu/E_f) = (M_i - E_nu)/M_i
    r: Fraction        # R = J (E_nu/p_free)^2

    def to_dict(self) -> dict:
        names = ("rho", "q", "e_nu", "big_q", "s", "p_free", "j", "r")
        return {"exact": {k: str(getattr(self, k)) for k in names},
                "decimal": {k: decimal(getattr(self, k), 15) for k in names}}


def kinematics(c: Constants = Constants()) -> Kinematics:
    m_pi, m_mu, big_m, alpha = (Fraction(x) for x in (c.m_pi, c.m_mu, c.m_nucleus, c.alpha))
    if min(m_pi, m_mu, big_m, alpha) <= 0 or c.z < 1:
        raise ValueError("masses, alpha and Z must be positive")
    if m_pi <= m_mu:
        raise ValueError(f"pi -> mu nu is forbidden for m_pi = {c.m_pi} <= m_mu = {c.m_mu}")
    mu_pi, mu_mu = m_pi * big_m / (m_pi + big_m), m_mu * big_m / (m_mu + big_m)
    m_i, m_f = big_m + m_pi, big_m + m_mu  # atoms at rest, binding neglected
    e_nu = (m_i**2 - m_f**2) / (2 * m_i)
    big_q = e_nu * big_m / (big_m + m_mu)
    s = mu_pi * c.z * alpha
    p_free = (m_pi**2 - m_mu**2) / (2 * m_pi)
    j = (m_i - e_nu) / m_i  # 1/(1 + E_nu/E_f) with E_f = sqrt(M_f^2 + E_nu^2) = M_i - E_nu
    return Kinematics(mu_pi / mu_mu, big_q / s, e_nu, big_q, s, p_free, m_mu, j, j * (e_nu / p_free) ** 2)


def decimal(x, digits: int) -> str:
    """A rational (Fraction or fmpq) correctly rounded to `digits` significant digits."""
    num, den = (int(x.p), int(x.q)) if isinstance(x, fmpq) else (x.numerator, x.denominator)
    with localcontext() as ctx:
        ctx.prec = digits
        return f"{Decimal(num) / Decimal(den):.{digits - 1}e}" if num else "0"


def _fmpq(x) -> fmpq:
    x = Fraction(x)
    return fmpq(x.numerator, x.denominator)


def _value(p: Radicand) -> fmpq:
    """The rational number a Radicand stands for (not its square root)."""
    out = fmpq(1)
    for prime, e in p.items():
        if e:
            out *= fmpq(prime) ** e
    return out


# ---------------------------------------------------------------------------
# Exact block sums

def scalar_block(n1: int, l1: int, n2: int, l2: int, rho, q) -> tuple[fmpq, fmpq]:
    """(A, B) for (n1 l1) -> (n2 l2): sum over m2 of <|F|^2> and of Re <conj(F) W_-1>, exactly."""
    rho, q = _fmpq(rho), _fmpq(q)
    n_rat, rad_n = normalization_parts(State(n1, l1, 0), State(n2, l2, 0), rho)
    i0 = radial_integrals(n1, l1, n2, l2, rho, q, 0)
    i1 = radial_integrals(n1, l1, n2, l2, rho, q, -1)
    a = b = fmpq(0)
    for l, x0, x1 in zip(range(abs(l1 - l2), l1 + l2 + 1, 2), i0, i1):
        r, p = three_j(l1, l2, l, 0, 0, 0)
        weight = (2 * l + 1) * r * r * _value(p)
        a += weight * x0 * x0
        b += weight * x0 * x1
    scale = n_rat**2 * _value(rad_n) / rho * (2 * l2 + 1)
    return scale * a, scale * b


def longitudinal_interference(n1: int, n2: int, rho, q, a: fmpq, b: fmpq) -> fmpq:
    """C = sum_m2 Re <conj(F) q_hat.G> from A and B through the operator identity (q > 0)."""
    rho, q = _fmpq(rho), _fmpq(q)
    return ((fmpq(1, n1**2) - 1 / (rho * n2) ** 2 - q * q) * a + 2 * (1 / rho - 1) * b) / (2 * q)


_INV_4PI = Exact.term(fmpq(1, 4), Radicand(), pi2=-2)


def _average(x: dict, y: dict) -> Exact:
    """(1/4 pi) integral conj(X) Y dOmega for two coefficient dicts with the same harmonic label."""
    return Exact.total([x[l].conjugate().times(y[l]) for l in x if l in y]).times(_INV_4PI)


def _real_rational(e: Exact) -> fmpq:
    if e.is_zero or e.ipow % 2:
        return fmpq(0)
    if e.pi2 or e.rho2 or [d for d, _ in e.terms] != [1]:
        raise ValueError(f"expected a rational value, got {e}")
    return e.terms[0][1] * (1 if e.ipow == 0 else -1)


def direct_block(n1: int, l1: int, m1: int, n2: int, l2: int, rho, q) -> tuple[fmpq, fmpq]:
    """(A, C) for one m1 from the full F and gradient form factors, summed over m2 (validation route)."""
    rho, q = _fmpq(rho), _fmpq(q)
    s1 = State(n1, l1, m1)
    a, c = [], []
    for m2 in range(-l2, l2 + 1):
        s2 = State(n2, l2, m2)
        f = operators.scalar_coefficients(s1, s2, rho, q, 0)
        g = operators.gradient_coefficients(s1, s2, rho, q, "initial")
        a.append(_average(f, f))
        c.append(_average(f, operators.longitudinal_coefficients(g, s1.m - s2.m)))
    return _real_rational(Exact.total(a)), _real_rational(Exact.total(c))


# ---------------------------------------------------------------------------
# Rates

@dataclass(frozen=True)
class Block:
    n2: int
    l2: int
    a: fmpq
    b: fmpq
    c: fmpq


def block(n1: int, l1: int, n2: int, l2: int, kin: Kinematics) -> Block:
    a, b = scalar_block(n1, l1, n2, l2, kin.rho, kin.q)
    return Block(n2, l2, a, b, longitudinal_interference(n1, n2, kin.rho, kin.q, a, b))


def rates(a: fmpq, c: fmpq, kin: Kinematics) -> dict[str, fmpq]:
    """Gamma/Gamma_free for the scalar operator alone and with the vector (first-order) term, exactly."""
    r, p, m, s = (_fmpq(x) for x in (kin.r, kin.e_nu, kin.m_mu, kin.s))
    scalar = r * a
    vector = r * ((1 + p / m) * a + s / m * c)
    return {"scalar": scalar, "scalar_plus_vector": vector, "ratio": vector / scalar if a else fmpq(0)}


def _row(label: str, a: fmpq, c: fmpq, kin: Kinematics) -> dict:
    r = rates(a, c, kin)
    return {"label": label, "A": decimal(a, 15), "C_hbar_over_a1": decimal(c, 15),
            "rate_scalar": decimal(r["scalar"], 12), "rate_scalar_plus_vector": decimal(r["scalar_plus_vector"], 12),
            "vector_over_scalar": decimal(r["ratio"], 10)}


def _range_text(values: list[int]) -> str:
    runs, start = [], values[0]
    for prev, cur in zip(values, values[1:] + [None]):
        if cur != prev + 1 if cur is not None else True:
            runs.append(f"{start}" if start == prev else f"{start}-{prev}")
            start = cur
    return ",".join(runs)


def compute(n1: int = 17, l1: int = 16, n2_values=range(1, 21), l2_values=None,
            channels=((1, 0),), constants: Constants = Constants()) -> dict:
    """Rates relative to the free width: for each channel in `channels` and summed over the range.

    n2_values: the principal quantum numbers summed over; l2_values: the l2 summed over
    (None: every l2 < n2).  Repeated values count once.  Channels are (n2, l2) pairs reported
    separately; they need not lie in the summed range.
    """
    State(n1, l1, 0)
    n2_values = sorted(set(n2_values))
    l2_values = None if l2_values is None else sorted(set(l2_values))
    channels = [tuple(ch) for ch in channels]
    kin = kinematics(constants)
    start = time.perf_counter()
    summed = [block(n1, l1, n2, l2, kin) for n2 in n2_values
              for l2 in (range(n2) if l2_values is None else [l for l in l2_values if 0 <= l < n2])]
    if not summed:
        raise ValueError("the summation range contains no final states")
    reported = [block(n1, l1, n2, l2, kin) for n2, l2 in channels]
    total_a = sum((b.a for b in summed), fmpq(0))
    total_c = sum((b.c for b in summed), fmpq(0))
    n2_list = sorted({b.n2 for b in summed})
    l2_list = sorted({b.l2 for b in summed})
    selection = (f"n2 = {_range_text(n2_list)}, "
                 + ("all l2 < n2" if l2_values is None else f"l2 = {_range_text(l2_list)} (where l2 < n2)"))
    return {
        "inputs": {"initial": [n1, l1], "n2_summed": n2_list, "l2_summed": l2_list, "selection": selection,
                   "blocks_summed": len(summed), "channels": [list(ch) for ch in channels],
                   "constants": asdict(constants)},
        "kinematics": kin.to_dict(),
        "model": MODEL,
        "channels": [_row(f"({b.n2},{b.l2})", b.a, b.c, kin) for b in reported],
        "total": _row(f"sum: {selection}", total_a, total_c, kin),
        "blocks": [{"n2": b.n2, "l2": b.l2, **_row("", b.a, b.c, kin)} for b in summed],
        "seconds": round(time.perf_counter() - start, 3),
        "hydroff_version": hydroff.__version__,
        "python_version": platform.python_version(),
        "created_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
    }


# ---------------------------------------------------------------------------
# Command line

def parse_values(text: str) -> list[int] | None:
    """'1-20', '1,3,5', '4', '0-2,5' or 'all' (None)."""
    if text.strip().lower() == "all":
        return None
    out = []
    for part in text.split(","):
        lo, _, hi = part.strip().partition("-")
        out.extend(range(int(lo), int(hi or lo) + 1))
    return sorted(set(out))


def main(argv=None) -> dict:
    parser = argparse.ArgumentParser(description="Bound pion -> bound muon decay rate relative to the free width "
                                                 "(hydrogen-like model; see the module docstring).")
    parser.add_argument("--initial", nargs=2, type=int, default=[17, 16], metavar=("N1", "L1"))
    parser.add_argument("--n2", default="1-20", help="n2 values summed over, e.g. 1-20, 1,2,5 or 3 (default 1-20)")
    parser.add_argument("--l2", default="all", help="l2 values summed over, e.g. 0, 0-3 or all (default all l2 < n2)")
    parser.add_argument("--channel", nargs=2, type=int, action="append", metavar=("N2", "L2"),
                        help="a channel reported separately; repeat as needed (default: 1 0, the muon 1s)")
    parser.add_argument("--z", type=int, default=Constants.z, help="nuclear charge (default 2)")
    for name in ("m_pi", "m_mu", "m_nucleus", "alpha"):
        parser.add_argument("--" + name.replace("_", "-"), default=getattr(Constants, name),
                            help=f"default {getattr(Constants, name)}" + ("" if name == "alpha" else " MeV"))
    parser.add_argument("--blocks", action="store_true", help="also print every (n2, l2) block")
    parser.add_argument("-o", "--output", help="write the full result as JSON")
    args = parser.parse_args(argv)

    n2_values = parse_values(args.n2)
    if n2_values is None:
        parser.error("--n2 needs explicit values")
    constants = Constants(args.m_pi, args.m_mu, args.m_nucleus, args.alpha, args.z)
    result = compute(args.initial[0], args.initial[1], n2_values, parse_values(args.l2),
                     [tuple(ch) for ch in args.channel] if args.channel else [(1, 0)], constants)

    kin = result["kinematics"]["decimal"]
    short = {k: f"{float(v):.8g}" for k, v in kin.items()}
    print(f"initial pion state (n1, l1) = {tuple(args.initial)}; Z = {args.z}; rho = {short['rho']}, "
          f"q = {short['q']}, E_nu = {short['e_nu']} MeV, R = {short['r']}")
    print("Model:", MODEL + ".")
    print(f"Gamma/Gamma_free, {result['inputs']['blocks_summed']} (n2, l2) blocks summed ({result['seconds']} s):")
    rows = result["channels"] + [result["total"]] + (result["blocks"] if args.blocks else [])
    width = max(len(r["label"] or "") for r in rows) + 2
    print(f"  {'channel':<{width}} {'scalar':>20} {'scalar + vector':>20} {'ratio':>9}")
    for r in rows:
        label = r["label"] or f"({r['n2']},{r['l2']})"
        print(f"  {label:<{width}} {r['rate_scalar']:>20} {r['rate_scalar_plus_vector']:>20} {r['vector_over_scalar'][:7]:>9}")
    if args.output:
        Path(args.output).write_text(json.dumps(result, indent=1) + "\n", encoding="utf-8", newline="\n")
        print("written", args.output)
    return result


if __name__ == "__main__":
    main(sys.argv[1:])
