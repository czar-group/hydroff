"""Independent high-n hydrogenic form factors; stdlib and mpmath only.

No hydroff import, source reading, expanded hydrogenic Laguerre coefficients,
hypergeometric moment formula, or 3j-symbol implementation is used.

Run with Python >= 3.11 and mpmath installed:
    python -B reference.py

Writes results.json beside this file, using one process and one numerical core.
See README.md for the contour and Gaussian-quadrature derivation.
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import platform
import sys
import time
from datetime import datetime, timezone
from fractions import Fraction
from pathlib import Path

sys.dont_write_bytecode = True
for _name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_name] = "1"

import mpmath as mp


CASES = [
    {"id": "1", "initial": [40, 0, 0], "final": [40, 1, 0], "rho": "131/100", "q": "1/10"},
    {"id": "2", "initial": [30, 10, 0], "final": [28, 12, 0], "rho": "131/100", "q": "1/2"},
    {"id": "3", "initial": [50, 25, 3], "final": [50, 24, 3], "rho": "131/100", "q": "2"},
    {"id": "4", "initial": [25, 24, 24], "final": [30, 29, 24], "rho": "4/5", "q": "1"},
    {"id": "5", "initial": [45, 2, 1], "final": [44, 3, 1], "rho": "1", "q": "66/100"},
]

PASSES = [(100, 56, 64), (140, 72, 80), (180, 96, 96)]
PRINT_DIGITS = 40


def rational(text):
    f = Fraction(text)
    return mp.mpf(f.numerator) / f.denominator


def laguerre(n, alpha, z):
    """Unexpanded L_n^alpha(z), via the three-term polynomial recurrence."""
    previous = mp.mpc(1)
    if n == 0:
        return previous
    current = 1 + alpha - z
    for j in range(1, n):
        previous, current = current, ((2*j + alpha + 1 - z)*current - (j + alpha)*previous)/(j + 1)
    return current


def reduced_associated_legendre(l, m, u):
    """P_l^m(u)/(1-u^2)^(m/2), including the Condon--Shortley sign."""
    previous = mp.mpf((-1)**m * math.factorial(2*m)) / (2**m * math.factorial(m))
    if l == m:
        return previous
    current = (2*m + 1)*u*previous
    for j in range(m + 2, l + 1):
        previous, current = current, ((2*j - 1)*u*current - (j + m - 1)*previous)/(j - m)
    return current


def legendre_array(lmax, u):
    values = [mp.mpf(1)]
    if lmax:
        values.append(u)
    for l in range(2, lmax + 1):
        values.append(((2*l - 1)*u*values[-1] - (l - 1)*values[-2])/l)
    return values


def angular_coefficients(l1, l2, m, nodes, weights):
    """D_L = int conj(Y_l2m) Y_l1m P_L(cos(theta)) dOmega, by quadrature."""
    m = abs(m)
    norm = mp.sqrt((2*l1 + 1)*(2*l2 + 1)
                   * mp.mpf(math.factorial(l1 - m))*math.factorial(l2 - m)
                   / (mp.mpf(math.factorial(l1 + m))*math.factorial(l2 + m)))/2
    ls = range(abs(l1 - l2), l1 + l2 + 1, 2)
    samples = []
    for u, w in zip(nodes, weights):
        product = ((1-u*u)**m * reduced_associated_legendre(l1, m, u)
                   * reduced_associated_legendre(l2, m, u))
        samples.append((w*product, legendre_array(l1 + l2, u)))
    return {l: norm*mp.fsum(w*p[l] for w, p in samples) for l in ls}


def radial_prefactor(n, l, a):
    """R_nl(r;a) = C r^l exp(-r/(na)) L_(n-l-1)^(2l+1)(2r/(na))."""
    return (2/(n*n*a**mp.mpf("1.5"))
            * mp.sqrt(mp.mpf(math.factorial(n-l-1))/math.factorial(n+l))
            * (2/(n*a))**l)


def evaluate(case, radial_nodes, radial_weights, angle_nodes, angle_weights):
    n1, l1, m1 = case["initial"]
    n2, l2, m2 = case["final"]
    assert m1 == m2
    rho, q = rational(case["rho"]), rational(case["q"])
    s = l1 + l2
    delta = mp.mpf(1)/n1 + 1/(rho*n2)
    z = 1/(delta - mp.j*q)  # r=z*x; (delta-iq)*r=x, with 0<arg(z)<pi/2.
    pref = radial_prefactor(n1, l1, mp.mpf(1))*radial_prefactor(n2, l2, rho)
    angles = angular_coefficients(l1, l2, m1, angle_nodes, angle_weights)
    samples = []
    for x, w in zip(radial_nodes, radial_weights):
        # Analytic continuation of the real final radial function is R_f(z*x),
        # NOT conj(R_f(z*x)).  Complex conjugation has already been taken on real r.
        product = (laguerre(n1-l1-1, 2*l1+1, 2*z*x/n1)
                   * laguerre(n2-l2-1, 2*l2+1, 2*z*x/(rho*n2)))
        samples.append((x, w*product))
    pieces = []
    normwise_work = mp.mpf(0)
    radial = {}
    for l, angular in angles.items():
        # Finite spherical-Hankel polynomial, not an expansion of either Laguerre.
        coeff = [mp.mpf(math.factorial(l+k))
                 / (2**k*math.factorial(k)*math.factorial(l-k))
                 * (mp.j/(q*z))**k for k in range(l + 1)]
        multiplier = pref*(-mp.j)**(l+1)*z**(s+2)/q
        terms = []
        for x, weighted_product in samples:
            p = coeff[0]
            for c in coeff[1:]:
                p = p*x + c
            terms.append(weighted_product * x**(s+1-l)*p)
        contour = multiplier*mp.fsum(terms)
        integral = mp.re(contour)
        weight = (2*l+1)*angular
        pieces.append(mp.j**l*weight*integral)
        normwise_work += abs(weight*multiplier)*mp.fsum(abs(t) for t in terms)
        radial[l] = integral
    value = mp.fsum(pieces)
    assert (mp.im(value) == 0 if s % 2 == 0 else mp.re(value) == 0)
    return {"value": value, "normwise_work": normwise_work,
            "angular": angles, "radial": radial,
            "partial_wave_absolute_sum": mp.fsum(abs(p) for p in pieces)}


def controls(radial_nodes, radial_weights, angle_nodes, angle_weights):
    """Independent elementary controls for units, radial normalization, angular factors and sign."""
    specs = [
        {"id": "1s_1s", "initial": [1, 0, 0], "final": [1, 0, 0], "rho": "131/100", "q": "66/100"},
        {"id": "1s_2p", "initial": [1, 0, 0], "final": [2, 1, 0], "rho": "131/100", "q": "66/100"},
        {"id": "2p_m1", "initial": [2, 1, 1], "final": [2, 1, 1], "rho": "1", "q": "66/100"},
        {"id": "2p_m0", "initial": [2, 1, 0], "final": [2, 1, 0], "rho": "1", "q": "66/100"},
    ]
    errors = {}
    for case in specs:
        rho, q = rational(case["rho"]), rational(case["q"])
        if case["id"] == "1s_1s":
            b = 1 + 1/rho
            expected = 8*b/(rho**mp.mpf("1.5")*(b*b+q*q)**2)
        elif case["id"] == "1s_2p":
            b = 1 + 1/(2*rho)
            expected = mp.j*4*mp.sqrt(2)*b*q/(rho**mp.mpf("2.5")*(b*b+q*q)**3)
        elif case["id"] == "2p_m1":
            expected = (1+q*q)**-3
        else:
            expected = (1-5*q*q)/(1+q*q)**4
        actual = evaluate(case, radial_nodes, radial_weights, angle_nodes, angle_weights)["value"]
        errors[case["id"]] = abs(actual-expected)/abs(expected)
    return errors


def text(x, digits=60):
    return mp.nstr(x, digits, strip_zeros=False)


def decimal_rounding_allowance(x, digits):
    if not x:
        return mp.mpf(0)
    # One whole last printed decimal unit: conservative for mp.nstr rounding.
    return mp.power(10, int(mp.floor(mp.log10(abs(x)))) - digits + 1)


def main():
    wall_start, cpu_start = time.perf_counter(), time.process_time()
    results = {case["id"]: [] for case in CASES}
    pass_metadata = []
    for dps, nr, na in PASSES:
        with mp.workdps(dps):
            tick = time.perf_counter()
            print(f"dps={dps}, radial_nodes={nr}, angular_nodes={na}: constructing nodes", flush=True)
            xs, ws = mp.gauss_quadrature(nr, "laguerre")
            us, vs = mp.gauss_quadrature(na, "legendre")
            checks = controls(xs, ws, us, vs)
            for case in CASES:
                evaluation = evaluate(case, xs, ws, us, vs)
                results[case["id"]].append(evaluation)
                print(f"  case {case['id']}: {text(evaluation['value'], 30)}", flush=True)
            pass_metadata.append({"dps": dps, "radial_nodes": nr, "angular_nodes": na,
                                  "elementary_control_relative_errors": {k: text(v) for k, v in checks.items()},
                                  "wall_seconds": time.perf_counter()-tick})
    records = []
    with mp.workdps(PASSES[-1][0]):
        for case in CASES:
            runs = results[case["id"]]
            best = runs[-1]["value"]
            differences = [abs(runs[j]["value"]-runs[j-1]["value"]) for j in range(1, len(runs))]
            # Empirical evidence, not a certified bound. Include a generous precision
            # margin against the absolute quadrature contribution sum, and output rounding.
            arithmetic_estimate = max(r["normwise_work"]*mp.power(10, -(p[0]-20))
                                      for r, p in zip(runs, PASSES))
            rounding = max(decimal_rounding_allowance(mp.re(best), PRINT_DIGITS),
                           decimal_rounding_allowance(mp.im(best), PRINT_DIGITS))
            estimate = max(10*max(differences), arithmetic_estimate, rounding)
            relative = estimate/abs(best)
            if relative >= mp.mpf("1e-15"):
                raise RuntimeError(f"case {case['id']} has inadequate estimated relative accuracy: {relative}")
            records.append({
                **case,
                "F": {"real": text(mp.re(best), PRINT_DIGITS), "imag": text(mp.im(best), PRINT_DIGITS)},
                "symmetry_zero_component": "imag" if (case["initial"][1]+case["final"][1]) % 2 == 0 else "real",
                "error_estimate": {"rigorous": False, "absolute": text(estimate), "relative": text(relative),
                                   "successive_absolute_differences": [text(d) for d in differences],
                                   "roundoff_condition_allowance": text(arithmetic_estimate),
                                   "printed_rounding_allowance": text(rounding),
                                   "rule": "max(10*successive differences, max normwise_work*10^(-dps+20), one last printed unit)"},
                "passes": [{"dps": p[0], "radial_nodes": p[1], "angular_nodes": p[2],
                            "real": text(mp.re(r["value"])), "imag": text(mp.im(r["value"])),
                            "nodewise_condition_indicator": text(r["normwise_work"]/abs(r["value"])),
                            "partial_wave_condition_indicator": text(r["partial_wave_absolute_sum"]/abs(r["value"]))}
                           for r, p in zip(runs, PASSES)],
                "partial_waves_finest": [{"l": l, "angular_D_l": text(runs[-1]["angular"][l]),
                                          "radial_integral": text(runs[-1]["radial"][l])}
                                         for l in runs[-1]["angular"]],
            })
    payload = {
        "method": "Defining integral: direct Gauss-Legendre angular moments; radial contour rotation r=x/(delta-iq), spherical-Hankel split, Gauss-Laguerre quadrature of unexpanded Laguerre recurrence evaluations.",
        "conventions": {"a1": "1", "a2": "rho", "exponential": "exp(+i q z)",
                        "spherical_harmonics": "Condon-Shortley", "radial_phase": "positive near origin"},
        "independence": {"hydroff_imported": False, "hydroff_source_or_validation_results_read": False,
                         "expanded_hydrogenic_Laguerre_coefficients": False, "hypergeometric_moment_route": False,
                         "angular_3j_symbols": False},
        "quadrature_exactness_in_exact_arithmetic": {
            "radial_polynomial_degree": "n1+n2-1", "sufficient_radial_nodes": "ceil((n1+n2)/2)",
            "angular_polynomial_degree": "l1+l2+l <= 2*(l1+l2)",
            "note": "No Gaussian quadrature truncation for these integer-quantum-number contour integrands; numerical nodes, weights, recurrences and cancellation still introduce rounding error."},
        "environment": {"python": platform.python_version(), "mpmath": mp.__version__,
                        "platform": platform.platform(), "processes": 1, "numerical_threads": 1,
                        "created_utc": datetime.now(timezone.utc).isoformat(),
                        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest()},
        "passes": pass_metadata, "records": records,
        "runtime": {"wall_seconds": time.perf_counter()-wall_start, "cpu_seconds": time.process_time()-cpu_start},
    }
    output = Path(__file__).resolve().with_name("results.json")
    output.write_text(json.dumps(payload, indent=2, allow_nan=False)+"\n", encoding="utf-8", newline="\n")
    print(f"Wrote {output}; wall={payload['runtime']['wall_seconds']:.3f}s", flush=True)


if __name__ == "__main__":
    main()
