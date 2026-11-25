# Independent Cartesian operator-overlap references

These twelve references were completed before reading any new hydroff source.
The script never imports hydroff. It uses only the Python standard library,
mpmath, and explicitly permitted helpers from my earlier independent
`../independent_codex/reference.py`. Both source hashes are in the results.

## Method

In units a1 = 1, each state is written explicitly as

    psi = C H_lm(x,y,z) exp(-lambda r) P(r).

`H_lm` is the regular solid harmonic with the Condon-Shortley convention,
constructed from Rodrigues' formula using exact Gaussian-rational polynomial
coefficients. `P` is the explicit associated-Laguerre polynomial. Normalization
is the paper's hydrogenic radial normalization, with a2 = rho. No spherical
harmonic or differentiation library is used to construct the integrands.

The derivatives are formed directly:

    grad psi = C exp(-lambda r) [P grad H + H (P' - lambda P) r_vec/r]
    lap psi = C H exp(-lambda r)
              [P'' - 2 lambda P' + lambda^2 P
               + 2(l+1)(P' - lambda P)/r].

The final-state gradient has the conjugated momentum factor **+i grad psi_f***;
the initial-state factor is **-i grad psi_i**. Each Laplacian is differentiated
independently. Neither the Schrodinger equation nor integration-by-parts
relations are used to obtain any reference value.

The Cartesian polynomials are rotated so the positive q vector is the Z axis.
The azimuth integral is evaluated by elementary monomial moments. The radial
integral is the elementary Laplace integral

    integral_0^infinity r^s exp[-(delta - i q u) r] dr
      = s! / (delta - i q u)^(s+1),  u = cos(theta).

The remaining polar integral uses composite Gauss-Legendre quadrature. Panels
have endpoints 0, min(1,delta/q), and successive doublings up to 1; negative u
is paired using the exact homogeneous-polynomial parity. This resolves the
nearby complex poles at u = +/-i delta/q, including the q = 16.72 case.

There is no Rayleigh expansion, 3j symbol, vector spherical harmonic,
hypergeometric evaluation, or package-source dependency.

## Error evidence and zeros

Every quantity was evaluated independently at (quadrature order, decimal
precision) = (24,50), (48,80), and (72,110). For each nonzero real/imaginary
component, the reported absolute estimate is

    10 max(|v48-v24|, |v72-v48|)
      + max(roundoff indicators) + decimal serialization difference.

The roundoff indicator is the integrated absolute-term scale multiplied by
10^(-dps+12), retaining cancellations inside the Cartesian and radial
polynomials. This is an **empirical error estimate, not a rigorous bound**.
The highest-resolution value is printed with 21 significant digits; the JSON
also stores 45-digit raw values from every run.

All 196 nonzero real/imaginary components meet the estimated 1e-12 relative
target. The largest conservative relative estimate is 4.79273e-13 for o10 W_2;
it includes the coarsest-resolution discrepancy. No case was dropped, failed,
or required the optional fourth resolution.

The other 68 real/imaginary components vanish exactly by Cartesian reflection,
Fourier parity, or the q=0 magnetic selection rule. They are printed as zero,
with a symmetry label and the raw numerical residual retained. In particular,
all eleven complex quantities vanish for o11: its magnetic-number difference
is 2, while at q=0 the operators are scalars or vectors.

Self-checks compare the analytic Cartesian gradients and Laplacians against
mpmath numerical differentiation for five different wave functions, and
explicitly check the normalized 1s and 2p(+1) wave functions and their phase.
The largest derivative discrepancy was below 7e-77 at 75 decimal digits.

## Result and resources

`results.json` contains all twelve input records and all eleven quantities per
record: F, the three initial gradients, the three final gradients, W_m1, W_2,
T_init, and T_final. Angles and physical inputs are parsed as exact decimals.

The recorded full reference run took **6.482 s wall time**, **3.375 s process
CPU time**, and **37,859,328 bytes peak working set** (about 36.1 MiB), using
one process, no workers, and one arithmetic thread. It ran under Windows
Python 3.13.2 with the pure-Python mpmath 1.4.1 from the relocated WSL venv.

Reproduce from the repository root in PowerShell:

```powershell
python -B validation/independent_codex_operators/reference.py --output results_replay.json
```

The script refuses to overwrite existing output or write outside this
directory. It disables bytecode writes. The original reference run and the
earlier independent integration files remain unchanged.

On November 19, 2026, before the public release, the Windows user name in the two
recorded paths of `results.json` (`environment.executable` and
`environment.mpmath_module`) was replaced by `<user>`. Nothing else changed.
On November 25, 2026, the reproduction line above was changed to refer to the root of
the hydroff repository instead of the development checkout.
