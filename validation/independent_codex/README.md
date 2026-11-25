# Independent Codex reference integrals

`reference.py` and `results.json` were completed before Codex read any package
source or tests for the review of commit `5581246` (`3c0359c` before the
October 26, 2026 history rewrite). The script imports only the
Python standard library and mpmath. It does not import hydroff. These are ten
pointwise reference checks, not certification over a parameter domain.

## Method

Start from the definition of F (Eq. (1) of the paper), with `exp(+i q.r)`, `a1=1`,
`a2=rho`, normalized Condon-Shortley harmonics, and the hydrogenic radial functions of
the paper's Section 2.1, positive near the origin. Decimal inputs are parsed directly by mpmath at each run's precision.

The script constructs `H_lm(x,y,z) = r^l Y_lm` directly from Rodrigues' formula:

```
H_lm = (-1)^m sqrt((2l+1)(l-m)!/[4*pi*(l+m)!]) (x+i*y)^m
        * sum_k (-1)^k (2l-2k)! z^(l-m-2k) (x*x+y*y+z*z)^k
                / [2^l k! (l-k)! (l-m-2k)!]                 (m >= 0)
H_l,-m = (-1)^m conjugate(H_lm).
```

Rotate integration coordinates so their polar axis is q. At `phi_q=0`, the
rotation is `x=cos(theta_q)*X+sin(theta_q)*Z`, `y=Y`,
`z=-sin(theta_q)*X+cos(theta_q)*Z`. The general azimuth is restored by the
exact factor `exp(i*(m1-m2)*phi_q)`.

For `u=Z/r`, integrate the polynomial `H_1 conjugate(H_2)` over the rotated
azimuth. Odd powers of X or Y integrate to zero. For even powers `a=2h,b=2j`,
the monomial's azimuthal factor is

```
2*pi*(2h)!*(2j)!/[4^(h+j)*h!*j!*(h+j)!] * (1-u*u)^(h+j) * u^c.
```

This gives a real polynomial `A(u)`. Write each radial function as
`C_i r^li exp(-lambda_i*r) sum_k d_ik*r^k`, using the explicit finite Laguerre
polynomial. After convolving only these two radial polynomials, the original
integral is exactly

```
F = C_1*C_2*exp(i*(m1-m2)*phi_q)
    * sum_k d_k * (l1+l2+k+2)!
      * integral[-1,1] A(u)/(delta-i*q*u)^(l1+l2+k+3) du,
delta = 1/n1 + 1/(rho*n2).
```

The radial integration is the elementary Laplace integral; it has no truncated
tail. The azimuthal integration is exact polynomial algebra. Only the remaining
polar integral is numerical. Parity `A(-u)=(-1)^(l1+l2) A(u)` reduces it to
twice the real or imaginary part of the integral over `[0,1]`.

There is no Rayleigh expansion, spherical-Bessel expansion, Wigner symbol,
hypergeometric evaluation, or package implementation in this calculation.

## Numerical evidence and error estimate

Use composite Gauss-Legendre quadrature with three independently recomputed
precision/order settings: `(24,45)`, `(48,70)`, `(72,90)`, where the second
number is decimal working precision. Panel boundaries are
`0, delta/q, 2*delta/q, 4*delta/q, ... , 1`, clipped at 1. Thus the first panel
resolves the nearest complex denominator singularities even for c10 (`q=15`).

For each nonzero real/imaginary component, the reported absolute error estimate
for the **printed decimal** is:

```
10*max(abs(value_24-value_48), abs(value_48-value_72))
+ max(roundoff_indicator_for_each_run)
+ abs(printed_decimal-value_72).
```

The roundoff indicator is the quadrature of the absolute expanded terms,
including the angular and radial polynomial cancellation, times `10^(-dps+10)`.
It is a heuristic scale, not an interval enclosure. Both the quadrature
comparison and this indicator are **estimated, not rigorous**. Correlated
quadrature errors or a shared derivation bug are not ruled out by convergence.
The final serialization term is included explicitly. The JSON retains each
run, both successive differences, and per-component estimates.

Exact zero components are identified only from the proven parity and azimuthal
phase (c4 real; c6 and c9 imaginary), not from a small computed value. Twelve
significant digits for a nonzero component are marked established by the
estimate only if its estimated relative error is at most `1e-12`.

Three elementary Fourier-transform checks also passed: unequal-radius 1s-1s,
the phase-sensitive 1s-2p(+1) transition at q=15, and non-aligned diagonal 2p(0).
Their absolute discrepancies at 70 digits/order 48 were approximately
`8.2e-71`, `1.2e-62`, and `7.3e-71`.

All ten requested cases passed the estimated twelve-digit criterion. The
largest estimated relative component error was `3.0e-18` (c9); retaining the
coarse-to-fine difference deliberately makes this more conservative than the
48-to-72 comparison. The JSON carries 21 significant digits, not a claim that
every one of those printed digits is certified.

## Reproduction and resources

From the repository root, using Windows PowerShell:

```powershell
& "$env:LOCALAPPDATA/Programs/Python/Python313/python.exe" -B `
  hydroff/validation/independent_codex/reference.py --output results-recheck.json
```

In the supplied WSL environment:

```sh
python -B validation/independent_codex/reference.py --output results-recheck.json
```

On Windows the script falls back to importing pure-Python mpmath from the
existing repository WSL environment. It does not install anything or load
Linux compiled extensions. It refuses to overwrite an existing evidence file
or write its output outside this directory. Use a new output filename on rerun.

The saved run used Windows Python 3.13.2 and mpmath 1.4.1: **0.822 s wall time,
0.359 s process CPU time, 31,805,440 bytes peak process working set**, including
the three self checks and all thirty requested-case evaluations. It used one
computing process, no additional workers, and one thread. Gauss-Legendre nodes
are cached within a run by precision/order; per-case timings include that
reuse. JSON includes per-resolution timings, environment metadata, UTC times,
and the SHA256 of the script used. These timings describe this small reference
run, not package performance or a large-n benchmark.

On November 19, 2026, before the public release, the Windows user name in the two
recorded paths of `results.json` (`environment.executable` and
`environment.mpmath_module`) was replaced by `<user>`. Nothing else changed.

On November 25, 2026, before the public release, the equation numbers of an earlier
draft in the Method section above were replaced by references to the paper.
`reference.py`, whose SHA256 is recorded in `results.json`, is unchanged; the "Eq. (3.1)"
of its first line is the definition of F, Eq. (1) of the paper.
