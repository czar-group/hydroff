# Independent high-n form-factor reference

Computed on November 9, 2026, for the five transitions requested for the hydroff
paper. This calculation uses only the standard library and mpmath. During this
calculation no hydroff source or validation results were read, and hydroff was
not imported. Nothing is written outside this directory.

## Reproduction

With Python 3.11 or later and mpmath installed:

```text
python -B reference.py
```

Run from this directory, or give the script's path from another directory.
`results.json` is written next to the script. The run is sequential: one process
and one numerical core, with no numerical worker pool or BLAS use. The actual
run used Windows Python 3.13.2 and mpmath 1.4.1. The Python launcher was bypassed
in favour of the installed Python executable.

## Conventions and direct wave functions

Lengths are in units of a1=1; a2=rho. The Fourier factor is exp(+i q z).
Spherical harmonics have the Condon--Shortley phase. The normalized radial
functions are positive near the origin:

    R_nl(r;a) = 2/(n^2 a^(3/2)) sqrt((n-l-1)!/(n+l)!)
                 * (2r/(na))^l exp(-r/(na)) L_(n-l-1)^(2l+1)(2r/(na)).

The associated Laguerre polynomials are evaluated at each quadrature node using
their three-term recurrence. They are NOT expanded into monomials. There is no
sum over expanded hydrogenic Laguerre coefficients and no hypergeometric radial
moment formula.

All five transitions have m1=m2=m. Set S=l1+l2 and
delta=1/n1+1/(rho*n2). Expansion of the plane wave gives

    F = sum_l (2l+1) i^l D_l I_l,
    I_l = integral_0^infinity r^2 R_i(r) R_f(r) j_l(qr) dr,
    D_l = integral conj(Y_l2m) Y_l1m P_l(cos(theta)) dOmega.

Here l=|l1-l2|, |l1-l2|+2, ..., S. The D_l are computed directly by
Gauss--Legendre integration on [-1,1], with associated Legendre polynomials
evaluated by recurrence and their elementary spherical-harmonic normalization.
No 3j symbols or package angular coefficients are used. The angular integrand
is a polynomial of degree S+l <= 2S. Even the coarsest 64-node angular rule is
therefore algebraically exact for these cases, apart from finite-precision
nodes, weights and arithmetic.

## Radial contour quadrature

Write the product of radial functions as

    R_i(r) R_f(r) = C r^S exp(-delta*r) L_i(A*r) L_f(B*r),
    A=2/n1, B=2/(rho*n2), C>0.

For real r, j_l(qr)=Re h_l^(+)(qr). Use the finite spherical-Hankel formula

    h_l^(+)(u) = (-i)^(l+1) exp(iu)/u
                  * sum_(k=0)^l [(l+k)!/(2^k k! (l-k)!)] (i/u)^k.

The product with r^(S+2) has a removable singularity at r=0: its smallest
power is r^(S+1-l), at least r^1. Rotate the contour into the first quadrant,
using

    z = 1/(delta-i*q), r=z*x, x>=0.

The large arc vanishes because of the decaying exponential, while the small arc
at zero vanishes by the power just noted. The combined exponential becomes
exactly exp(-x). Consequently,

    I_l = Re { C (-i)^(l+1) z^(S+2)/q
               * integral_0^infinity exp(-x) L_i(A*z*x) L_f(B*z*x)
                 * sum_(k=0)^l [(l+k)!/(2^k k! (l-k)!)]
                                      [i/(q*z)]^k x^(S+1-k) dx }.

This is evaluated by numerical Gauss--Laguerre quadrature. The hydrogenic
Laguerres remain unexpanded recurrence evaluations at complex nodes. Only the
finite spherical-Hankel polynomial is explicitly represented.

Importantly, the analytic continuation of the final radial function is R_f(r),
not conj(R_f(r)) at complex r: its real-axis coefficients are real, and the
conjugation in the defining integral was already taken on the real axis.

After exp(-x) is removed, the integrand is a polynomial of degree at most

    S+1+(n1-l1-1)+(n2-l2-1) = n1+n2-1.

Thus N >= ceil((n1+n2)/2) radial Gauss--Laguerre nodes are sufficient for exact
integration in exact arithmetic. The largest required N here is 50. This
eliminates quadrature truncation as an error source; numerical node/weight
calculation, recurrence arithmetic and cancellation still require verification.
The rotation is a numerical quadrature of the defining radial integral, with
different failure modes from summing expanded Laguerre monomials.

## Verification and error estimates

Three complete evaluations were made:

| Decimal working precision | Radial nodes | Angular nodes |
| --- | --- | --- |
| 100 | 56 | 64 |
| 140 | 72 | 80 |
| 180 | 96 | 96 |

Every rule exceeds the exactness degree requirement. Changing both precision
and node counts tests roundoff and numerical quadrature construction. The
100-digit and 140-digit results agree to more than 88 significant digits in
every case; the 140/180-digit agreement is stronger. These are empirical
checks, not interval certificates.

The JSON stores 40 significant digits per nonzero component. The reported
absolute error estimate is the maximum of:

1. ten times the largest successive-precision difference;
2. a conservative arithmetic allowance: the sum of absolute nodewise contour
   contributions, including angular weights, times 10^(-dps+20), maximized over
   the three passes;
3. one whole last printed decimal unit, to include serialization rounding.

The 20-digit arithmetic margin is heuristic, not a proved bound. For this run
the serialization allowance dominates in all five cases. The estimated
relative errors of the stored decimal values are below 6e-40. Intermediate
partial-wave radial integrals, angular moments, convergence differences and
condition indicators are retained in the JSON.

Four elementary closed-form controls are repeated at every precision: unequal-
radius 1s->1s and 1s->2p(m=0), and elastic 2p(m=0) and 2p(m=1). These check radial
normalization, the plus sign in the exponential, the dipole phase and
nontrivial angular factors. Their relative residuals are approximately the
working-precision rounding level.

By parity the result is real for even l1+l2 and purely imaginary for odd l1+l2.
The vanishing component is marked as an exact symmetry zero, independently of
the numerical error estimate for the nonzero component.

## Results and resources

The original run took 5.0574 seconds wall time and 2.3594 seconds process CPU
time, using one process and one numerical core. These are resource-accounting
numbers, not a publication performance benchmark. Exact inputs, all three
evaluations, environment versions and the script SHA-256 are in `results.json`.

No comparison with hydroff was performed as part of producing these references.
