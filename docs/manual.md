# hydroff manual

hydroff computes the discrete-to-discrete hydrogenic atomic form factor, for a momentum transfer along the quantization axis or in any direction. It allows different reduced masses (or nuclear charges) in the initial and final states, as in a bound pion decaying to a bound muon. The formulas, conventions and validation are described in the accompanying paper.

It also computes operator form factors: the overlaps of e^{i q·r} with the momentum operator, with powers of r and with p² (§7). A matrix element beyond the static approximation needs these, for example the weak vector overlap of the decay example in `examples/decay_rate/`.

All sums are done in exact rational arithmetic. Every printed number therefore comes with a rigorous error bound, and results stay correct for large principal quantum numbers.

Version 1.0.0. It needs Python ≥ 3.11 and [python-flint](https://python-flint.readthedocs.io/) ≥ 0.6. It is tested on Linux and Windows with Python 3.11–3.13 and python-flint 0.6–0.9, and expected to work on macOS, where it has not yet been tested.

## 1. What is computed

F = ∫ d³r φ*_{n2 l2 m2}(r; a2) e^{i q·r} φ_{n1 l1 m1}(r; a1)

The ingredients are:

- **Wave functions:** nonrelativistic hydrogenic, for a point nucleus. The initial Bohr radius is a1 = ħ/(μ1 c Z α), and the final one is a2.
- **Units:** lengths are in units of a1. The inputs are:
  - **ρ = a2/a1**, which equals μ1/μ2 for the same nucleus;
  - **q = |Q| a1/ħ**, which equals Q/(μ1 c Z α) with Q in energy units.
- **Conventions:**
  - spherical harmonics use the Condon–Shortley phase, as in DLMF 14.30.1;
  - radial functions are the standard hydrogenic ones, positive near the origin;
  - both states share the quantization axis z.

## 2. Installation

### 2.1 The two forms of hydroff

hydroff needs Python 3.11 or newer; `python3 --version` (on Windows, `py --version`) shows the version installed. pip, Python's package installer, also installs python-flint, which provides FLINT and Arb. hydroff comes in two forms, and pip installs either:

- **The wheel**, `hydroff-<version>-py3-none-any.whl`, attached to each release of the GitHub repository, on its [releases page](https://github.com/czar-group/hydroff/releases). It contains the package alone.
- **The source**: a release's "Source code" zip, a clone of the repository, or the archive in the CPC Program Library. It also contains this manual, the examples, the tests and the validation scripts. Unzip it anywhere. Its top folder, the one holding `pyproject.toml`, is the source folder.

### 2.2 Installing (once)

**Linux, macOS and WSL.** Install hydroff into a virtual environment: a folder with its own Python and its own packages. Recent Linux distributions, and Python from Homebrew, refuse `pip install` into the system Python with the error "externally-managed-environment". An environment in your home folder (`~`) can be used from any folder.

The command `source ~/hydroff-env/bin/activate` switches the terminal to the environment (§2.3). Running it when the environment is already active changes nothing, so it starts every command block of this section that needs the environment.

1. In a terminal, create the environment, once:

   ```bash
   python3 -m venv ~/hydroff-env
   ```

   If Debian or Ubuntu answers with "ensurepip is not available", install Python's venv module once with `sudo apt install python3-venv`, and run the line again.

2. Go with `cd` to the folder of your download. In WSL, Windows folders are under `/mnt/c`, for example `cd /mnt/c/Users/<your Windows user name>/Downloads`. Then install hydroff into the environment, once. Use only the block for the form you have.

   **The wheel**, in the folder holding the `.whl` file:

   ```bash
   source ~/hydroff-env/bin/activate
   pip install hydroff-1.0.0-py3-none-any.whl
   ```

   **The wheel from its link**, in any folder, without downloading it first:

   ```bash
   source ~/hydroff-env/bin/activate
   pip install https://github.com/czar-group/hydroff/releases/download/v1.0.0/hydroff-1.0.0-py3-none-any.whl
   ```

   **The source**, inside the unzipped folder, next to `pyproject.toml`:

   ```bash
   source ~/hydroff-env/bin/activate
   pip install .
   ```

3. Check the installation:

   ```bash
   source ~/hydroff-env/bin/activate
   python -c "import hydroff; print(hydroff.__version__)"     # prints 1.0.0
   ```

**Windows**, with Python from python.org: no environment is needed, and there is nothing to activate. In PowerShell, install with the block for the form you have.

**The wheel**, in the folder holding the `.whl` file:

```powershell
py -m pip install hydroff-1.0.0-py3-none-any.whl
```

**The wheel from its link**, in any folder:

```powershell
py -m pip install https://github.com/czar-group/hydroff/releases/download/v1.0.0/hydroff-1.0.0-py3-none-any.whl
```

**The source**, inside the unzipped folder, next to `pyproject.toml`:

```powershell
py -m pip install .
```

Check the installation:

```powershell
py -c "import hydroff; print(hydroff.__version__)"     # prints 1.0.0
```

Then type `py` wherever this manual writes `python`, and `py -m hydroff` for the `hydroff` command; leave out the `source` lines. If `py` is not found, Python came from the Microsoft Store; type `python` instead.

**An environment you already have**, for example another virtual environment or a conda environment: activate it as you usually do, then run only the `pip install` line of your block. In the rest of this section, your own activation command takes the place of `source ~/hydroff-env/bin/activate`. An environment made with uv has no pip of its own; there, type `uv pip install` instead of `pip install`.

### 2.3 In every new terminal

A new terminal does not remember the environment. Without it, `python` is the system's Python, which has no hydroff (on Ubuntu there is only `python3`), so commands that worked before fail. Switch the terminal to the environment again, from any folder:

```bash
source ~/hydroff-env/bin/activate
```

While the environment is active, the prompt starts with `(hydroff-env)`. Running the line again then changes nothing, so when in doubt, run it. `deactivate` switches back. Instead of activating, you can also call the environment's programs by their full path, for example `~/hydroff-env/bin/python first.py` or `~/hydroff-env/bin/hydroff run.toml`.

### 2.4 Running Python code

The code in this manual is Python. First switch the terminal to the environment:

```bash
source ~/hydroff-env/bin/activate
```

Then run the code in one of three ways:

- **As a script.** Save the code with any text editor in a file whose name ends in `.py`, for example `first.py`. In the terminal, go to its folder with `cd`, and run `python first.py`. A script shows only what it prints with `print(...)`.
- **Interactively.** Type `python`, then type or paste lines at the `>>>` prompt; the value of each expression is shown. `exit()` returns to the terminal.
- **In a Jupyter notebook**, if you prefer: install it once with `pip install jupyterlab`, then start it with `jupyter lab`.

Configuration files (§8) are run by the command-line tool instead, in the same terminal: `hydroff run.toml -o run.json`.

### 2.5 Working in any folder

Once installed, hydroff no longer needs the wheel or the source folder, and both can be deleted. After `source ~/hydroff-env/bin/activate`, `import hydroff` and the `hydroff` command work in every folder. File names in commands are relative to the current folder: `hydroff run.toml` reads `run.toml` there, while `hydroff ~/calc/run.toml -o ~/calc/run.json` works from anywhere. The example scripts can be copied anywhere; keep the files of `decay_rate/` together.

### 2.6 The examples and the tests

From the source folder:

```bash
source ~/hydroff-env/bin/activate
python examples/single_transition.py       # one of the examples (§3)
hydroff examples/run.toml -o run.json      # the sample configuration file
```

The tests need two more packages. Install them once, also from the source folder, and run the tests:

```bash
source ~/hydroff-env/bin/activate
pip install ".[test]"                      # hydroff from the source, with pytest and mpmath
python -m pytest -q                        # the test suite, about 15 s
```

### 2.7 Updating and removing

To update, install the newer wheel or source with the same block as in §2.2; it replaces the old version. To remove hydroff:

```bash
source ~/hydroff-env/bin/activate
pip uninstall hydroff
```

Deleting the folder `~/hydroff-env` removes the environment and everything in it.

## 3. Quick start

Run this as a script or line by line at the `>>>` prompt (§2.4).

```python
import hydroff

# One transition at one momentum.  Give rho and q as strings to keep decimals exact.
# The default target is F with q along the quantization axis; further targets are requested by name.
res = hydroff.compute(initial=(3, 2, 1), final=(2, 1, 1), rho="1.31", q="2",
                      targets=["form_factor_aligned", "form_factor_general"])
print(res.form_factor_aligned)        # 1.04168589902e-3j (|error| <= 1.1e-15)

# Shortcut for the aligned form factor (q along the quantization axis).
F = hydroff.form_factor(2, 1, 1, 2, 1, 1, rho="1", q="0.66")
print(complex(F), F.error_bound, F.target_met)

# General direction: a finite spherical-harmonic expansion with one m = m1 - m2.
expansion = res.form_factor_general
for t in expansion.terms:
    print(t.l, t.m, t.coefficient)     # F(theta, phi) = sum_l C_l Y_{l m}(theta, phi)
print(expansion.evaluate(theta="0.7", phi="0.25"))

# Operator form factors (§7), for example the momentum overlap <f| e^{iq.r} p |i>.
g = hydroff.gradient_form_factor((3, 2, 1), (2, 1, 1), "1.31", "2")
components = g.evaluate(theta="0.7", phi="0.25")   # {"x": Number, "y": Number, "z": Number}
print(components["z"])
```

Runnable examples are in [examples/](../examples/), in the source; run one with `python examples/single_transition.py` from the source folder:

| File | Shows |
| --- | --- |
| `single_transition.py` | The aligned and general-direction form factors of one transition, with their bounds and flags |
| `final_state_sweep.py` | All 2,870 final states with n2 ≤ 20 in about 2 s, and the exact direction-averaged Σ\|F\|² |
| `high_precision_and_exact.py` | 50 digits, exact values, n = 100 |
| `operator_form_factors.py` | The gradient, 1/r and p² form factors, their identities and direction averages |
| `run.toml` | A configuration file |
| `decay_rate/` | An application: the decay of a bound pion into a bound muon |

## 4. Outputs

`compute(initial, final, rho, q, targets=DEFAULT_TARGETS, digits=10, abs_floor="0", radial_powers=())` returns a `FormFactorResult`. It contains the targets you request, by name; `hydroff.FORM_FACTOR_TARGETS` and `hydroff.OPERATOR_TARGETS` list the names of the two tables below. The default, `DEFAULT_TARGETS`, is the aligned form factor only. A target that was not requested is `None` in the result. Only what the requested targets need is computed. For example, an aligned-only request with m1 ≠ m2 returns its exact zero without any radial work.

Throughout, m = m1 − m2. The l values run over L = {|l1 − l2|, |l1 − l2| + 2, …, l1 + l2}, available as `res.ls`.

**The form factor.**

| Target | Meaning | Returned as |
| --- | --- | --- |
| `form_factor_aligned` (the default) | F with q along z. It is exactly zero unless m1 = m2 | `Number` |
| `form_factor_general` | F(θ_q, φ_q) = Σ_l C_l Y_{lm}(θ_q, φ_q), for l ∈ L with l ≥ \|m\| (§6) | `HarmonicExpansion` |

**Operator form factors** (§7):

| Target | Meaning | Returned as |
| --- | --- | --- |
| `gradient` | G = ⟨f\| e^{iq·r} **p** \|i⟩, with **p** acting on the initial state | `GradientFormFactor` |
| `gradient_final` | G_final = ⟨f\| **p** e^{iq·r} \|i⟩, with **p** acting on the final state | `GradientFormFactor` |
| `kinetic` | T = ⟨f\| e^{iq·r} p² \|i⟩ | `HarmonicExpansion` |
| `kinetic_final` | T_final = ⟨f\| p² e^{iq·r} \|i⟩ | `HarmonicExpansion` |
| `radial_powers=(k, ...)`, a separate argument | W_k = ⟨f\| e^{iq·r} r^k \|i⟩ for each integer k ≥ −1, in `res.radial_power[k]` | `{k: HarmonicExpansion}` |

The intermediate quantities of the evaluation can be requested too; see the end of this section.

Other functions:

- `clear_caches()` releases every cache: Laguerre coefficients, hypergeometric sequences, radial integrals, 3j symbols and angular couplings.
- `set_hypergeometric_cache_limit(limit)` keeps at most `limit` hypergeometric sequences (default 4096; 0 keeps none) and returns the previous limit; `hypergeometric_cache_limit()` reads it. Results do not depend on it. Lower it for single transitions at large n; see §9.

### |F|² and sums over final states

- `number.abs_squared(digits=10)` returns |F|² as a new `Number` with its own rigorous bound. It is computed exactly when the exact value is known; squaring sums of square roots stays within the same algebraic form.
- `expansion.direction_average_abs_squared(digits=None)` returns (1/4π)∫|F|² dΩ_q = (1/4π) Σ_l |C_l|², exactly.
- `expansion.direction_average_product(other, digits=None)` returns (1/4π)∫ conj(F) B dΩ_q for any two expansions, for example F and the longitudinal gradient of §7, exactly.
- The `.exact` attributes of these results can be added across final states. For example, `Exact.total([...])`, then `Number.from_exact(total, Precision(digits=20))`, gives a rigorously bounded sum.

Prefer these to `complex(number)`, which is a machine-precision convenience. Note also that the error bound of an amplitude is not a bound on its square.

### Inputs

- **States** are `(n, l, m)` tuples or `hydroff.State`, with n ≥ 1, 0 ≤ l < n and |m| ≤ l. **There is no upper limit on n.**
- **ρ > 0 and q ≥ 0** may be strings (`"1.31"`, `"131/100"`, `"1e-3"`), integers, `Fraction`, `Decimal` or `flint.fmpq`. All of these are exact. A Python float is taken at its exact binary value: `1.31` becomes 1.31000000000000005329…, not 131/100. Pass strings to keep decimals exact. **q = 0 is supported.**

### Intermediate quantities

The pieces of the evaluation are also available as targets, for checks or for building other quantities; `hydroff.INTERMEDIATE_TARGETS` lists their names:

| Target | Meaning | Returned as |
| --- | --- | --- |
| `normalization` | The normalization N, which includes the Rayleigh factor 4π | `Number` |
| `angular_aligned` | The aligned angular coefficients A_l, with δ_{m1 m2}, for each l ∈ L | `{l: Number}` |
| `radial_integral` | The radial integrals I_l, for each l ∈ L | `{l: Number}` |
| `wigner_product` | The product of the two 3j symbols, for each l ∈ L | `{l: Number}` |
| `angular_general` | The general angular factor B_l as b_l × Y_{lm}; the coefficient b_l is returned, with Y_{lm} kept symbolic | `{l: HarmonicTerm}` |

The pieces combine as F_aligned = N Σ A_l I_l and C_l = N b_l I_l. At θ = 0, b_l Y_{lm}(0, φ) = A_l, so the general form reduces to the aligned one.

`exact_pieces(initial, final, rho, q, targets=...)` returns the two form factors and these quantities as exact algebraic values (§5), by default all seven.

## 5. Accuracy, error bounds and exact values

Each scalar result is a `Number`:

| Field | Meaning |
| --- | --- |
| `real`, `imag` | Decimal strings with `digits + 2` significant figures |
| `error_bound` | Upper bound on \|printed value − true value\| (complex modulus) |
| `rigorous` | True when the bound is mathematically guaranteed (see below) |
| `target_met` | Whether `error_bound` ≤ max(10^−digits × \|F\|, abs_floor) |
| `exact_zero` | True only for proven zeros, such as selection rules. It is never set for a merely small value |
| `ball` | The `flint.acb` enclosure at full working precision, for further computation |
| `exact` | The exact algebraic value |

`complex(number)` gives a Python complex, and `str(number)` gives a readable summary.

**Arithmetic with balls.** python-flint does ball arithmetic at the global precision `flint.ctx.prec`, which defaults to 53 bits. Before combining `number.ball` values, set it high enough, for example `flint.ctx.prec = 256`. Otherwise the result is still a valid enclosure but only about 16 digits wide. hydroff sets the precision itself only inside its own evaluations.

**The default accuracy** is 10 significant digits, purely relative: |error| ≤ 10⁻¹⁰|F|. Tiny values such as 10⁻²⁶⁹ get their full significant digits.

- **More digits.** Pass `digits=50`, or `digits=10000`. Because all sums are exact, extra digits cost little; see §9.
- **Absolute floor.** `abs_floor="1e-60"` adds one, so the tolerance becomes max(10^−digits|F|, abs_floor). It is off by default.
- **Exact zeros.** A value in exact form is either an exact zero or bounded away from zero, so the relative target is always reached.
- **Unprovable zeros at an angle.** A value evaluated at an angle where it vanishes without Arb being able to prove it is a special case, for example F ∝ cos θ at θ = `"pi/2"`. There the precision stops at a cap: at least 65,536 bits, and 32 times the starting precision. The result has `target_met = False` and a rigorous absolute bound, about 10⁻¹⁹⁷⁰⁰.
- **Parsing long values.** Python refuses to convert decimal strings longer than 4,300 digits to integers or fractions unless you call `sys.set_int_max_str_digits(0)`. This matters only when you parse printed values with thousands of digits.

**Exact values.** Every output equals i^k π^{a/2} ρ^{b/2} Σ_d c_d √d, with rational c_d and squarefree integers d. `number.exact.to_dict()` returns it. `include_exact = true` in a configuration file writes it to the JSON, so results can be reproduced or post-processed exactly. A value is an exact zero if and only if it has no terms.

**What "rigorous" means here.** Every sum is exact. The only approximations are in evaluating √d, π and √ρ, and, for values at a direction, the angles and spherical harmonics, all of which Arb does with guaranteed enclosures, and in rounding the printed decimal, which is included in the bound. The bound is therefore a proof about the formulas as implemented.

That those formulas equal the defining integral rests on the validation evidence described in the accompanying paper:

- independent closed forms;
- independent numerical integration;
- exact orthonormality;
- symmetry checks over tens of thousands of transitions;
- comparisons with earlier programs.

## 6. The general direction

`res.form_factor_general` is a `HarmonicExpansion`:

- `m = m1 − m2`;
- `terms`: a tuple of `HarmonicTerm(l, m, coefficient)`;
- `evaluate(theta, phi=0, digits=None)`, which returns a `Number`;
- `aligned(digits=None)`, the value for q along z, computed exactly (`aligned_exact()` returns the exact value).

Angles are polar and azimuthal angles in radians, with the same rules as ρ and q. Multiples of π can be written as strings, such as `"pi/3"`, `"2*pi/3"` or `"-0.5pi"`; they are re-evaluated at each working precision. A `flint.arb` angle is used as given, so its own width limits the accuracy. If the result cannot meet the target for that reason, `target_met` is false.

At θ = 0 the evaluation returns the aligned value; for m ≠ 0 it is reported as an exact zero, since Arb proves the ball to be exactly 0.

Integrals over directions follow from orthonormality. For example, (1/4π)∫|F|² dΩ_q = (1/4π) Σ_l |C_l|², which is what `direction_average_abs_squared()` returns; see `examples/final_state_sweep.py`.

## 7. Operator form factors: momentum, r^k and p²

| Quantity | Definition | Function | `compute` target |
| --- | --- | --- | --- |
| G | ⟨f\| e^{iq·r} **p** \|i⟩, with **p** = −i∇ acting on the initial state | `gradient_form_factor(initial, final, rho, q)` | `gradient` |
| G_final | ⟨f\| **p** e^{iq·r} \|i⟩, with **p** acting on the final state | `gradient_form_factor(..., side="final")` | `gradient_final` |
| W_k | ⟨f\| e^{iq·r} r^k \|i⟩, for an integer k ≥ −1 | `radial_power_form_factor(initial, final, rho, q, k)` | `radial_powers=(k, ...)` |
| T | ⟨f\| e^{iq·r} p² \|i⟩ | `kinetic_form_factor(initial, final, rho, q)` | `kinetic` |
| T_final | ⟨f\| p² e^{iq·r} \|i⟩ | `kinetic_form_factor(..., side="final")` | `kinetic_final` |

Units follow F: lengths in a1, and both q and **p** in ħ/a1. So G is in ħ/a1, W_k in a1^k and T in (ħ/a1)². W_0 is F itself.

```python
import hydroff

rho, q = "1.30937", "16.722"                     # pion -> muon in helium, Z = 2
g = hydroff.gradient_form_factor((16, 15, 3), (1, 0, 0), rho, q)
g.components[0]               # G_z: a HarmonicExpansion in Y_{l,m}(q_hat), m = m1 - m2
g.components[1]               # G_{+1} = -(G_x + i G_y)/sqrt(2): an expansion in Y_{l,m+1}
g.longitudinal                # q_hat . G: an expansion in Y_{l,m}
g.evaluate("0.4", "0.2")      # {"x": Number, "y": Number, "z": Number} at (theta_q, phi_q)
g.aligned()                   # the same for q along z, computed exactly

f = hydroff.compute((16, 15, 3), (1, 0, 0), rho, q, ("form_factor_general",)).form_factor_general
f.direction_average_product(g.longitudinal)      # (1/4 pi) int conj(F) (q_hat . G) dOmega_q, exact
g.direction_average_norm_squared()               # (1/4 pi) int |G|^2 dOmega_q, exact
w = hydroff.radial_power_form_factor((16, 15, 3), (1, 0, 0), rho, q, k=-1)   # the 1/r form factor
t = hydroff.kinetic_form_factor((16, 15, 3), (1, 0, 0), rho, q)              # the p^2 form factor
```

**Structure.** A `GradientFormFactor` holds the spherical components, V_{+1} = −(V_x + iV_y)/√2, V_0 = V_z and V_{−1} = (V_x − iV_y)/√2, in `components[mu]`. Component μ is a finite expansion in Y_{l, m+μ}(q̂). Its l values have the parity of l1 + l2 + 1 and run from |l1 − l2| − 1 to l1 + l2 + 1. The longitudinal projection q̂·G, W_k and T are expansions in Y_{l,m}, like F. `direction_average_product(other)` returns (1/4π)∫ conj(**V**)·**W** dΩ for two vector form factors.

Everything stays in the exact algebraic form of §5. Bounds are rigorous, zeros are proven, and `.exact` values add exactly across final states.

**How they are computed.** The gradient of R(r)Y_{lm} has components with orbital angular momentum l + 1 and l − 1. Their radial functions are R′ − lR/r and R′ + (l+1)R/r, which are again polynomials times an exponential. The radial integrals therefore use the same moments J_{l,s} as F, including one more, J_{l,−1} = 2^l l! q^l/(δ² + q²)^{l+1}. Clebsch–Gordan and Gaunt coefficients couple the angular parts. p² is reduced exactly through each state's Schrödinger equation:

- −∇²φ_i = (−1/n1² + 2/r) φ_i, so T = −F/n1² + 2 W_{−1};
- −∇²φ_f = (−1/(ρ n2)² + 2/(ρ r)) φ_f, so T_final = −F/(ρ n2)² + (2/ρ) W_{−1}.

The paper gives the formulas as implemented.

**Exact identities.** These hold exactly, and the tests check them over thousands of transitions:

- G_final = G + **q** F, since **p** e^{iq·r} = e^{iq·r}(**p** + **q**);
- T_final = T + 2 **q**·G + q² F;
- consequently, for q > 0, q̂·G = [F (1/n1² − 1/(ρ n2)² − q²) + 2 (1/ρ − 1) W_{−1}] / (2q).

The last identity shows that the longitudinal projection needs only scalar overlaps. The transverse components do not reduce this way.

**Cartesian components at an angle.** `evaluate` combines the μ = ±1 components. A Cartesian component that vanishes at the requested direction only through cancellation between them cannot be proven zero numerically. One example is G_y at φ = 0 when m = 0. It escalates to the precision cap in about 0.04 s and reports a bound of about 10⁻¹⁹⁷⁰⁰ with `target_met = False`. The spherical components, the longitudinal projection and `aligned()` keep exact zeros; `abs_floor` stops the escalation earlier.

**Not provided, and why.**

- **The traceless second-derivative tensor.** The traceless part of ⟨f\| e^{iq·r} ∂_i∂_j \|i⟩ contains arctan(q/δ) terms. For example, ⟨1s\| e^{iqz} ∂_z² \|1s⟩ = −4q²/(q²+4)² − 4/q² + (8/q³) arctan(q/2); these terms cancel only in the trace, which is −p². Such values are not of the package's exact form, so supporting them would need a new transcendental ingredient and would weaken exact-zero detection.
- **r^k with k < −1, and third or higher derivatives.** These have the same problem: for example, ⟨1s\| e^{iqz} r^{−2} \|1s⟩ = (4/q) arctan(q/2).
- **When they would be needed.** A point-like weak operator between fixed nonrelativistic hydrogenic states needs, through second order in p/m, only F, the gradient overlaps and the scalar p² overlaps. The second-order spinor correction is scalar, and squaring the first-order term gives products G_i* G_j, not a new matrix element. Relativistic corrections to the atomic states themselves are a separate matter.

## 8. Configuration files

```bash
hydroff config.toml [-o out.json] [--workers N]     # or: python -m hydroff config.toml
```

TOML floats such as `1.31` or `1e-6` are accepted and read as the exact decimals they show (`parse_float=Decimal`), so `rho = 1.31` means exactly 131/100, not the nearest binary double. This follows the rule that hydroff never rounds an input; the TOML specification's recommendation to store floats as binary64 is deliberately not followed. A file written by a program from Python floats therefore gives the decimals printed in it, which may differ from the floats themselves by about 10⁻¹⁶ relative. In the rare case that such a float must be reproduced exactly, its exact value can be given as a string, for example `"2949857755927675/2251799813685248"` for 1.31. Only `[parameters]` and at least one transition or sweep are required; every item of `[accuracy]` and `[run]` has a default, and both sections can be left out. The sections are:

- `[parameters]`: `rho` and `q`, each a number, a string, or a list. Lists produce every combination.
- `[accuracy]`: `digits` (default 10) and an optional `abs_floor` (default `"0"`, which means purely relative).
- `[run]`:
  - `targets` (default: `["form_factor_aligned"]`): any of `form_factor_aligned`, `form_factor_general`, the operator targets `gradient`, `gradient_final`, `kinetic`, `kinetic_final`, and the intermediate quantities of §4;
  - `radial_powers` (default none): a list of integers k ≥ −1, one W_k each;
  - `workers` (processes, default 1);
  - `flint_threads` (default 1);
  - `hypergeometric_cache` (default: the limit set in the calling process, 4096 unless changed): the largest number of hypergeometric sequences each worker keeps; 0 keeps none (§9);
  - `include_exact` (default false);
  - `output` (default: the configuration file's name with `.json`): the JSON output path. A relative path is taken from the configuration file's folder, so the default lands next to the file. The command-line option `-o` overrides it; a relative path given there is taken from the current directory. An existing file is overwritten.
- `[[transition]]`: `initial = [n, l, m]` and `final = [n, l, m]`. Repeat the section as needed.
- `[[sweep]]`: `initial = [n, l, m]` and `n2 = [lo, hi]`. Optionally `l2` (`"all"` or a list) and `m2` (`"all"`, `"aligned"` or a list). It enumerates every valid final state in that range.

Invalid states or parameters stop the run before any computation, with a clear message.

A transition that appears more than once, for example explicitly and inside a sweep, is computed and reported once. The number dropped is recorded as `duplicate_jobs_removed`, so sums over the result rows do not double-count.

The output JSON records the versions, settings and wall time, and for each transition:

- the inputs, both as typed and as exact rationals;
- each target in the format of `Number.to_dict`;
- the run time.

See `examples/run.toml`.

## 9. Performance and resources

Measured with hydroff 0.3.0 on the development machine (Intel Core i7-13700K, Linux under WSL 2), with one process and one FLINT thread. Details are in [validation/results/v0.3.0/performance.json](../validation/results/v0.3.0/performance.json). Comparisons with other programs, on the same machine and workloads, are in the paper.

| Workload | Time |
| --- | --- |
| One transition, n ≤ 20, aligned and general F with the intermediate quantities | 0.5–5 ms |
| One transition, n = 50 | up to 0.07 s |
| All 2,870 final states with n2 ≤ 20, general direction | 1.3–2.1 s |
| The same 2,870 final states, aligned only | 0.3 s; most have m2 ≠ m1 and are exact zeros |
| 5,740 transitions | 2.4 s with 1 worker, 0.49 s with 8 workers |
| One gradient form factor (§7), fully cold | Up to about 3.6 times F: 0.8–11 ms for n ≤ 20, 0.1 s for n = 50 |
| (16,15,3) → all 1,496 final states with n2 ≤ 16: F, G and three direction averages each | 7.5 s ([operators.json](../validation/results/v0.3.0/operators.json)) |

Peak memory was about 0.1 GB in every validation run.

**Cost of more digits** (`validation/digits_scaling.py`; other inputs fixed at ρ = 1.30937, q = 16.72). The exact part does not depend on the digits. Only the final rigorous evaluation grows:

| Requested significant digits | 10 | 100 | 1,000 | 10,000 |
| --- | --- | --- | --- | --- |
| Evaluation of one value | 0.05 ms | 0.05 ms | 0.3 ms | 17 ms |
| All coefficients of a general expansion | 0.2 ms | 0.2 ms | 1.3 ms | 67 ms |
| F at an angle | 0.25 ms | 0.3 ms | 2.2 ms | 106 ms |

These are added to the exact part, measured cold on the same machine:

| Transition | Exact part |
| --- | --- |
| (3,2,1)→(2,1,1) | 3 ms |
| (16,15,3)→(14,3,3) | 1.6 ms |
| (50,25,3)→(50,24,3) | 94 ms |

Every result met its target, and results at different digits agree within their bounds.

- **Final-state reuse.** Laguerre coefficients, the hypergeometric sequences and the radial integrals are cached. The radial integrals do not depend on m1 or m2, so a sweep over magnetic numbers reuses them. The rest of each transition costs well under a millisecond.
- **Memory at large n: the hypergeometric cache.** By default up to 4096 sequences H_{l,s} are kept, one per l and u = q²/δ². They speed up sweeps over final states that share ρ, q, n1 and n2. A single transition uses each sequence once, so at large n the cache only holds memory. For the general (n, n/2, 0) → (n+1, n/2+1, 0) at q = 0.1, the peak was 232 MiB at n = 300 and 2.9 GiB at n = 700 with the default, growing about as n^3.1. Keeping at most one sequence, it was 30 MiB and 63 MiB, at the same speed. To keep none, use `set_hypergeometric_cache_limit(0)` or `hypergeometric_cache = 0` in `[run]`. With one sequence kept, every completed run of `validation/dewangan_classes.py`, up to n = 2000, peaked below 0.5 GiB.
- **Parallelism.** It is available only through `workers` in configuration runs, using processes. `flint_threads` (default 1) sets FLINT's internal threads per worker; its effect has not been measured, since single transitions take milliseconds. Keep workers × flint_threads within the cores you want to use. There is no built-in memory governor or timeout; the hypergeometric cache limit above is the one memory setting.

## 10. Limitations

- **Physical model.** Hydrogenic, nonrelativistic, point nucleus, with no screening. High precision here does not mean physical accuracy beyond that model.
- **Inputs.** Only dimensionless ρ and q are accepted. There is no adapter from masses, Z or MeV, and no propagation of physical input uncertainty: the inputs are taken as exact nominal values.
- **Conventions.** Spherical harmonics have the Condon–Shortley phase. For odd l1 + l2 the aligned F is purely imaginary; programs that print a real number for such transitions print the coefficient of i. Programs that put the quantization axis perpendicular to q correspond to `form_factor_general` evaluated at θ = π/2.
- **Large n.** Runtime and memory grow polynomially with n, through rational numbers with many digits. Tested to n = 300, where a transition took at most 16 s and 310 MiB on the development machine (`validation/scaling.py`); longer decimal inputs for ρ and q cost more. Single transitions were run to n = 2000 on one core (`validation/dewangan_classes.py`): ns → (n+1)s took 12 min at n = 2000, and a general transition 22 min at n = 1000. At such n, set the hypergeometric cache limit to 0 (§9).
- **Platform.** Tested on Linux and Windows with Python 3.11–3.13 and python-flint 0.6–0.9 (0.7 or later on Python 3.13). Expected to work on macOS, where python-flint provides wheels, but not yet tested there.
- **Angles.** Evaluation at angles given as floats uses their binary values. Write multiples of π as strings such as `"pi/3"` to get them exactly.
- **Operator form factors.** The available operators are the momentum, r^k for k ≥ −1, and p²; the second-derivative tensor and higher derivatives are not provided (§7). The reductions use the nonrelativistic point-nucleus Schrödinger equation of each state, which is the model's own.

## Appendix: design choices for precision and performance

1. **Exact arithmetic instead of floating-point series.** The radial double sum alternates in sign. At small q and low l it cancels by up to 10²² at n = 50. The cause of the "n > 13" problem reported for earlier implementations is this cancellation. For rational ρ and q, every quantity in the sum is rational. The package therefore sums with FLINT rationals (`fmpq`) and never loses a digit. The validation measures what a double-precision sum of the same series would lose.
2. **The algebraic form.** 3j symbols and normalizations bring in square roots of ratios of factorials. These radicands are kept as prime exponents via Legendre's formula, so √(radicand) splits exactly into rational × √(squarefree) with no integer factoring. The only irrational factors left are √ρ and π^{1/2}. Square roots of distinct squarefree integers are linearly independent, so exact zeros are detected exactly.
3. **One rigorous rounding at the end.** Arb ball arithmetic evaluates the few square roots. Precision is raised automatically until the requested tolerance is met, and the printed decimal's own rounding is folded into the reported bound.
4. **The radial integral as moments.** The two Laguerre coefficient arrays are convolved once per pair of states. Each I_l then contracts these coefficients with the moments J_{l,s}. The moments' ₂F₁ factor, at a fixed l, satisfies an exact three-term recurrence in s (a Gegenbauer form of the hypergeometric function). There is no √q, and q = 0 is exact.
5. **Caching for final-state sweeps.** Laguerre coefficients, hypergeometric sequences and the (m-independent) radial integrals are cached on exact keys, and 3j symbols are memoized. Only the pieces the requested targets need are built. A sweep over final states recomputes only what changes.
6. **Parallelism by processes.** Transitions are independent and cost milliseconds. Parallelism is therefore applied over transitions with a process pool, not inside a calculation. FLINT's own threads (`flint_threads`) multiply with the workers, so budget workers × flint_threads against the cores you want to use.
7. **Operator form factors in the same framework.** The gradient produces radial functions that are still polynomials times an exponential, so the moments and their recurrence carry over. The recurrence extends one step down, to s = −1, where J_{l,−1} has a closed form. p² goes through the Schrödinger equation instead of a second differentiation, so it needs only the 1/r moments. The angular couplings are exact Clebsch–Gordan and Gaunt coefficients, cached across final states.
