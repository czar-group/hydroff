# hydroff

hydroff computes discrete-to-discrete atomic form factors of hydrogen-like atoms,

F = ∫ d³r φ*_{n2 l2 m2}(r; a2) e^{i q·r} φ_{n1 l1 m1}(r; a1),

for any initial and final states and **different initial and final Bohr radii**, as needed when the orbiting particle changes in a decay (for example a bound pion decaying to a bound muon) or the nuclear charge changes suddenly.

- **Exact arithmetic.** For rational ρ = a2/a1 and q, every sum is evaluated exactly. The cancellation that limits floating-point evaluations at large principal quantum numbers does not arise.
- **Rigorous error bounds.** Every printed value carries a rigorous bound, from Arb ball arithmetic, and exact zeros (selection rules) are proven, not just small.
- **General directions.** F for q along the quantization axis (the default), or for any direction as an exact spherical-harmonic expansion.
- **Operator form factors.** The same overlaps with the momentum operator (the gradient form factor), with r^k for integers k ≥ −1, and with p².

## Installation

hydroff needs Python ≥ 3.11 and [python-flint](https://github.com/flintlib/python-flint) ≥ 0.6, which provides FLINT and Arb; pip installs python-flint as well. hydroff comes in two forms, and pip installs either:

- **the wheel** `hydroff-<version>-py3-none-any.whl`, attached to each release on the [releases page](https://github.com/czar-group/hydroff/releases): the package alone;
- **the source**: a release's "Source code" zip, a clone of this repository, or the CPC Program Library archive. It adds the manual, the examples, the tests and the validation scripts.

On Linux, macOS and WSL, install hydroff into a virtual environment in your home folder, which then works from any folder. Recent Linux distributions and Homebrew's Python refuse `pip install` into the system Python ("externally-managed-environment").

1. In a terminal, create the environment, once:

   ```bash
   python3 -m venv ~/hydroff-env
   ```

2. Go with `cd` to the folder of your download, and install hydroff into the environment, once. Use only the block for the form you have.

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

3. In every new terminal, switch to the environment again before using hydroff; running this when it is already active changes nothing:

   ```bash
   source ~/hydroff-env/bin/activate
   ```

If you already have a virtual or conda environment, activate it as usual and run only the `pip install` line of your block (in an environment made with uv, `uv pip install`).

On Windows, with Python from python.org, `py -m pip install hydroff-1.0.0-py3-none-any.whl` (or its link) (for the source, `py -m pip install .` inside its folder) is enough; then type `py` for `python` and `py -m hydroff` for `hydroff`.

[Manual §2](docs/manual.md#2-installation) explains each step, what to do in a new terminal, how to run Python code and the examples, and how to update or remove hydroff.

hydroff is tested on Linux and Windows with Python 3.11 to 3.13 and python-flint 0.6 to 0.9. It is expected to work on macOS, where python-flint provides wheels, but has not yet been tested there.

## Quick start

Lengths are in units of the initial Bohr radius a1; ρ = a2/a1, and q = |Q| a1/ħ. Pass ρ and q as strings to keep decimals exact. To try the code, save it in a file such as `first.py` and run `python first.py` with the environment active (`source ~/hydroff-env/bin/activate`), or type `python` and paste it at the `>>>` prompt.

```python
import hydroff

# F with q along the quantization axis (the default target): 3d (m=1) -> 2p (m=1)
res = hydroff.compute(initial=(3, 2, 1), final=(2, 1, 1), rho="1.31", q="2")
print(res.form_factor_aligned)        # 1.04168589902e-3j (|error| <= 1.1e-15)

# General direction: F(theta, phi) = sum_l C_l Y_{l m}(theta, phi), with m = m1 - m2
res = hydroff.compute((3, 2, 1), (2, 1, 0), "1.31", "2", targets=["form_factor_general"])
print(res.form_factor_general.evaluate(theta="pi/3", phi="0.25"))

# Operator form factors, at the same direction
g = hydroff.gradient_form_factor((3, 2, 1), (2, 1, 1), "1.31", "2")         # <f| e^{iq.r} p |i>
w = hydroff.radial_power_form_factor((3, 2, 1), (2, 1, 1), "1.31", "2", k=-1)  # <f| e^{iq.r} r^-1 |i>
t = hydroff.kinetic_form_factor((3, 2, 1), (2, 1, 1), "1.31", "2")         # <f| e^{iq.r} p^2 |i>
for axis, value in g.evaluate(theta="pi/3", phi="0.25").items():
    print("G", axis, value)
print("W_-1", w.evaluate(theta="pi/3", phi="0.25"))
print("T", t.evaluate(theta="pi/3", phi="0.25"))
```

Batch runs use a configuration file, in any folder; the source has a sample:

```bash
hydroff examples/run.toml -o run.json
```

## Documentation

- [docs/manual.md](docs/manual.md): usage, accuracy and error bounds, configuration files, performance and limitations.
- [examples/](examples/): runnable examples, including an application to the decay of a bound pion into a bound muon.
- [validation/](validation/): the scripts behind the validation evidence.

## Citing

A paper describing hydroff, "hydroff: exact evaluation of hydrogenic atomic form factors with unequal masses", is in preparation.

## License

MIT; see [LICENSE](LICENSE).
