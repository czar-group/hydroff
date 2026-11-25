# Example: bound pion → bound muon decay rate

`bound_decay.py` computes the rate at which a pion in a hydrogen-like pionic-helium state decays into a bound muonic-helium state, relative to the free π → μν width. It is an application of hydroff's form factors, including the gradient form factor, and is not part of the package itself. The physics, the derivation and the limitations are described in the accompanying paper.

## Model and formula

**Model:**

- hydrogen-like pion and muon states around a bare nucleus of charge Z = 2, with no electron;
- no radiative decay;
- nonrelativistic hydrogenic wave functions with a point nucleus;
- one set of kinematics for every channel, with binding energies neglected;
- rates normalized to the free width, averaged over m1 and summed over m2 and the muon spin.

**Operator.** The leading-order chiral Lagrangian, g (D_α φ_π) μ̄γ^α(1−γ₅)ν, is reduced with the bound muon's Dirac equation and expanded to first order in p/m_μ. For one channel (n1 l1) → (n2 l2):

| Result | Formula |
| --- | --- |
| Scalar | Γ/Γ_free = R·A |
| Scalar + vector | Γ/Γ_free = R·[(1 + P/m_μ)·A + (s/m_μ)·C] |

The quantities are:

- A = Σ_{m2} ⟨|F|²⟩, with F = ⟨f| e^{iq·r} |i⟩;
- C = Σ_{m2} Re⟨F* q̂·G⟩, with G = ⟨f| e^{iq·r} **p** |i⟩, **p** acting on the pion, in units ħ/a1;
- ⟨…⟩ is the average over the neutrino direction **n** = −q̂. Both sums are independent of m1, so each equals its m1 average;
- P = E_ν, and s = ħ/a1 = μ_π Zα;
- R = J (E_ν/p_free)², with the recoil Jacobian J = 1/(1 + E_ν/E_f) = (M_i − E_ν)/M_i, since E_f = M_i − E_ν.

**Kinematics.** The atoms are at rest and binding is neglected:

- E_ν = (M_i² − M_f²)/(2M_i), with M_i = M + m_π and M_f = M + m_μ;
- Q = E_ν M/(M + m_μ), ρ = μ_π/μ_μ and q = Q/s.

**Exact evaluation.** A and B = Σ_{m2} Re⟨F* W_{−1}⟩ are rational numbers. They are sums over l of 3j symbols squared times hydroff's radial integrals. C follows from them through an exact operator identity:

C = {[1/n1² − 1/(ρn2)² − q²] A + 2(1/ρ − 1) B}/(2q).

The tests check, exactly, that this route equals the sum of the full gradient form factor over m2, for several m1, and `validate.py` does the same for every block of the main result. With decimal inputs every quantity, R included, is rational, so the rates are exact rationals and the printed decimals are correctly rounded. The arithmetic adds no error; the model's limitations are discussed in the paper.

## Usage

Run from the package root, with hydroff installed:

```bash
python examples/decay_rate/bound_decay.py                                  # (17,16): n2 <= 20 and the 1s channel
python examples/decay_rate/bound_decay.py --initial 16 15 --n2 1-25        # another initial state and range
python examples/decay_rate/bound_decay.py --n2 1-10 --l2 0-2 --channel 2 1 --channel 3 0 --blocks
python examples/decay_rate/bound_decay.py --z 1 -o run.json                # other constants; full JSON output
python -m pytest -q examples/decay_rate                                     # tests (needs pytest and mpmath)
python examples/decay_rate/validate.py                                     # evidence, written to results/
```

| Option | Meaning |
| --- | --- |
| `--initial N1 L1` | The pion state (default 17 16) |
| `--n2` | Principal quantum numbers summed over: `1-20` (the default), `1,2,5`, `3`, or mixtures such as `1-5,10`. Repeated values count once |
| `--l2` | Orbital quantum numbers summed over, with the same syntax; `all` (the default) means every l2 < n2 |
| `--channel N2 L2` | A channel reported on its own row; repeat as needed. The default is the muon 1s. It need not lie in the summation range |
| `--blocks` | Also print every (n2, l2) block |
| `--z`, `--m-pi`, `--m-mu`, `--m-nucleus`, `--alpha` | Constants. Masses are in MeV and are read as exact decimals |
| `-o FILE` | The full result as JSON, including every block |

From Python, in this folder:

```python
import bound_decay as bd
result = bd.compute(n1=17, l1=16, n2_values=range(1, 21), l2_values=None, channels=[(1, 0)])
block = bd.block(17, 16, 1, 0, bd.kinematics())   # exact A, B and C for one channel
```

## Files

| File | Content |
| --- | --- |
| `bound_decay.py` | The calculation and the command-line interface |
| `test_bound_decay.py` | Tests: hydroff m2 sums for several m1; the identity route against the direct gradient route; the circular → 1s closed forms; the (16,15) → 1s benchmark of 1.4782; independent (17,16) → 1s values to 18 digits; kinematics; repeated values, iterators and forbidden masses; options and output |
| `validate.py` | Every block of the main result checked by the direct route, and the convergence in the n2 cutoff; writes `results/` |
