# Validation evidence for hydroff

Run each script from `hydroff/` with the project interpreter, for example `python validation/domain_matrix.py`. Outputs go to `results/v<version>/`. hydroff 1.0.0, the first public release, differs from 0.5.0 only in documentation, comments, test names and package metadata, so the results stored for 0.5.0 hold for it. The evidence behind the paper's Section 4 was rerun with 1.0.0 and is in `results/v1.0.0/`; every computed value equals the earlier one, and only run times differ. All five together take about 100 s on the development machine.

| Script | Establishes | Output |
| --- | --- | --- |
| `earlier_program_comparison.py` | Agreement with the values printed by an earlier double-precision program of some of the authors (`tests/earlier_reference.py`): a signed listing and two tables of \|F\| | `earlier_program_comparison.json` (`paper_comparison.json` in `v0.1.0`-`v0.3.0`) |
| `compare_independent.py` | Agreement with Codex's independent numerical integration of Eq. (1) of the paper for 10 general-direction cases | `compare_independent.json` |
| `domain_matrix.py` | Rigorous targets met, θ = 0 and state-swap consistency over the primary domain and parameter stress ranges; exhaustive aligned pairs n ≤ 10; the pionic-helium sweep; exact orthonormality; agreement between 10 and 50 digits | `domain_matrix.json` |
| `large_n.py` | Cancellation in the paper's series, and the error of a double-precision sum, up to n = 100; exact runtimes | `large_n.json` |
| `performance.py` | Single-transition and sweep timings, parallel scaling, peak memory | `performance.json` |
| `fixed_precision.py` | The same series summed at fixed precision (16 to 100 digits): error against the exact value, and the cancellation | `fixed_precision.json` |
| `scaling.py` | Cost against n (to about 300), against the digits of ρ and q, and against FLINT threads; each case in a fresh process | `scaling_n.json`, `scaling_digits.json`, `scaling_threads.json` |
| `dewangan_table15.py` | Dewangan's exact 1s → n's form factors (Phys. Rep. 511, 1 (2012), Table 15), n' up to 500 | `dewangan_table15.json` |
| `dewangan_classes.py` | Cost to n = 2000 for the classes Dewangan evaluated (ns → n's, circular → circular, the spherical components of parabolic transitions) and for general nlm → n'l'm'; every case in a fresh process with its own memory cap and timeout (`pilot`: serial, small n; `main`: a worker pool) | `dewangan_classes_pilot.json`, `dewangan_classes.json` |
| `dewangan_classes_summary.py` | Power-law fits of those costs and extrapolations to n = 2000 where a case was not run | `dewangan_classes_summary.json` |
| `../benchmarks/compare_codes.py` | Accuracy and speed against DIFOFA and MuMuPy on the same machine and transitions | `benchmark_accuracy.json`, `benchmark_timing.json` |
| `digits_scaling.py` | Cost of 10 to 10,000 significant digits with other inputs fixed; target met and consistency across digit counts | `digits_scaling.json` |
| `operators.py` | Operator form factors (0.3.0): exact identities G_final = G + qF and T_final = T + 2q·G + q²F for all pairs n ≤ 5 at five (ρ, q) points and stress cases to n = 30; an analytic circular → 1s benchmark; Cartesian evaluation status; timings and a 1,496-state sweep | `operators.json` |
| `compare_independent_operators.py` | Agreement of F, G, G_final, W_−1, W_2, T and T_final with Codex's independent numerical integration (12 cases, 132 values) | `compare_independent_operators.json` |
| `compare_independent_highn.py` | Agreement with Codex's independent contour-quadrature reference for five transitions with n = 25–50, including a 10²⁰ cancellation | `compare_independent_highn.json` |
| `zeff_bracket.py` | Illustration for the decay-rate stage: the sudden-approximation probability that the muon stays bound (n2 ≤ 25), for Z_eff = 2 and Z_eff = 1 | `zeff_bracket.json` |

`independent_codex_operators/` is Codex's reference for the operator form factors; it differentiates explicit Cartesian wave functions and uses neither the Schrödinger equation nor integration by parts.

`independent_codex_highn/` is Codex's high-n reference (unexpanded Laguerre recurrences, a rotated radial contour, direct angular quadrature, at 100–180 digits), written without consulting the package code.

`independent_codex/` is Codex's reference calculation. It uses only mpmath, does not import hydroff, and was written before Codex read the package; see its README.

What these results mean is discussed in the accompanying paper. "Codex" is the OpenAI Codex agent. It computed the three independent references by methods that share no code with the package: the first before it had seen the package code, the later ones without consulting it.

On November 25, 2026, before the public release, the timings of the earlier program (the entry `paper_30_benchmark`) were removed from `performance.json` in `results/v0.1.0` to `v0.3.0`; nothing else in them changed. The comparison of `paper_comparison.json` in those folders is the one described above for `earlier_program_comparison.py`; its "Table 1" and "Table A.2" are the two tables of the write-up, and its "appendix_a" the listing.
