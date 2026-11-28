# How Many Qubits Reveal Non-Markovianity under Shared Resetting?

Numerical reproducibility companion by Pritam Roy. The three-main-figure, six-supplemental-section manuscript is accompanied by eight executable Jupyter notebooks containing all 16 original Python sources. Numerical algorithms and publication figures are preserved.

## Quick start

Python 3.11 or newer:

```bash
python -m venv .venv
source .venv/bin/activate  # Windows: .venv\Scripts\activate
python -m pip install -r requirements.txt
python -m pip install jupyterlab
jupyter lab
```

Open [00_reproduce_all.ipynb](notebooks/00_reproduce_all.ipynb) and select **Run All**. Set `FULL = True` in the reproduction cell to recompute all 48 detection thresholds, all 13 half-resolution points and the degree-2048 moderate-resetting calculation. Default mode uses archived scans, checks representative points and regenerates all seven PDF panels. No GPU or quantum hardware is required. For predictable runtime set `OPENBLAS_NUM_THREADS=1`.

Every notebook can run independently from the repository root or `notebooks/`. Its setup cell exports the tagged canonical source cells to ignored local Python helpers; the actual source is visible in the notebook. Save edits before running setup and restart the kernel after changing shared code. Generated `.py` files are not tracked; do not commit them.

## Notebook-to-manuscript correspondence

| Notebook | Manuscript result | Output |
| --- | --- | --- |
| [00 Reproduce all](notebooks/00_reproduce_all.ipynb) | All results; shared publication style and reproduction driver | All seven vector PDFs and regression checks |
| [01 Clock and Choi rate](notebooks/01_clock_and_choi.ipynb) | Proposition 1, Eq. (7), exact scalar Kummer modes; S1 | Fig. 1(a,b) |
| [02 BLP equivalence](notebooks/02_blp_equivalence.ipynb) | Proposition 2, fixed equal-prior input pair; S2 | Fig. 3; 8×8 density matrices and trace-distance series |
| [03 Sharp detecting size](notebooks/03_sharp_detecting_size.ipynb) | Theorem 1, Eq. (12), conditional Toeplitz test, interval Kummer/LDL signs; S3 | Fig. 2(a); 48 detecting thresholds; also Fig. S2 plotting |
| [04 Limiting rate and resolution](notebooks/04_rate_and_resolution.ipynb) | Theorem 2, Eqs. (15)–(17), Green quantiles and Fejér estimates; S4 | Fig. 2(b), Fig. S2; 13 half-resolution crossings and moderate rates |
| [05 Dissipative dynamics](notebooks/05_dissipative_dynamics.ipynb) | Theorem S1, Propositions S1–S2; S5 | Fig. S1; thermal, dephasing, Pauli and noncommuting examples |
| [06 Experimental reconstruction](notebooks/06_experimental_reconstruction.ipynb) | Eqs. (22)–(23), two settings, shot budgets, imperfect sharing; S6 | Seeded simulation, finite-step Choi eigenvalue, partial-transpose diagnostics |
| [07 Numerical validation](notebooks/07_numerical_validation.ipynb) | Independent numerical and interval checks; S6 | Eight regression tests and validation reports |

## Figure index

| Figure | Notebook | Generated file |
| --- | --- | --- |
| Fig. 1(a), historical clock | 01 | `figures/shared_clock_schematic_revised.pdf` |
| Fig. 1(b), signed phase density | 01 | `figures/signed_intermediate_phase_law.pdf` |
| Fig. 2(a), first detection | 03 | `figures/detection_depth.pdf` |
| Fig. 2(b), half-resolution scaling | 04 | `figures/rate_resolution.pdf` |
| Fig. 3, three-qubit activation | 02 | `figures/figure_collective_activation.pdf` |
| Fig. S1, dissipative witnesses | 05 | `figures/mixed_witness.pdf` |
| Fig. S2, moderate rates | 03, 04 | `figures/moderate_rate_resolution.pdf` |

## Source code index

The names below are generated local helper filenames, not separately tracked scripts. Each implementation is a visible source cell in the indicated notebook.

| Code | Notebook | Purpose |
| --- | --- | --- |
| `figure_style.py` | [00](notebooks/00_reproduce_all.ipynb) | Common publication style. All seven vector-PDF panels: 3.42 × 3.00 inch canvas, aligned axes, bold labels and legends. This file changes presentation only. |
| `reproduce.py` | [00](notebooks/00_reproduce_all.ipynb) | Reproduction driver. Regenerates the seven manuscript figure panels. Full mode additionally recomputes all 48 detecting thresholds, 13 half-resolution crossings and the 2048-mode moderate-resetting scan. |
| `resetting.py` | [01](notebooks/01_clock_and_choi.ipynb) | Numerical core. Exact scalar Kummer modes; Fourier harmonics; compressed conditional Choi matrix; high-precision LDL pivots; Green-function geometry; Fejér reference; finite-step test; dissipative diagnostics. |
| `plot_protocol.py` | [01](notebooks/01_clock_and_choi.ipynb) | Fig. 1: clock schematic and signed phase density. Produces Fig. 1(a) shared_clock_schematic_revised.pdf and Fig. 1(b) signed_intermediate_phase_law.pdf. |
| `blp_witness.py` | [02](notebooks/02_blp_equivalence.ipynb) | Fixed-pair BLP witness and Fig. 3. Constructs the traceless operator X, its positive and negative parts, the two orthogonal initial states, RHP rates and trace-distance gain. Saves the 8×8 density matrices and time-series data. |
| `certify_pivots.py` | [03](notebooks/03_sharp_detecting_size.ipynb) | Outward-rounded interval certification. Kummer-series remainder enclosures and interval LDL pivots certify positive leading blocks and a negative final pivot. The four representative checks include the strong-resetting Fig. 3 example. |
| `plot_results.py` | [03](notebooks/03_sharp_detecting_size.ipynb) | Fig. 2(a) and Fig. S2. 48 detecting sizes and analytic slopes, no fit. Fig. S2: moderate-resetting rates divided by the degree-2048 Fejér reference, not the exact limiting rate. |
| `resolution_scan.py` | [04](notebooks/04_rate_and_resolution.ipynb) | Six-decade half-resolution scan. h=2.5, eta from 1e-3 to 1e-9; 13 points. Crossings against the lower/leading/upper reference distinguish numerical uncertainty from the analytic reference enclosure. |
| `moderate.py` | [04](notebooks/04_rate_and_resolution.ipynb) | Moderate-resetting rate scan and Fejér estimates. h=2; eta=0.1,0.2,0.3; N up to 512; M=512,1024,2048. Also recomputes the finite-step signal and conservative shot budget. |
| `plot_half_resolution.py` | [04](notebooks/04_rate_and_resolution.ipynb) | Fig. 2(b): logarithmic resolution. Plots all 13 half-resolution points with reference-bound ranges and the analytic detection/converse slopes. |
| `plot_dissipation.py` | [05](notebooks/05_dissipative_dynamics.ipynb) | Fig. S1: aligned dissipative witnesses. Thermal relaxation (two probes) and pure dephasing (three probes); computes lower bounds using exact scalar modes, not digitised data. |
| `experiment.py` | [06](notebooks/06_experimental_reconstruction.ipynb) | Two-configuration reconstruction. Seeded historical-clock endpoint simulator, Chebyshev reconstruction of phase harmonics from X/Y correlations. |
| `clock_mismatch.py` | [06](notebooks/06_experimental_reconstruction.ipynb) | Independent phase-diffusion and input-state diagnostics. Evaluates finite-step Choi eigenvalues and fixed-pair trace-distance gain with independent Gaussian phase diffusion of variance 2 gamma t per probe. Reports partial-transpose eigenvalues for the two BLP input states. |
| `validate.py` | [07](notebooks/07_numerical_validation.ipynb) | Independent high-precision checks. Two-precision detection checks, moderate-resetting rates, Green quantiles and finite-step shot budgets. |
| `tests/test_results.py` | [07](notebooks/07_numerical_validation.ipynb) | Five core regression tests. Thresholds/rates, extreme weak resetting, rate resolution, dissipative examples, correlation reconstruction. |
| `tests/test_review_revision.py` | [07](notebooks/07_numerical_validation.ipynb) | Three additional regression tests. Interval signs for moderate/strong examples, numerical half-resolution crossings, and clock-mismatch data. |

## Numerical conventions and limitations

- Unless stated otherwise, t=1, eta=rt, h=omega*t. `rhp_over_r` returns g_N/r; `general_rate` returns the physical rate at the supplied time.
- The 48 detecting sizes and four moderate/strong checks use outward-rounded Kummer/LDL arithmetic. Half-resolution spectral crossings remain numerical with analytical reference bounds, not interval-certified.
- Degree-2048 Fejér grid estimates are numerical lower estimates of the continuum rate, not exact limiting rates or certified enclosures. Fig. 2(b) uses separate analytical reference bounds.
- The general GKSL diagnostic is limited to small registers with a reasonably conditioned diagonalizable generator. The asymptotic theorems are established by the manuscript proofs, not the finite numerical examples.
- The fixed BLP pair has entangled inputs; the channel does not entangle fully separable inputs. The two-setting reconstruction uses product inputs. Shot budgets are sufficient model-dependent estimates, not optimal sample complexity. No hardware data are included.

`data/` contains archived numerical data; extra datasets are generated locally. `figures/` contains generated vector PDFs. `CITATION.cff` records citation metadata. No licence has been chosen on the author's behalf, and a DOI requires an external archival deposit.

## Automated verification

GitHub Actions executes all eight notebooks in quick mode, checks the seven figure outputs and saves the executed notebooks and figures as workflow artifacts. Notebook 07 runs the same regression checks. For local headless execution:

```bash
jupyter execute notebooks/01_clock_and_choi.ipynb
```
