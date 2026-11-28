# How Many Qubits Reveal Non-Markovianity under Shared Resetting?

Numerical reproducibility companion to the manuscript by Pritam Roy. The code follows the three-main-figure, six-Supplemental-section manuscript of the Letter. It uses the exact Kummer solution for the uniform-memory clock, not simulated trajectories for the main numerical results.

## Quick start

Python 3.11 or newer (the local validation used the versions in `environment-tested.txt`).

```bash
python -m venv .venv
source .venv/bin/activate   # Windows: .venv\Scripts\activate
python -m pip install -r requirements.txt
python -m pytest -q
python reproduce.py
```

Run `python reproduce.py --full` to recompute the entire moderate-resetting resolution dataset through N=512 and M=2048 and enclose every detection threshold with outward-rounded Kummer/LDL arithmetic and recompute the 13 half-resolution points, in addition to regenerating all figures. No external data service or GPU is required. The full run uses dense Hermitian diagonalisation and can be slower than the quick run. For predictable runtime, set `OPENBLAS_NUM_THREADS=1` if applicable.

## Notebooks and connection to the manuscript

| Notebook | Results / figure |
| --- | --- |
| `01_clock_and_choi.ipynb` | S1: Kummer modes, normalised Choi rate, marginal hierarchy, Fig. 1(a) |
| `02_blp_equivalence.ipynb` | S2: fixed orthogonal state pair, RHP and BLP activation, Fig. 3 |
| `03_sharp_detecting_size.ipynb` | S3: signed first-order density, Green-function coefficient, LDL detection, Fig. 1(b) and Fig. 2(a) |
| `04_rate_and_resolution.ipynb` | S4: half-resolution scan, analytic reference bounds, Fejer lower estimates and quantile coefficients, Fig. 2(b) |
| `05_dissipative_dynamics.ipynb` | S5: thermal, amplitude-damping and Pauli examples, exact mixed witnesses and small-register noncommuting diagnostics |
| `06_experimental_reconstruction.ipynb` | S6: two-configuration reconstruction, seeded endpoint sampling, finite-interval Choi negativity, conservative shot budgets |

Open the notebooks in Jupyter or VS Code. Each can be executed from the repository root or its own `notebooks/` directory. Notebooks use a common numerical module (`resetting.py`) rather than duplicating the algorithms. `experiment.py` implements a seeded historical-clock simulator and the two-configuration Chebyshev reconstruction. The plotting scripts and full computation are available independently of Jupyter.

## Files and provenance

- `data/`: archived threshold data and moderate-resetting rates (CSV and JSON). Running `reproduce.py` generates the fixed 8×8 input-state density matrices, time-dependent RHP and trace-distance data, dissipative witness curves, and validation reports. `validation.json` describes the BLP calculation; `recomputed_validation.json` records the independent threshold checks.
- `figures/`: seven figure panels generated directly from code. The BLP and mixed-witness plots are regenerated from formulas, not digitised curves. Generated binary outputs and notebook execution outputs are not committed; the scripts recreate them locally.
- `reproduce.py`: one-command reproduction; `validate.py --full`: all 48 threshold comparisons; `tests/`: regression checks; `.github/workflows/verify.yml`: GitHub Actions smoke tests.
- `CITATION.cff`: citation metadata for the manuscript companion. Add the final article DOI and repository release information after publication.

## Numerical conventions and limits

Set t=1 unless otherwise stated, eta=rt, h=omega*t. `rhp_over_r` returns g_N/r; `general_rate` returns the physical RHP rate for the supplied time. Detection thresholds use arbitrary-precision LDL pivots, not a floating-point tolerance on a tiny RHP rate. The script `certify_pivots.py --all` encloses all 48 threshold signs and the strong-resetting example using outward-rounded Kummer/LDL intervals. Half-resolution crossings are numerical diagonalisation with analytical bounds on the limiting reference, not interval-certified spectral crossings. Rates near machine precision are not evidence for strict positivity. The degree-M Fejer estimates approximate the continuum lower bound by a Fourier grid and are not exact limiting rates or certified numerical enclosures. The supplemental moderate-resetting fractions use that finite-degree reference. The main half-resolution scan uses explicit total-variation reference bounds instead.

The general GKSL diagnostic is limited to small registers with a diagonalizable, reasonably conditioned local generator. It illustrates the analytical dissipative bounds; it does not prove the universal statements or the asymptotic stability theorem. The latter, the exact leading logarithmic coefficient, the absence of all harmonic revivals in the weak regime and the limiting-rate identities are analytical results proved in the manuscript. The shot budgets are sufficient model-dependent estimates, not optimal sample complexity. No experimental hardware data are included.

This package does not include an open-source licence chosen on the author's behalf. The author can add a licence and archive the repository release with a DOI when ready.

## Final numerical additions

- `resolution_scan.py`, `data/half_resolution.csv`, `plot_half_resolution.py`: six-decade half-resolution scan at h=2.5.
- `certify_pivots.py --all`: 48 threshold signs and four moderate/strong checks with explicit Kummer-series remainder bounds.
- `clock_mismatch.py`: independent phase diffusion and partial-transpose diagnostics of the fixed BLP pair.
- `python reproduce.py --full`: all seven figure panels. The repository is citable by its versioned commit URL; a Zenodo DOI can be added after the archive is deposited.

## Uniform publication figures

The shared `figure_style.py` module standardises the seven publication panels to a 3.42 × 3.00 inch vector-PDF canvas, aligned quantitative axes, and bold axis labels, tick labels, mathematical legends and annotations. Run `python reproduce.py` to regenerate the styled figures. The scientific results and numerical datasets remain unchanged from the preceding revision.
