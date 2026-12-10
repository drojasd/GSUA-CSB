# Changelog

## 0.5.1 (Python) — 2026-12-10

Patch from two friction reports (the digital-twin "OIKOS" project). MATLAB toolbox unchanged (1.19.1).

### Fixed

- **A `UserFunctionModel` whose function returns a 1-D array of length `len(output_names)` (with more
  than one output) was read as one output sampled at that many points,** silently making output
  selection and the `output_index` argument a no-op — `sensitivity_analysis(..., output_index=i)`
  returned identical indices for every output (an undetected error in a downstream project for
  months). `Model.evaluate` now raises a clear `ValueError` explaining the ambiguity and the
  expected `(n_outputs, n_points)` shape (e.g. `(n, 1)` for one scalar per output).

### New

- **`IdentifiabilityResult.n_kept`** — the number of estimates that fed the final statistics
  (`estimates_used.shape[0]`), after cost filtering, dominant-cluster restriction and outlier
  removal. Below `min_corr_n` the correlation is undefined and `correlation_reliable` is `False`
  (already warned since 0.5.0). The `cost_rtol` docstring now notes that noiseless synthetic data
  often keeps too few runs under the default 10% window — prefer `cost_method="gap"` or a larger
  `cost_rtol` there.

## 1.19.1 (MATLAB) — 2026-11-15

Patch: an example still used the pre-v1.18 `margin` convention, plus citation and provenance
metadata. The Python package is unchanged (0.5.0).

### Fixed

- **`Examples/sir_symbolic.m` passed the pre-v1.18 offset `margin` to `gsua_likelihood`.** It used
  `1.1` (the old "10%") in both profile-likelihood calls; since v1.18 that means 110% noise and
  raises a `MarginConvention` warning. It now passes `0.1`, and the comment that explained the old
  offset is corrected. The rendered example pages (`docs/examples/*-matlab.html`) are regenerated.
- **Example notebooks described the old MATLAB convention.** `python/examples/pk_user_defined.ipynb`
  and `sir_symbolic.ipynb` said MATLAB "offsets margin by one" (`1.08`/`1.1`); the text now states
  the shared raw convention. Code and results are unchanged; the re-executed pages
  (`docs/examples/*-python.html`) differ only in the 4th decimal of two correlations, from library
  changes since they were last rendered (2026-09-08).

### New

- **`CITATION.cff`** (CFF 1.2.0): GitHub's "Cite this repository" and the metadata Zenodo uses when
  it archives a release.
- **Provenance registry** `pipelines/provenance.json` (which generator renders the user guide, the
  example and course pages and their figures, and table 3.5 of the methods paper), and
  `PRODUCES`/`INPUTS`/`OUTPUTS` headers in `python/paper_experiments/*.py`.

## 1.19.0 (MATLAB) / 0.5.0 (Python) — 2026-11-14

Shapley effects, a documented answer to "STi > 1", a working MATLAB OAT, and smaller fixes.
Back-compatible: no working method changes its results. MATLAB and Python, tests in both.

### New

- **Shapley effects — `gsua_sa(M,T,'SensMethod','Shapley')`** (Python:
  `sensitivity_analysis(..., method="shapley")`). Shares the output variance among the factors,
  splitting each interaction fairly between the factors involved (Owen 2014; Song, Nelson & Staum
  2016): the effects sum to 1, satisfy `Si <= Sh <= STi` for independent factors, and — unlike Sobol'
  indices — remain meaningful for **dependent** factors (correlated or structurally coupled, e.g.
  `R0 = beta*S0/gamma`). Two estimators via `'ShapleyType'`:
  - `'Independent'` (default): nested Monte Carlo over permutations (Song, Nelson & Staum 2016),
    factors drawn from their marginals as `gsua_dmatrix` does; `N + m*(Np-1)*No*Ni` simulations
    (`'ShapleyPerm'`/`'ShapleyNo'`/`'ShapleyNi'`, defaults `N`/1/3; every permutation used equally
    often when `Np! <= m`).
  - `'Given'`: nearest-neighbour estimator on a JOINT sample (Broto, Bachoc & Depecker 2020) — the
    rows of `M` or a `'Pool'` ensemble such as `Tia.Est` — keeping its dependence; one simulation per
    distinct vector (`'ShapleyK'`, default 3). With an accepted-estimate ensemble it measures
    sensitivity inside the identified region.

  Results go to `T.Sh` (indices of the cost `J`) and `T.Sh_vec` (`Np x Nd x nSeries`, indices of `Y`
  at each time; Python `Sh`/`Sh_vec`), and plot with the existing `gsua_plot`/`plot_sensitivity_*`
  calls. Validated against analytic values: Ishigami `[0.4358 0.4424 0.1218]` (both estimators), and
  `y = x1 + 2*x2` with `corr = 0.5` → `[0.3393 0.6607]` with `'Given'`. Tests:
  `tests/gsuaShapleyTest.m`, `python/tests/test_sensitivity.py`.
- `references/metodos_sa.md` in the `playbook-gsua-csb` package: what each SA method estimates and
  when to use it.

### Documented (no behaviour change)

- **Estimated indices outside [0,1].** A Monte Carlo estimate of `STi` can exceed 1 (and `Si` can be
  negative) at small `N`; that is estimator noise, not an implementation error, and is deliberately
  not clipped. On Ishigami at `N = 64`: 25% of `'Saltelli'`, 9% of `'Sobol'`, 6% of `'Jansen'` and 0%
  of the default `'Xiao'` runs gave some `STi > 1`; all vanish as `N` grows. Judge `N` with
  `sum(Si)/sum(abs(Si))`. (`gsua_sa` help, user guide §4, Python docstring/USERGUIDE.)
- **What each estimator measures.** `'Xiao'` with `'xAlpha',2` coincides with the Jansen
  (variance-based) index; the default `xAlpha = 1` is a moment-independent index that can rank
  factors differently. `'Saltelli'`'s `Si_vec`/`STi_vec` score the squared-deviation field
  `(Y-ynom).^2`, not `Y` (verified: they converge to the indices of that field). The default and the
  method name are kept, since changing either would alter existing results.

### Fixed

- **`gsua_sa` `'SensMethod','OAT'` works again (MATLAB).** In the single-objective path it passed the
  single column `M(:,i)` to the model, so every evaluation failed (left as zeros, with a
  "FailedSimulations" warning) and the call then crashed on an undefined `STi_vec`. It now varies
  factor `i` over its sampled values with the others at `T.Nominal` — the definition the Python port
  already used — and matches Python to rounding on the same design matrix. `Si` is each factor's
  share of the summed OAT variance of the cost, `STi` that variance; OAT writes no `Si_vec`/`STi_vec`.
  Test: `tests/gsuaSaOatTest.m`.
- **`J` from OAT is the per-run cost in both languages.** Python `"oat"` returned the per-parameter
  OAT variances in `SensitivityResult.J`, contrary to its docstring; it now returns the cost of the
  base sample (one value per row of `Y`), like every other method and like MATLAB.
- **README citation DOI.** The Zenodo DOI was malformed (`10.5755281/...`); it is
  `10.5281/zenodo.3383316`.
- **`gsua_sa` method names are case-insensitive** (`'shapley'`, `'xiao'` now select the method instead
  of falling through to "Give the right name").
- **`gsua_pe` orients `ydata` for every solver.** The gradient default `fmincon` and the
  metaheuristics did not auto-transpose `ydata` the way `lsqc`/`lsqn` do, so a single-output `ydata`
  passed as a column (`len x 1`) was read as `len` one-point outputs and crashed `gsua_costf` with an
  opaque `MATLAB:badsubscript` ("Every estimation failed"). `gsua_pe` now orients `ydata` to
  outputs×time up front (matching `gsua_noisefloor`/`gsua_bootstrap`), so a row and a column give the
  same result with any solver. Test: `tests/gsuaPeYdataOrientTest.m`.

## 1.18.0 (MATLAB) / 0.4.0 (Python) — 2026-11-05

User-defined multi-output models, `gsua_pe` robustness, and a unified `margin` convention. MATLAB
and Python, tests in both. Found while calibrating a user-defined model that returns a matrix of
output series.

### ⚠ Breaking

- **Unified `margin` convention (estimation/likelihood path).** `margin` is the RAW relative noise
  in `gsua_pe`/`gsua_costf`/`gsua_likelihood` and the Python port (`0.1 = 10%`). **`gsua_likelihood`
  changed**: it previously took the value offset by one (`1.08` meant 8%); pass the raw fraction now
  (`0.08`). A value `>= 1` raises a `MarginConvention` warning. (`profile_likelihood` in Python was
  already raw; it gained the same warning.) NOTE: `gsua_covmetric`/`gsua_rcostf`/`gsua_costfMulti`
  keep a dual-mode band convention — a value `< 1` is the same raw fraction (so `0.1` = 10% there
  too, agreeing with `gsua_pe`), while a value `>= 1` is read as already `1+fraction`. The raw
  convention applies to the estimation/likelihood path, not to those three band helpers.

### New

- **Matrix-output user models (Kind 6).** A one-argument user function that returns an
  `[nSeries x nSteps]` matrix now flows through `gsua_ua`/`gsua_sa`/`gsua_pe`/`gsua_dia` without a
  scalar adapter (it used to crash `gsua_pardeval` with an opaque `parfor` assignment error). The
  output shape is discovered from the nominal run (or an explicit `'output_size'`), and
  `gsua_ua`/`gsua_sa` carry a native series dimension. New example `Examples/twoScaleUserModel.m`.
- **Per-series time-dependent sensitivity.** `gsua_sa` returns `Si_vec`/`STi_vec` of shape
  `(Np x Nd x nSeries)` for a multi-series model (single-series results are unchanged, bit-for-bit).
  The former depth-based multi-output scalarization is now opt-in via `'multiObjective',true`. (Python
  `sensitivity_analysis(..., output_index=None)` returns one result per series.)
- **`gsua_fullpars(T, freeValues)`** — reinsert fixed factors into a free-parameter vector, returning
  the full ordered vector + names. (Python: `Model.full_params`.)
- **Per-row bootstrap noise.** `gsua_bootstrap`'s `'noise'` accepts a per-row cellstr (e.g.
  `{'quasipoisson','none'}`), with new `'gaussian'` and `'none'` models, so a joint count+fraction fit
  no longer draws count noise (and zeros) on a 0-1 fraction row. (Python: a `noise` list.)
- **`gsua_pe` records its starts.** `T.IP<solver>` (the initial point actually used per estimate,
  sorted with the results) and the `Retries<solver>` custom property (silent-restart count), so the
  retry-from-a-random-point behaviour is traceable. (Python: `PEResult.initial_points`.)
- **Clustering-not-evaluated flag.** `gsua_ia`/`gsua_dia` `clusterInfo` gains `ClusterRequested`,
  `ClusteringEvaluated` and `Note`, so "cluster=true but <3 runs" is visible in the result, not only a
  warning. (Python: `ClusterInfo.clustering_evaluated` / `.note`.)

### Changed

- **Automatic parameter scaling.** For the gradient solvers (`fmincon`/`lsqc`/`lsqn`), `gsua_pe` now
  fills `TypicalX` with the nominal factor magnitudes when the caller hasn't set it, so factors
  spanning many orders of magnitude are scaled sanely. (Python `least_squares` defaults to
  `x_scale='jac'`.)
- `gsua_ua` defaults `xdata` to the nominal output length for matrix user models (was a single point).

### Fixed

- **Zero cost-scale guard.** An all-zero or constant data row (e.g. a fraction row drawn to zeros)
  used to give `gsua_costf` a zero regulator and make `fmincon` fail "objective undefined at initial
  point" 100 times without naming the row. `gsua_pe`/`gsua_costf` now exclude such a row with a
  single `ZeroRegulator` warning. (Python `costf`/`rcostf` guard the same.)

> Note: item 2 from the report (undocumented `gsua_pe` defaults, `save=true`) was already addressed
> in v1.15 — `margin`/`alpha`/`save`/`timer` are documented and `save` defaults to `false`.

## 1.17.1 (MATLAB) / 0.3.1 (Python) — 2026-11-04

Patch release: three fixes, with MATLAB/Python parity and tests in both languages.

### Fixed

- **Transposed uncertainty plots when N == numel(xdata).** `gsua_plot('UncertaintyAnalysis', ...)`
  called `plot(t, Y(:,:,j))` with a simulations×time matrix. When that matrix is square, MATLAB
  plots its columns (time instants), so the ensemble came out transposed — each drawn curve was one
  time instant sweeping the simulations. Each `Y(:,:,j)` is now transposed explicitly so every line
  is one simulation regardless of shape, and the curves-vs-boxplot choice uses `numel(t)` (not
  `size(t,2)`), so a column `xdata` still draws curves. Affects `gsua_eval`/`gsua_ua`/`gsua_csb`,
  which share this branch. (Python's `plot_uncertainty` iterates rows explicitly and was already
  immune; a square-ensemble regression test was added on both sides.)
- **`.mltbx` pinned a maximum MATLAB release.** The package declared `releaseCompatibility
  end="R2025b"` (from `param.release.end="latest"`, resolved to the packaging release), so installing
  on a newer release or on MATLAB Online reported "not supported for this MATLAB release" even though
  the toolbox runs. `buildToolbox` now leaves `MaximumMatlabRelease` empty — the documented "no
  maximum restriction" — which serializes to `end="latest"` (MATLAB's unbounded sentinel, not a
  concrete release). The R2017a minimum and MATLAB Online compatibility are kept; a test inspects the
  built artifact's `systemRequirements.xml`.
- **`gsua_bootstrap` was slow by default.** With no `'opt'`, the B internal refits ran the solver
  with Display on, so `fmincon`/`ga`/… printed a result block per start; on an interactive desktop
  that console rendering dominated the runtime (a 40×8 fmincon bootstrap measured ~234 s versus
  ~54 s with Display off). `gsua_bootstrap` now builds Display-off options for the chosen solver by
  default; Display is cosmetic, so the ensemble for a given seed is unchanged. (Python's refits use
  SciPy, which is silent by default — already at parity.)

## 1.17.0 (MATLAB) / 0.3.0 (Python) — 2026-11-04

Overhaul of the `gsua_pe` → `gsua_noisefloor` → `gsua_ia` workflow (course-driven), with MATLAB and
Python parity, tests in both languages, and updated docs and course module 5.

### New

- **`gsua_bootstrap` / `parametric_bootstrap`** — parametric-bootstrap ensemble of parameter
  estimates for identifiability analysis: from the best fit it draws `B` synthetic datasets under the
  data's own count-noise model (`poisson`/`quasipoisson`/`nbglobal`, with cumulative-series support),
  re-fits each with `gsua_pe`, and returns the ensemble (seed, progress, optional parallel). Unlike a
  multistart pool (which collapses to one optimum), its spread is honest parameter uncertainty — pass
  it to `gsua_ia`.
- **`gsua_clustersummary` / `cluster_summary`** — per-cluster, per-parameter table: n, median and
  distribution-free median CI, mean and Student-t CI, 2.5–97.5 percentile interval, that interval's
  width relative to the original range, and an identifiability verdict (<25% identifiable, >50% not,
  else dubious).
- **Per-cluster results in `clusterInfo`** — `Range{c}`/`Index{c}`/`Est{c}`/`Median{c}` for every
  cluster (computed like the dominant), not only the dominant one.
- **Cost-filter mask in `clusterInfo`** — `Kept` (survivors over the original `T_est` columns) and
  `Idx`/`labels_full` over the original columns (`NaN` for cost-dropped runs).
- **`SilhouetteByK`/`SilhouetteK` in `clusterInfo`** and a silhouette-vs-K plot with the
  `silThreshold` line.
- **Per-cluster visualizations** — pairwise scatter matrix colored by cluster, and per-cluster
  curves vs the data (`gsua_ia` `'xdata'`/`'ydata'`; Python `plot_cluster_pairs`/`plot_cluster_curves`).
- **`'truth'` overlay** in `gsua_ia` (and Python `plot_parameter_cdfs`/`plot_cluster_pairs`) marking
  reference values on CDFs, boxplots and scatter — for synthetic/teaching data.
- **Threshold-selection plots** — `gsua_noisefloor(..., 'Show', true)` / `plot_noise_floor`: sorted
  pool costs (log scale) with the threshold and accepted/rejected runs, plus the bootstrap cost
  distribution with the chosen quantile.
- Shared helpers `gsua_noisemodel`, `gsua_noisedraw`, `gsua_iastats` (one implementation behind
  `gsua_noisefloor`/`gsua_bootstrap` and `gsua_ia`/`gsua_dia`).

### Changed

- **Identifiability index for flat parameters** — the interval-width term now defaults to the
  estimate 2.5–97.5 percentile dispersion over the **original** range (`IndexMethod='spread'`), so a
  parameter scattered across its whole prior is no longer rated as identified just because its median
  is well pinned. The previous median-CI behaviour is kept as `IndexMethod='ci'`.
- Course module 5 (MATLAB + Python) now uses `gsua_bootstrap` and `gsua_clustersummary`.
- Documented the `margin` convention (a relative residual band; used internally as `m+1`; rescales
  the cost, not the optimum) in `gsua_pe`/`gsua_costf`/`gsua_noisefloor` and the Python equivalents.

### Fixed

- **`gsua_pe` solver dispatch** — `'psearch'` passed `Np` instead of a start point, and `'annealing'`
  omitted `x0` (shifting every argument); both now pass `IP(i,:)` (and `IP` is generated for them).
  Added a smoke test for all eight MATLAB solvers / four Python solvers.
- **Single-output orientation** — `gsua_noisefloor`/`gsua_bootstrap`/`gsua_noisemodel` now orient
  `ydata` to outputs×samples, so a single output passed as a column (`len×1`, as produced by
  `squeeze(gsua_eval(...)).'`) no longer mistakes `len` for the output count. (Python was already
  immune via `atleast_2d`.)
