"""Practical identifiability analysis: the Python replacement for ``gsua_ia``/``gsua_dia``.

Ports the shared data/statistics core of MATLAB's ``gsua_ia`` (plotting) and ``gsua_dia``
(headless) into a single headless function -- this package is headless-first throughout (plotting
is a separate, later module), so there is no need for two parallel variants here the way MATLAB
has one for "with plots" and one for "without."

One deliberate deviation: MATLAB's two functions actually compute the confidence interval on the
median differently -- ``gsua_ia`` uses the distribution-free order-statistic construction
(``gsua_medianCI``, ported here as :func:`gsua_csb.median_ci`), while ``gsua_dia`` uses a cruder
parametric normal approximation (``med +/- 1.96*sqrt(pi/2)*std/sqrt(n)``) that assumes the
estimates are asymptotically normal around the median. This module always uses the distribution-
free method (``gsua_ia``'s, the more defensible one for a set of repeated point-estimates whose
actual distribution is unknown) rather than reproducing both.

Also not ported: MATLAB's outlier removal calls a bundled third-party utility
(``Add Funcs/AntonSemechko-Multivariate-Outliers-.../DetectMultVarOutliers.m``), not part of the
core toolbox. This module implements the same idea (classic squared Mahalanobis distance vs. a
chi-squared critical value) directly instead of vendoring a third-party MATLAB file's exact
percentile-table convention.

Filtering repeated estimates by fit quality before computing statistics. (An earlier note here
claimed this capability was absent from MATLAB; that was wrong -- ``gsua_ia``, ``gsua_dia`` and
the standalone ``gsua_costcutoff`` all provide it. What differs is packaging: MATLAB exposes the
cutoff as its own callable function, whereas here the logic is private and reachable only through
the ``cost=`` argument below.) A multistart run that converged to a bad local optimum still
contributes its (essentially arbitrary) parameter values to the correlation matrix, confidence
interval, and clustering -- which can make a genuinely well-identified parameter look poorly
identified purely because an optimizer run failed, not because of real non-identifiability.
Passing ``cost=`` (e.g. ``PEResult.cost``) screens those runs out *before* anything else is
computed, via one of two methods (``cost_method``):

- ``"rtol"`` (default) -- keep runs within a fixed relative tolerance (``cost_rtol``) of the best
  cost. Simple and predictable, but a fixed percentage is an arbitrary answer to what is genuinely
  a data-dependent question.
- ``"gap"`` -- keep runs up to the largest relative jump in the *sorted* costs. This is the
  automatic version of how a "waterfall plot" (e.g. pyPESTO's) is read by eye: a cluster of
  similar, small costs (converged runs), a jump, then a scattered tail (failed runs). No tolerance
  to pick, but it can keep everything if costs form a smooth continuum with no clear jump.

Regardless of method, ``min_keep`` puts a floor under how aggressive the filter can be -- with a
small or noisy multistart sample, a strict cutoff can otherwise leave a single point (or none),
which silently produces degenerate or ``NaN`` correlation/clustering/confidence-interval results
downstream instead of a clear signal that something needs attention.

Multiple global minima: repeated estimations from a non-convex problem can land in distinct basins
of attraction instead of scattering around one point. When ``cluster=True``, this runs
``sklearn.cluster.SpectralClustering`` on the (fit-quality-filtered) normalized estimates for
candidate counts ``2..max_k`` and keeps the split with the best mean silhouette score
(``sklearn.metrics.silhouette_score``), the same model-selection idea as MATLAB's
``evalclusters``. If the best mean silhouette is below ``sil_threshold``, the estimates are
treated as a single basin -- a low silhouette means the best split found is not actually well
separated, so the sample is more likely unimodal than confidently multimodal.

Clustering runs *before* multivariate outlier removal, on purpose. Global Mahalanobis-distance
outlier detection assumes one unimodal population; run it before clustering and a real second
basin looks exactly like "outliers" relative to the pooled mean/covariance across both basins --
so outlier removal would delete the very thing ``cluster=True`` exists to find. When a genuine
multi-cluster split is found, every downstream summary statistic (``range``, ``correlation``,
``index``, ``nominal``) is instead computed from the *dominant* (largest) cluster's points only --
pooling a median or a correlation across separated basins isn't a meaningful summary either -- and
``outlier=True``, if also requested, is scoped to that single cluster, where the unimodal
assumption behind Mahalanobis distance is actually valid.

Scoping statistics to the dominant cluster can leave very few points feeding ``range``/
``correlation`` -- a real, observed case, not a hypothetical: two basins with two runs each is a
perfectly legitimate clustering outcome. Correlation from that few points is not merely noisy but
trivially degenerate (any 2 points correlate at exactly +-1, regardless of any real relationship),
which would make ``correlation``/``index`` report every parameter as maximally, spuriously
"strongly correlated" with every other -- visually, a plotted identifiability graph (nodes =
parameters, edges = ``|correlation| > 0.5``, see :func:`gsua_csb.plot_identifiability_graph`) would
render as a complete graph. Below ``min_corr_n`` points, ``correlation`` is left ``NaN`` and
``index`` falls back to the interval-width term alone (see ``correlation_reliable`` on
:class:`IdentifiabilityResult`) -- the graph then correctly renders with no edges at all, rather
than a spurious claim of universal strong correlation.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass, field
from typing import Literal

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy.stats import chi2
from sklearn.cluster import SpectralClustering
from sklearn.metrics import silhouette_score

from ._model import Model
from ._stats import median_ci

CostMethod = Literal["rtol", "gap"]


def _remove_multivariate_outliers(
    X: NDArray[np.float64], alpha: float
) -> tuple[NDArray[np.float64], NDArray[np.bool_]]:
    """Drop rows whose squared Mahalanobis distance exceeds the chi-squared ``1 - alpha`` critical value."""
    mean = X.mean(axis=0)
    cov = np.cov(X, rowvar=False)
    diff = X - mean
    inv_cov = np.linalg.pinv(np.atleast_2d(cov))
    md2 = np.einsum("ij,jk,ik->i", diff, inv_cov, diff)
    crit = chi2.ppf(1 - alpha, df=X.shape[1])
    keep = md2 < crit
    return X[keep], keep


def _gap_cutoff(cost: NDArray[np.float64], gap_ratio: float = 3.0) -> NDArray[np.bool_]:
    """Keep costs up to the largest relative jump in the sorted (log) costs, if any jump is salient.

    The automatic version of reading a waterfall plot: find where the sorted costs jump from a
    cluster of small, similar values to a scattered tail, and cut there. A smooth continuum of
    costs (e.g. evenly spaced) always has *some* largest gap between consecutive log-costs, so the
    largest gap alone isn't evidence of a real break -- it must also be at least ``gap_ratio``
    times the *median* gap to count as one, otherwise every point is treated as part of one
    continuum and nothing is dropped.
    """
    n = cost.shape[0]
    if n < 3:
        return np.ones(n, dtype=bool)
    order = np.argsort(cost)
    sorted_cost = cost[order]
    log_cost = np.log(np.maximum(sorted_cost, np.finfo(np.float64).tiny))
    gaps = np.diff(log_cost)
    max_gap = np.max(gaps)
    median_gap = np.median(gaps)
    if max_gap <= 0 or median_gap <= 0 or max_gap < gap_ratio * median_gap:
        return np.ones(n, dtype=bool)
    cut = int(np.argmax(gaps))  # keep sorted_cost[: cut + 1]
    keep_sorted = np.zeros(n, dtype=bool)
    keep_sorted[: cut + 1] = True
    keep = np.zeros(n, dtype=bool)
    keep[order] = keep_sorted
    return keep


def _filter_by_cost(
    X: NDArray[np.float64],
    cost: NDArray[np.float64],
    method: CostMethod,
    rtol: float,
    atol: float,
    gap_ratio: float,
    min_keep: int,
) -> tuple[NDArray[np.float64], int, NDArray[np.bool_]]:
    if method == "rtol":
        threshold = np.min(cost) * (1 + rtol) + atol
        keep = cost <= threshold
    elif method == "gap":
        keep = _gap_cutoff(cost, gap_ratio=gap_ratio)
    else:
        raise ValueError(f"Unknown cost_method: {method!r}, expected 'rtol' or 'gap'")

    min_keep = min(min_keep, X.shape[0])
    if keep.sum() < min_keep:
        # Floor: always keep at least the min_keep best-cost runs, even if the chosen method's
        # cutoff would otherwise leave fewer -- a degenerate 0- or 1-point result silently breaks
        # every downstream statistic instead of signaling that the filter was too aggressive.
        rank = np.argsort(np.argsort(cost))  # rank[i] = cost[i]'s position among all costs, 0-based
        keep = rank < min_keep

    n_removed = int((~keep).sum())
    return X[keep], n_removed, keep


@dataclass
class ClusterInfo:
    """Multiple-global-minima clustering result (part of :class:`IdentifiabilityResult`).

    Attributes:
        num_clusters: Number of candidate global minima detected. ``1`` when clustering was not
            requested, or no split beat ``sil_threshold``.
        labels: (N,) cluster label (0-indexed) for each estimation run.
        centers: (num_clusters, Np) candidate global minima, one row per cluster -- the per-cluster
            median of the original (unnormalized) estimates.
        cluster_sizes: (num_clusters,) number of runs in each cluster.
        silhouette: Mean silhouette score of the chosen split, or ``None`` if clustering was not
            requested or run.
        dominant_cluster: Index (into ``centers``/``cluster_sizes``) of the largest cluster -- the
            one :class:`IdentifiabilityResult`'s ``range``/``correlation``/``index``/``nominal``
            are computed from when ``num_clusters > 1``. Always ``0`` when ``num_clusters == 1``.
        kept: (N0,) bool over the ORIGINAL estimates rows: which survived the fit-quality (cost)
            filter (all ``True`` if ``cost`` was not given). MATLAB equivalent: ``clusterInfo.Kept``.
        labels_full: (N0,) cluster label (0-indexed) over the ORIGINAL estimates rows, ``NaN`` for
            rows the cost filter dropped. ``labels`` indexes the cost-filtered subset instead.
            MATLAB equivalent: ``clusterInfo.Idx``.
        silhouette_by_k: (len(silhouette_k),) mean silhouette for each tested cluster count, or
            ``None`` if clustering was not run. MATLAB equivalent: ``clusterInfo.SilhouetteByK``.
        silhouette_k: The cluster counts ``silhouette_by_k`` refers to (``2..max_k``), or ``None``.
        ranges: Per-cluster list; ``ranges[c]`` is the (Np, 2) median CI of cluster ``c`` (the same
            statistic ``IdentifiabilityResult.range`` holds for the dominant cluster), from that
            cluster's raw points (before the dominant-only outlier removal). MATLAB:
            ``clusterInfo.Range``.
        indices: Per-cluster list; ``indices[c]`` is the (Np,) identifiability index of cluster
            ``c``. MATLAB: ``clusterInfo.Index``.
        estimates: Per-cluster list; ``estimates[c]`` is the (n_c, Np) estimates of cluster ``c``.
            MATLAB: ``clusterInfo.Est``.
        medians: Per-cluster list; ``medians[c]`` is the (Np,) median of cluster ``c``. MATLAB:
            ``clusterInfo.Median``.
    """

    num_clusters: int
    labels: NDArray[np.intp]
    centers: NDArray[np.float64]
    cluster_sizes: NDArray[np.intp]
    silhouette: float | None
    dominant_cluster: int = 0
    kept: NDArray[np.bool_] = field(default_factory=lambda: np.ones(0, dtype=bool))
    labels_full: NDArray[np.float64] = field(default_factory=lambda: np.zeros(0))
    silhouette_by_k: NDArray[np.float64] | None = None
    silhouette_k: NDArray[np.intp] | None = None
    ranges: list[NDArray[np.float64]] = field(default_factory=list)
    indices: list[NDArray[np.float64]] = field(default_factory=list)
    estimates: list[NDArray[np.float64]] = field(default_factory=list)
    medians: list[NDArray[np.float64]] = field(default_factory=list)
    orig_range: NDArray[np.float64] = field(default_factory=lambda: np.zeros((0, 2)))
    """(Np, 2) original parameter bounds (``model.range``) -- the denominator for
    :func:`gsua_csb.cluster_summary`'s percentile-interval width. MATLAB: ``clusterInfo.OrigRange``."""
    clustering_evaluated: bool = False
    """True only if spectral clustering actually ran (``cluster=True`` and >=3 runs). MATLAB:
    ``clusterInfo.ClusteringEvaluated``."""
    note: str = ""
    """Human-readable note -- e.g. set when clustering was requested but could not be evaluated
    (too few runs). MATLAB: ``clusterInfo.Note``."""


@dataclass
class IdentifiabilityResult:
    """Result of :func:`identifiability_analysis`.

    Attributes:
        names: Parameter names, length Np (``model.names``).
        range: (Np, 2) updated confidence interval for each parameter, replacing ``model.range``.
            Computed from the dominant cluster's points only when ``cluster.num_clusters > 1``
            (see :class:`ClusterInfo`) -- pooling separated basins into one interval isn't
            meaningful.
        nominal: (Np,) median of the (possibly filtered) estimates used for ``range``.
        index: (Np,) identifiability index per parameter, in ``[0, 1]`` -- ``0`` well identified,
            ``1`` poorly identified. Combines interval width, mean correlation with other
            parameters, and count of strong (``|r| > 0.5``) correlations -- unless
            ``correlation_reliable`` is ``False``, in which case it's interval width alone. Always
            ``0`` for a fixed parameter (``model.fixed``) -- "fixed" means "not being estimated,"
            not "poorly estimated."
        correlation: (Np, Np) correlation matrix among the estimates used for ``range``. Entries
            involving a fixed parameter are ``NaN`` (undefined: a fixed parameter has zero variance
            across repeated estimations), except the diagonal, which is always 1. Every entry is
            ``NaN`` when ``correlation_reliable`` is ``False``.
        correlation_reliable: ``False`` when fewer than ``min_corr_n`` points fed ``range``
            (typically: a small dominant cluster) -- correlation from very few points is not just
            noisy but trivially degenerate (2 points always correlate at exactly +-1), so
            ``correlation`` is left undefined and ``index`` falls back to interval width alone
            rather than silently averaging in a number that looks meaningful but isn't.
        n_bad_fit_removed: Number of estimation runs dropped by the fit-quality filter (0 if
            ``cost=None``).
        n_outliers_removed: Number of estimation runs dropped by outlier removal (0 if
            ``outlier=False``).
        cluster: Multiple-global-minima clustering result.
        estimates_used: (n_kept, Np) the estimates that actually produced everything above, after
            fit-quality filtering, dominant-cluster restriction and outlier removal. Kept because
            ``range`` is a lossy summary: it describes each parameter separately and so cannot
            express the correlation structure among them. Pass this as ``pool`` to
            :func:`gsua_csb.design_matrix` with ``method="joint"`` to sample that structure rather
            than discard it. MATLAB equivalent: ``T.Est`` from ``gsua_ia`` (stored transposed
            there, ``Np x nPool``, to match its table layout).

            When ``cluster.num_clusters > 1`` this holds the DOMINANT basin's points only, so a
            band built from it is conditional on that basin; use ``cluster.labels`` to build
            per-basin bands instead.
        n_kept: Number of estimates that fed the final statistics (= ``estimates_used.shape[0]``),
            after fit-quality filtering, dominant-cluster restriction and outlier removal. Below
            ``min_corr_n`` the correlation is not reliable (see ``correlation_reliable``).
    """

    names: list[str]
    range: NDArray[np.float64]
    nominal: NDArray[np.float64]
    index: NDArray[np.float64]
    correlation: NDArray[np.float64]
    correlation_reliable: bool
    n_bad_fit_removed: int
    n_outliers_removed: int
    cluster: ClusterInfo
    estimates_used: NDArray[np.float64]
    index_method: str = "spread"
    """Which interval-width term the ``index`` used: ``"spread"`` (estimate 2.5-97.5 percentile range
    over the original prior range, the default) or ``"ci"`` (legacy: median-CI width over the original
    range)."""

    @property
    def n_kept(self) -> int:
        """Number of estimates that fed the final statistics (``estimates_used.shape[0]``) -- the
        count after fit-quality filtering, dominant-cluster restriction and outlier removal. When
        this is below ``min_corr_n``, ``correlation_reliable`` is ``False`` and ``correlation`` is
        all ``NaN`` off the diagonal."""
        return int(self.estimates_used.shape[0])


def _summary_stats(
    X: NDArray[np.float64],
    model: Model,
    correction: bool,
    ci_alpha: float,
    min_corr_n: int,
    index_method: str,
) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64], NDArray[np.float64], bool]:
    """Compute (range, nominal, index, correlation, correlation_reliable) from a single
    (presumed-unimodal) point set."""
    lb0 = model.range[:, 0]
    ub0 = model.range[:, 1]
    width0 = ub0 - lb0
    Np = X.shape[1]
    free_mask = width0 > 0

    # Correlation from very few points isn't just numerically unstable, it's trivially degenerate:
    # with exactly 2 points, every pairwise correlation is exactly +-1 regardless of any real
    # relationship (two points always define a line) -- so a small dominant cluster (a real,
    # observed case: identifiability_analysis(cluster=True) can legitimately isolate a 2-point
    # basin) would otherwise report every parameter as maximally "strongly correlated" with every
    # other, and plot_identifiability_graph would render a spurious complete graph. Below
    # min_corr_n points, report correlation as undefined (NaN, like an already-fixed parameter)
    # rather than a number that looks meaningful but isn't, and drop the correlation-based index
    # terms rather than silently averaging in noise -- see correlation_reliable.
    correlation_reliable = X.shape[0] >= min_corr_n
    correlation = np.full((Np, Np), np.nan)
    np.fill_diagonal(correlation, 1.0)
    if correlation_reliable and free_mask.sum() > 1:
        free_idx = np.where(free_mask)[0]
        correlation[np.ix_(free_idx, free_idx)] = np.corrcoef(X[:, free_idx], rowvar=False)

    lb, ub = median_ci(X.T, alpha=ci_alpha)
    if correction:
        lb = np.where(lb < lb0, lb0, lb)
        ub = np.where(ub > ub0, ub0, ub)

    # Interval-width term of the index. "spread" (default) measures the estimate dispersion (the
    # 2.5-97.5 percentile range) against the ORIGINAL prior range -- a parameter scattered across its
    # whole prior is not identified, even when its MEDIAN is pinned down. "ci" is the legacy
    # behaviour (width of the median confidence interval over the original range), which shrinks as
    # the sample grows and so can make a flat-but-well-centred parameter look well identified.
    boxin = np.zeros(Np)
    if index_method == "spread":
        spread = np.percentile(X, 97.5, axis=0) - np.percentile(X, 2.5, axis=0)
        boxin[free_mask] = np.minimum(spread[free_mask] / width0[free_mask], 1.0)
    elif index_method == "ci":
        boxin[free_mask] = (ub[free_mask] - lb[free_mask]) / width0[free_mask]
    else:
        raise ValueError(f"Unknown index_method: {index_method!r}, expected 'spread' or 'ci'")
    if correlation_reliable:
        corrin = np.zeros(Np)
        extrin = np.zeros(Np)
        with np.errstate(invalid="ignore"):
            corrin[free_mask] = np.nanmean(np.abs(correlation[:, free_mask]), axis=0)
            extrin[free_mask] = np.nansum(np.abs(correlation[:, free_mask]) > 0.5, axis=0) / Np
        index = (2 * boxin + corrin + extrin) / 4
    else:
        # Fall back to the interval-width term alone -- still a meaningful signal on its own,
        # just not averaged together with a correlation estimate that isn't trustworthy yet.
        index = boxin.copy()

    median_est = np.median(X, axis=0)
    return np.column_stack([lb, ub]), median_est, index, correlation, correlation_reliable


def identifiability_analysis(
    model: Model,
    estimates: ArrayLike,
    cost: ArrayLike | None = None,
    cost_method: CostMethod = "rtol",
    cost_rtol: float = 0.1,
    cost_atol: float = 1e-8,
    cost_gap_ratio: float = 3.0,
    min_keep: int = 3,
    correction: bool = False,
    outlier: bool = False,
    outlier_alpha: float = 0.025,
    cluster: bool = False,
    max_k: int = 5,
    sil_threshold: float = 0.5,
    ci_alpha: float = 0.05,
    min_corr_n: int = 5,
    index_method: Literal["spread", "ci"] = "spread",
    seed: int | None = None,
) -> IdentifiabilityResult:
    """Analyze practical parameter identifiability from a set of repeated estimations.

    Args:
        model: Source of the original parameter range (``model.range``) that the new confidence
            interval is measured against/optionally clipped to.
        estimates: (N, Np) repeated parameter estimates, e.g. ``PEResult.x`` from
            :func:`gsua_csb.parameter_estimation` called with ``n > 1``.
        cost: (N,) fit cost for each row of ``estimates``, e.g. ``PEResult.cost``. If given, runs
            that converged to a much worse cost than the best one are dropped before any other
            statistic is computed -- see ``cost_method``. ``None`` (default) skips this filter.
        cost_method: How to decide the fit-quality cutoff. ``"rtol"`` (default) keeps runs within
            ``cost_rtol`` of the best cost -- simple and predictable. ``"gap"`` keeps runs up to
            the largest relative jump in the sorted costs -- data-driven, no tolerance to pick, but
            can keep everything if costs form a smooth continuum. See the module docstring.
        cost_rtol: Relative tolerance above the best cost for ``cost_method="rtol"``. Default 0.1
            (10%, matching this package's other margin-normalized-cost conventions). Ignored for
            ``cost_method="gap"``. On noiseless synthetic data the best cost can sit orders of
            magnitude below the rest, so a 10% window keeps very few runs -- sometimes fewer than
            ``min_corr_n``, which leaves ``correlation`` undefined (all NaN) and ``index`` on the
            interval-width term alone. Prefer ``cost_method="gap"`` or a larger ``cost_rtol`` there.
        cost_atol: Absolute tolerance added to the ``"rtol"`` threshold, so the filter doesn't
            become vacuously strict when the best cost is at or near zero (e.g. a synthetic,
            noiseless fit). Ignored for ``cost_method="gap"``.
        cost_gap_ratio: For ``cost_method="gap"``, how many times larger than the *median*
            consecutive gap (in sorted log-cost) the largest gap must be to count as a real break
            rather than ordinary spacing in a smooth continuum. Default 3.0. Ignored for
            ``cost_method="rtol"``.
        min_keep: Minimum number of runs the fit-quality filter is allowed to leave (falls back to
            keeping the ``min_keep`` best-cost runs if the chosen ``cost_method`` would leave
            fewer). Guards against a degenerate 0- or 1-point result silently propagating into
            ``NaN``/meaningless correlation, confidence-interval, and clustering results. Ignored
            if ``cost=None``.
        correction: If True, clip the new confidence interval to ``model.range`` where it would
            otherwise extend beyond it.
        outlier: If True, remove multivariate outliers (via Mahalanobis distance) before computing
            statistics -- scoped to the dominant cluster's points if ``cluster=True`` found a
            genuine multi-cluster split (see the module docstring for why outlier removal runs
            after, not before, clustering).
        outlier_alpha: Significance level for the outlier chi-squared cutoff. Default 0.025.
        cluster: If True, run spectral clustering to detect multiple candidate global minima.
        max_k: Largest cluster count to test.
        sil_threshold: Minimum mean silhouette score required to accept a multi-cluster split over
            a single basin.
        ci_alpha: Significance level for the median confidence interval. Default 0.05 (95% CI).
        min_corr_n: Minimum number of points (after cost filtering, clustering, and outlier
            removal) required to report a correlation matrix / correlation-based index terms.
            Below this, correlation is trivially degenerate rather than just noisy (e.g. exactly 2
            points always correlate at +-1, regardless of any real relationship) -- see
            :attr:`IdentifiabilityResult.correlation_reliable`. Default 5.
        index_method: Interval-width term of the identifiability index. ``"spread"`` (default)
            measures the estimate dispersion (2.5-97.5 percentile range) against the ORIGINAL prior
            range -- a parameter scattered across its whole prior is not identified, even when its
            median is pinned down (e.g. an initial-condition parameter the data barely constrains).
            ``"ci"`` is the legacy behaviour: the width of the median confidence interval over the
            original range, which shrinks as the sample grows and so can rate a flat-but-well-centred
            parameter as identified. The correlation terms are unchanged either way.
        seed: Seed for ``SpectralClustering``'s stochastic eigensolver, for reproducibility.

    Returns:
        An :class:`IdentifiabilityResult`.

    Raises:
        ValueError: If ``cost`` is given and its length doesn't match ``estimates``, or
            ``cost_method`` is not one of the two supported values.
    """
    X = np.atleast_2d(np.asarray(estimates, dtype=np.float64))

    if index_method not in ("spread", "ci"):
        raise ValueError(f"Unknown index_method: {index_method!r}, expected 'spread' or 'ci'")

    kept = np.ones(X.shape[0], dtype=bool)   # over the ORIGINAL rows (clusterInfo.kept / labels_full)
    n_bad_fit_removed = 0
    if cost is not None:
        cost = np.atleast_1d(np.asarray(cost, dtype=np.float64))
        if cost.shape[0] != X.shape[0]:
            raise ValueError(f"cost must have {X.shape[0]} entries (one per row of estimates), got {cost.shape[0]}")
        X, n_bad_fit_removed, kept = _filter_by_cost(
            X, cost, cost_method, cost_rtol, cost_atol, cost_gap_ratio, min_keep
        )

    lb0 = model.range[:, 0]
    width0 = model.range[:, 1] - lb0
    free_mask = width0 > 0

    def normalize(pts: NDArray[np.float64]) -> NDArray[np.float64]:
        norm = np.zeros_like(pts)
        norm[:, free_mask] = (pts[:, free_mask] - lb0[free_mask]) / width0[free_mask]
        return norm

    all_median = np.median(X, axis=0)

    # Clustering runs on the fit-quality-filtered points, BEFORE any outlier removal -- see the
    # module docstring for why. labels_filtered is over the cost-filtered rows; labels_full (built
    # at the end) maps it back onto the original N rows, NaN for cost-dropped.
    labels_filtered = np.zeros(X.shape[0], dtype=np.intp)
    centers = all_median[None, :]
    sizes = np.array([X.shape[0]])
    best_sil: float | None = None
    sil_by_k: NDArray[np.float64] | None = None
    sil_k: NDArray[np.intp] | None = None
    dominant = 0
    num_clusters = 1
    stats_source = X
    clustering_evaluated = False
    cluster_note = ""
    if cluster:
        n_runs = X.shape[0]
        kmax = min(max_k, n_runs - 1)
        if kmax >= 2:
            clustering_evaluated = True
            normalized = normalize(X)
            k_values = list(range(2, kmax + 1))
            sil_values: list[float] = []
            best_k = 1
            best_sil_search = 0.0
            for k in k_values:
                n_neighbors = min(10, n_runs - 1)
                labels_k = SpectralClustering(
                    n_clusters=k,
                    affinity="nearest_neighbors",
                    n_neighbors=n_neighbors,
                    random_state=seed,
                ).fit_predict(normalized)
                if len(np.unique(labels_k)) < 2:
                    sil_values.append(float("nan"))
                    continue
                sil = silhouette_score(normalized, labels_k)
                sil_values.append(float(sil))
                if sil > best_sil_search:
                    best_sil_search = sil
                    best_k = k
            sil_by_k = np.array(sil_values, dtype=np.float64)
            sil_k = np.array(k_values, dtype=np.intp)

            if best_k > 1 and best_sil_search >= sil_threshold:
                labels_filtered = SpectralClustering(
                    n_clusters=best_k,
                    affinity="nearest_neighbors",
                    n_neighbors=min(10, n_runs - 1),
                    random_state=seed,
                ).fit_predict(normalized).astype(np.intp)
                centers = np.array([np.median(X[labels_filtered == k], axis=0) for k in range(best_k)])
                sizes = np.array([int(np.sum(labels_filtered == k)) for k in range(best_k)])
                dominant = int(np.argmax(sizes))
                best_sil = float(best_sil_search)
                num_clusters = best_k
                # Pooling separated basins into one median/correlation/interval isn't a meaningful
                # summary -- report the dominant (largest) basin's statistics instead. The other
                # basins are still available via cluster.centers and the per-cluster fields.
                stats_source = X[labels_filtered == dominant]
        else:
            cluster_note = (
                "Clustering requested but NOT evaluated (need >=3 estimation runs for max_k>=2); "
                "results are single-basin."
            )
            warnings.warn(cluster_note, stacklevel=2)

    n_outliers_removed = 0
    if outlier:
        stats_source, keep = _remove_multivariate_outliers(stats_source, alpha=outlier_alpha)
        n_outliers_removed = int((~keep).sum())

    rng, nominal, index, correlation, correlation_reliable = _summary_stats(
        stats_source, model, correction, ci_alpha, min_corr_n, index_method
    )
    if not correlation_reliable:
        warnings.warn(
            f"Only {stats_source.shape[0]} point(s) fed the final statistics (< min_corr_n="
            f"{min_corr_n}); correlation is undefined at this sample size and is reported as NaN "
            "-- index falls back to interval width alone.",
            stacklevel=2,
        )

    # Per-cluster statistics (#1): the same range/index each cluster gets (from its raw points,
    # before the dominant-only outlier removal), so a multi-basin result exposes each basin, not only
    # the dominant one. A single-basin result gets a one-element list equal to the whole set.
    cl_ranges: list[NDArray[np.float64]] = []
    cl_indices: list[NDArray[np.float64]] = []
    cl_estimates: list[NDArray[np.float64]] = []
    cl_medians: list[NDArray[np.float64]] = []
    for c in range(num_clusters):
        est_c = X[labels_filtered == c]
        rng_c, _, idx_c, _, _ = _summary_stats(
            est_c, model, correction, ci_alpha, min_corr_n, index_method
        )
        cl_ranges.append(rng_c)
        cl_indices.append(idx_c)
        cl_estimates.append(est_c)
        cl_medians.append(np.median(est_c, axis=0))

    # Cluster labels over the ORIGINAL N rows, NaN for cost-dropped (#2).
    labels_full = np.full(kept.shape[0], np.nan)
    labels_full[kept] = labels_filtered

    cluster_info = ClusterInfo(
        num_clusters=num_clusters,
        labels=labels_filtered,
        centers=centers,
        cluster_sizes=sizes,
        silhouette=best_sil,
        dominant_cluster=dominant,
        kept=kept,
        labels_full=labels_full,
        silhouette_by_k=sil_by_k,
        silhouette_k=sil_k,
        ranges=cl_ranges,
        indices=cl_indices,
        estimates=cl_estimates,
        medians=cl_medians,
        orig_range=np.asarray(model.range, dtype=np.float64),
        clustering_evaluated=clustering_evaluated,
        note=cluster_note,
    )

    return IdentifiabilityResult(
        names=list(model.names),
        range=rng,
        nominal=nominal,
        index=index,
        correlation=correlation,
        correlation_reliable=correlation_reliable,
        n_bad_fit_removed=n_bad_fit_removed,
        n_outliers_removed=n_outliers_removed,
        cluster=cluster_info,
        estimates_used=stats_source,
        index_method=index_method,
    )
