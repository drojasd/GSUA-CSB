import numpy as np
import pytest

from gsua_csb import UserFunctionModel, identifiability_analysis


def _model():
    return UserFunctionModel(
        func=lambda p: p,
        names=["a", "b"],
        range=np.array([[0.0, 10.0], [0.0, 10.0]]),
    )


def test_well_identified_parameter_gets_low_index():
    rng = np.random.default_rng(0)
    # 'a' is tightly clustered around 5 (well identified); 'b' is scattered across the whole range
    # (poorly identified, and correlated with nothing).
    a = 5.0 + rng.normal(0, 0.01, size=200)
    b = rng.uniform(0, 10, size=200)
    estimates = np.column_stack([a, b])
    model = _model()
    result = identifiability_analysis(model, estimates)

    assert result.names == ["a", "b"]
    assert result.range.shape == (2, 2)
    assert result.index.shape == (2,)
    # 'a''s CI should be tight, 'b''s should span nearly the whole prior range.
    assert (result.range[0, 1] - result.range[0, 0]) < (result.range[1, 1] - result.range[1, 0])
    assert result.index[0] < result.index[1]


def test_correction_clips_to_original_range():
    # Estimates concentrated near the boundary can push the CI beyond model.range without clipping.
    rng = np.random.default_rng(1)
    a = rng.normal(0.1, 0.5, size=100)  # some estimates land below 0
    b = rng.uniform(0, 10, size=100)
    estimates = np.column_stack([a, b])
    model = _model()

    uncorrected = identifiability_analysis(model, estimates, correction=False)
    corrected = identifiability_analysis(model, estimates, correction=True)

    assert corrected.range[0, 0] >= model.range[0, 0]
    assert corrected.range[0, 1] <= model.range[0, 1]
    if uncorrected.range[0, 0] < model.range[0, 0]:
        assert corrected.range[0, 0] == model.range[0, 0]


def test_correlated_parameters_get_high_correlation_index():
    rng = np.random.default_rng(2)
    a = rng.uniform(2, 8, size=150)
    b = a + rng.normal(0, 0.05, size=150)  # near-perfectly correlated with 'a'
    estimates = np.column_stack([a, b])
    model = _model()
    result = identifiability_analysis(model, estimates)
    assert abs(result.correlation[0, 1]) > 0.9


def test_outlier_removal_drops_rows():
    rng = np.random.default_rng(3)
    a = rng.normal(5, 0.2, size=100)
    b = rng.normal(5, 0.2, size=100)
    # Inject a handful of extreme outliers.
    a = np.concatenate([a, [50.0, -50.0]])
    b = np.concatenate([b, [50.0, -50.0]])
    estimates = np.column_stack([a, b])
    model = _model()
    result = identifiability_analysis(model, estimates, outlier=True)
    assert result.n_outliers_removed >= 2


def test_no_clustering_by_default():
    rng = np.random.default_rng(4)
    estimates = rng.uniform(0, 10, size=(50, 2))
    model = _model()
    result = identifiability_analysis(model, estimates)
    assert result.cluster.num_clusters == 1
    assert result.cluster.silhouette is None
    assert result.cluster.centers.shape == (1, 2)


def test_clustering_detects_two_well_separated_basins():
    rng = np.random.default_rng(5)
    basin1 = rng.normal([2.0, 2.0], 0.1, size=(60, 2))
    basin2 = rng.normal([8.0, 8.0], 0.1, size=(60, 2))
    estimates = np.vstack([basin1, basin2])
    model = _model()
    result = identifiability_analysis(model, estimates, cluster=True, seed=0)

    assert result.cluster.num_clusters == 2
    assert result.cluster.silhouette is not None
    assert result.cluster.silhouette >= 0.5
    assert result.cluster.centers.shape == (2, 2)
    assert np.sum(result.cluster.cluster_sizes) == 120
    # The two candidate global minima should be close to the two true basin centers.
    dists_to_basin1 = np.linalg.norm(result.cluster.centers - np.array([2.0, 2.0]), axis=1)
    dists_to_basin2 = np.linalg.norm(result.cluster.centers - np.array([8.0, 8.0]), axis=1)
    assert min(dists_to_basin1) < 0.5
    assert min(dists_to_basin2) < 0.5


def test_clustering_rejects_single_unimodal_basin():
    rng = np.random.default_rng(6)
    estimates = rng.normal([5.0, 5.0], 1.0, size=(100, 2))
    model = _model()
    result = identifiability_analysis(model, estimates, cluster=True, seed=0)
    assert result.cluster.num_clusters == 1


def test_fixed_parameter_does_not_produce_nan():
    # A parameter with lb==ub (fixed, e.g. via Model.fix()) has zero range width and, since every
    # repeated estimation holds it at the same value, zero variance -- both the normalization and
    # a correlation against it are mathematically undefined (0/0). This must not poison the rest
    # of the result with NaN cascades (the original motivating case: identifiability_analysis
    # called on repeated estimates right after Model.fix() during the corrective-action step of
    # the semi-automation identification cycle).
    model = _model()
    model.range[1] = [4.0, 4.0]  # fix 'b' at 4.0, matching what Model.fix() would do
    rng = np.random.default_rng(7)
    a = rng.uniform(2, 8, size=100)
    b = np.full(100, 4.0)
    estimates = np.column_stack([a, b])

    result = identifiability_analysis(model, estimates, cluster=True, seed=0)

    assert np.isfinite(result.index[0])  # free parameter 'a' unaffected
    assert result.index[1] == 0.0  # fixed parameter reports index 0, not NaN
    np.testing.assert_allclose(result.range[1], [4.0, 4.0])
    assert np.isnan(result.correlation[0, 1])  # correlation against a zero-variance column is undefined
    assert result.correlation[1, 1] == 1.0  # diagonal stays well-defined
    assert np.all(np.isfinite(result.cluster.centers))


def test_cost_filter_drops_bad_fit_runs_before_any_other_statistic():
    # A well-identified parameter should NOT look poorly identified just because a handful of
    # multistart runs failed to converge -- those runs' (effectively arbitrary) parameter values
    # must never reach the correlation/interval/clustering computation at all.
    rng = np.random.default_rng(0)
    good_a = 5.0 + rng.normal(0, 0.01, size=95)
    good_b = 5.0 + rng.normal(0, 0.01, size=95)
    good_cost = rng.uniform(0.0010, 0.00105, size=95)  # all within cost_rtol=0.1 of each other
    bad_a = rng.uniform(0, 10, size=5)
    bad_b = rng.uniform(0, 10, size=5)
    bad_cost = rng.uniform(50, 100, size=5)  # orders of magnitude worse than the good runs

    estimates = np.column_stack([np.concatenate([good_a, bad_a]), np.concatenate([good_b, bad_b])])
    cost = np.concatenate([good_cost, bad_cost])
    model = _model()

    filtered = identifiability_analysis(model, estimates, cost=cost)
    unfiltered = identifiability_analysis(model, estimates)

    assert filtered.n_bad_fit_removed == 5
    # Filtered result should reflect only the tight cluster -> tiny interval, low index.
    assert (filtered.range[0, 1] - filtered.range[0, 0]) < 0.5
    assert filtered.index[0] < 0.3
    # The unfiltered result, contaminated by the 5 bad-fit runs, should look distinctly worse.
    assert unfiltered.index[0] > filtered.index[0]


def test_cost_filter_no_op_when_all_costs_close():
    rng = np.random.default_rng(1)
    estimates = rng.uniform(0, 10, size=(50, 2))
    cost = rng.uniform(0.1, 0.105, size=50)  # all within cost_rtol of each other
    model = _model()
    result = identifiability_analysis(model, estimates, cost=cost)
    assert result.n_bad_fit_removed == 0


def test_cost_filter_length_mismatch_raises():
    model = _model()
    estimates = np.zeros((10, 2))
    with pytest.raises(ValueError, match="cost must have"):
        identifiability_analysis(model, estimates, cost=np.zeros(9))


def test_cost_filter_handles_near_zero_best_cost():
    # A synthetic, near-noiseless fit can have best_cost ~ 0 -- the multiplicative tolerance alone
    # would then be vacuously strict (threshold ~ 0), so cost_atol must keep the filter sane.
    rng = np.random.default_rng(2)
    estimates = rng.normal(5.0, 0.01, size=(20, 2))
    cost = np.full(20, 1e-12)
    model = _model()
    result = identifiability_analysis(model, estimates, cost=cost)
    assert result.n_bad_fit_removed == 0


def test_cost_method_gap_detects_natural_break():
    # No rtol to tune -- the "gap" method should find the same good/bad split on its own by
    # locating the largest jump in sorted (log) cost.
    rng = np.random.default_rng(9)
    good_a = 5.0 + rng.normal(0, 0.01, size=20)
    good_b = 5.0 + rng.normal(0, 0.01, size=20)
    good_cost = rng.uniform(0.0010, 0.0011, size=20)
    bad_a = rng.uniform(0, 10, size=5)
    bad_b = rng.uniform(0, 10, size=5)
    bad_cost = rng.uniform(10, 20, size=5)
    estimates = np.column_stack([np.concatenate([good_a, bad_a]), np.concatenate([good_b, bad_b])])
    cost = np.concatenate([good_cost, bad_cost])
    model = _model()
    result = identifiability_analysis(model, estimates, cost=cost, cost_method="gap")
    assert result.n_bad_fit_removed == 5


def test_cost_method_gap_keeps_everything_without_a_clear_jump():
    rng = np.random.default_rng(11)
    estimates = rng.uniform(0, 10, size=(15, 2))
    cost = np.linspace(1.0, 1.5, 15)  # smooth continuum, no gap
    model = _model()
    result = identifiability_analysis(model, estimates, cost=cost, cost_method="gap")
    assert result.n_bad_fit_removed == 0


def test_unknown_cost_method_raises():
    model = _model()
    estimates = np.zeros((5, 2))
    with pytest.raises(ValueError, match="Unknown cost_method"):
        identifiability_analysis(model, estimates, cost=np.zeros(5), cost_method="bogus")


def test_min_keep_floor_prevents_degenerate_filter():
    # A geometric cost spread means a 10% rtol would keep only the single best-cost run --
    # min_keep should force the filter to leave at least that many runs instead.
    rng = np.random.default_rng(10)
    estimates = rng.uniform(0, 10, size=(10, 2))
    cost = np.array([1.0 * (1.5**i) for i in range(10)])
    model = _model()
    result = identifiability_analysis(model, estimates, cost=cost, cost_rtol=0.1, min_keep=4)
    assert result.n_bad_fit_removed == 6  # kept exactly the min_keep=4 best-cost runs


def test_min_keep_not_triggered_when_filter_already_lenient():
    rng = np.random.default_rng(12)
    estimates = rng.uniform(0, 10, size=(20, 2))
    cost = rng.uniform(1.0, 1.02, size=20)  # all within rtol of each other
    model = _model()
    result = identifiability_analysis(model, estimates, cost=cost, min_keep=3)
    assert result.n_bad_fit_removed == 0


def test_outlier_removal_after_clustering_does_not_destroy_minor_cluster():
    # Regression test for the fix: outlier removal now runs AFTER clustering (and only within the
    # dominant cluster), so a genuine but smaller second basin must survive even with
    # outlier=True -- the old order (global Mahalanobis outlier removal before clustering) risked
    # treating the minor basin as outliers relative to the pooled mean/covariance and deleting it
    # before clustering ever got a chance to find it.
    rng = np.random.default_rng(8)
    dominant = rng.normal([2.0, 2.0], 0.1, size=(90, 2))
    minor = rng.normal([8.0, 8.0], 0.1, size=(10, 2))
    estimates = np.vstack([dominant, minor])
    model = _model()

    result = identifiability_analysis(model, estimates, cluster=True, outlier=True, seed=0)

    assert result.cluster.num_clusters == 2
    dominant_size = int(np.max(result.cluster.cluster_sizes))
    assert result.cluster.dominant_cluster == int(np.argmax(result.cluster.cluster_sizes))
    assert dominant_size >= 80  # the larger basin survived essentially intact
    # Outlier removal was scoped to the dominant cluster only -- it cannot have removed more
    # points than that cluster contained, which would be the signature of the old bug (the whole
    # minor cluster getting swept up as "outliers" relative to the global pooled distribution).
    assert result.n_outliers_removed < dominant_size


def test_correlation_undefined_below_min_corr_n():
    # A tiny dominant cluster (2 points) makes correlation trivially degenerate -- any 2 points
    # correlate at exactly +-1 regardless of any real relationship -- so it must be reported as
    # undefined (NaN) rather than a number that looks meaningful but isn't.
    model = _model()
    estimates = np.array([[1.0, 2.0], [1.1, 2.2], [1.2, 2.4]])  # perfectly correlated, n=3 < default min_corr_n=5

    result = identifiability_analysis(model, estimates)

    assert result.correlation_reliable is False
    assert np.all(np.isnan(result.correlation[~np.eye(2, dtype=bool)]))
    # Falls back to interval width alone -- still finite, not NaN-poisoned.
    assert np.all(np.isfinite(result.index))


def test_correlation_reliable_once_min_corr_n_met():
    rng = np.random.default_rng(3)
    a = rng.normal(5.0, 0.1, size=10)
    b = 2 * a + rng.normal(0, 0.01, size=10)  # strongly correlated
    model = _model()

    result = identifiability_analysis(model, np.column_stack([a, b]), min_corr_n=5)

    assert result.correlation_reliable is True
    assert abs(result.correlation[0, 1]) > 0.9


def test_min_corr_n_is_configurable():
    model = _model()
    estimates = np.array([[1.0, 2.0], [1.1, 2.2], [1.2, 2.4]])

    result = identifiability_analysis(model, estimates, min_corr_n=3)

    assert result.correlation_reliable is True
    assert not np.any(np.isnan(result.correlation))


def test_plot_identifiability_graph_no_edges_when_correlation_unreliable():
    pytest.importorskip("matplotlib")
    from gsua_csb import plot_identifiability_graph

    model = _model()
    estimates = np.array([[1.0, 2.0], [1.1, 2.2]])  # n=2, below default min_corr_n
    result = identifiability_analysis(model, estimates)

    ax = plot_identifiability_graph(result)
    # No LineCollection with actual edges should be added when correlation is undefined.
    from matplotlib.collections import LineCollection
    edge_collections = [c for c in ax.collections if isinstance(c, LineCollection)]
    assert len(edge_collections) == 0


def test_plot_identifiability_graph_draws_edges_for_strong_correlation():
    pytest.importorskip("matplotlib")
    from gsua_csb import plot_identifiability_graph

    rng = np.random.default_rng(4)
    a = rng.normal(5.0, 0.1, size=10)
    b = 2 * a + rng.normal(0, 0.01, size=10)
    model = _model()
    result = identifiability_analysis(model, np.column_stack([a, b]), min_corr_n=5)

    ax = plot_identifiability_graph(result)
    from matplotlib.collections import LineCollection
    edge_collections = [c for c in ax.collections if isinstance(c, LineCollection)]
    assert len(edge_collections) == 1
    assert len(edge_collections[0].get_segments()) == 1  # one edge between the two params


class TestEstimatesUsed:
    """`range` is a lossy per-parameter summary; the points behind it must survive.

    They are what `design_matrix(method="joint")` samples to preserve the correlation
    structure, so they have to reflect every filter that shaped `range` -- not the raw input.
    """

    def test_returns_the_points_behind_the_statistics(self):
        rng = np.random.default_rng(0)
        estimates = rng.normal(5.0, 0.5, size=(20, 2))
        result = identifiability_analysis(_model(), estimates)
        np.testing.assert_allclose(result.estimates_used, estimates)

    def test_reflects_fit_quality_filtering(self):
        rng = np.random.default_rng(1)
        estimates = rng.normal(5.0, 0.2, size=(12, 2))
        cost = np.concatenate([np.full(10, 1.0), np.full(2, 500.0)])
        result = identifiability_analysis(_model(), estimates, cost=cost, cost_rtol=0.1)
        assert result.estimates_used.shape[0] == 12 - result.n_bad_fit_removed
        assert result.n_bad_fit_removed == 2

    def test_feeds_joint_sampling_end_to_end(self):
        from gsua_csb import design_matrix

        rng = np.random.default_rng(2)
        a = rng.uniform(1.0, 4.0, size=30)
        estimates = np.column_stack([a, 8.0 / a])  # confounded: a*b == 8
        model = _model()
        result = identifiability_analysis(model, estimates)

        M = design_matrix(model, 500, "joint", 0, pool=result.estimates_used)
        assert np.abs(M[:, 0] * M[:, 1] - 8.0).max() < 1e-10


def test_flat_parameter_flagged_by_spread_index_not_by_legacy_ci():
    # A parameter scattered across its whole prior but UNCORRELATED and with a well-pinned median:
    # the legacy "ci" index rates it as identified (its median CI shrinks with n), while the default
    # "spread" index correctly flags it. This is the #4 fix (flat initial-condition parameters like
    # the SIR R0 that vary widely without changing the cost).
    rng = np.random.default_rng(42)
    a = 5.0 + rng.normal(0, 0.01, size=300)   # tightly identified
    b = rng.uniform(0, 10, size=300)          # flat across the whole prior, uncorrelated
    estimates = np.column_stack([a, b])
    model = _model()

    spread = identifiability_analysis(model, estimates, index_method="spread")
    legacy = identifiability_analysis(model, estimates, index_method="ci")

    assert spread.index_method == "spread"
    assert spread.index[1] > legacy.index[1]   # spread exposes the flat parameter the CI index hides
    assert spread.index[1] > 0.5               # correctly flagged as poorly identified
    assert spread.index[0] < 0.4               # the genuinely identified parameter stays low


def test_unknown_index_method_raises():
    model = _model()
    estimates = np.zeros((5, 2))
    with pytest.raises(ValueError, match="Unknown index_method"):
        identifiability_analysis(model, estimates, index_method="bogus")


def test_per_cluster_fields_populated():
    # #1: each cluster gets its own range/index/estimates/median, not only the dominant one.
    rng = np.random.default_rng(5)
    basin1 = rng.normal([2.0, 2.0], 0.1, size=(60, 2))
    basin2 = rng.normal([8.0, 8.0], 0.1, size=(60, 2))
    estimates = np.vstack([basin1, basin2])
    result = identifiability_analysis(_model(), estimates, cluster=True, seed=0)

    ci = result.cluster
    assert ci.num_clusters == 2
    assert len(ci.ranges) == 2 and len(ci.indices) == 2
    assert len(ci.estimates) == 2 and len(ci.medians) == 2
    assert ci.ranges[0].shape == (2, 2)
    assert ci.indices[0].shape == (2,)
    assert sum(e.shape[0] for e in ci.estimates) == 120
    # Each cluster's median sits near its own basin centre.
    centres = np.array([m for m in ci.medians])
    assert min(np.linalg.norm(centres - [2, 2], axis=1)) < 0.5
    assert min(np.linalg.norm(centres - [8, 8], axis=1)) < 0.5


def test_cost_filter_mask_and_labels_full():
    # #2: clusterInfo.kept marks surviving columns and labels_full is over the ORIGINAL rows with
    # NaN for cost-dropped runs.
    rng = np.random.default_rng(6)
    good = rng.normal([5.0, 5.0], 0.05, size=(30, 2))
    bad = rng.uniform(0, 10, size=(5, 2))
    estimates = np.vstack([good, bad])
    cost = np.concatenate([np.full(30, 1e-3), np.full(5, 1e3)])

    result = identifiability_analysis(_model(), estimates, cost=cost)
    ci = result.cluster
    assert ci.kept.shape == (35,)
    assert ci.kept.sum() == 30
    assert np.all(np.isnan(ci.labels_full[~ci.kept]))
    assert np.all(~np.isnan(ci.labels_full[ci.kept]))


def test_silhouette_by_k_recorded():
    # #6: the mean silhouette for every tested K is reported, not only the chosen one.
    rng = np.random.default_rng(5)
    basin1 = rng.normal([2.0, 2.0], 0.1, size=(60, 2))
    basin2 = rng.normal([8.0, 8.0], 0.1, size=(60, 2))
    estimates = np.vstack([basin1, basin2])
    result = identifiability_analysis(_model(), estimates, cluster=True, max_k=5, seed=0)

    ci = result.cluster
    assert ci.silhouette_by_k is not None
    assert ci.silhouette_k is not None
    assert len(ci.silhouette_by_k) == len(ci.silhouette_k)
    assert list(ci.silhouette_k) == [2, 3, 4, 5]


def test_single_basin_has_one_per_cluster_entry():
    rng = np.random.default_rng(4)
    estimates = rng.normal([5.0, 5.0], 0.3, size=(50, 2))
    result = identifiability_analysis(_model(), estimates)
    ci = result.cluster
    assert ci.num_clusters == 1
    assert len(ci.ranges) == 1 and len(ci.estimates) == 1
    assert ci.estimates[0].shape[0] == 50
    assert np.all(ci.kept)


def test_n_kept_reported_and_warns_when_below_min_corr_n():
    # A cost filter leaving fewer than min_corr_n runs: correlation is undefined (all NaN
    # off-diagonal), a warning fires, and n_kept reports how many survived. OIKOS friction, 2026-12.
    rng = np.random.default_rng(0)
    m = UserFunctionModel(
        func=lambda p, t: np.array([[p[0] * np.exp(-p[1] * t) + p[2] * t + p[3]]]),
        names=["a", "b", "c", "d"],
        range=np.array([[0.0, 2.0], [0.0, 1.0], [0.0, 1.0], [0.0, 1.0]]),
        nominal=np.array([1.0, 0.3, 0.2, 0.1]),
        domain=np.array([0.0, 10.0]),
        output_names=["y"],
    )
    N = 20
    T_est = m.nominal[None, :] + 0.02 * rng.standard_normal((N, 4))
    cost = np.r_[0.001, 0.0012, 0.0015, np.linspace(0.05, 0.5, N - 3)]  # only 3 within rtol 0.1
    with pytest.warns(UserWarning, match="correlation is undefined"):
        ia = identifiability_analysis(m, T_est, cost=cost, seed=1)
    assert ia.n_kept == ia.estimates_used.shape[0] == 3
    assert ia.correlation_reliable is False
    assert np.all(np.isnan(ia.correlation[~np.eye(4, dtype=bool)]))
