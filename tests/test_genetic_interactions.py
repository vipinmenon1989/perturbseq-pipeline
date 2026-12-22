"""Pairwise genetic interaction stage (``genetic_interactions.enabled``).

The synthetic generator in ``make_synthetic_gi`` writes the response directly on
the scale the stage models, so the interaction of every (pair, gene) is known
exactly and the tests check recovery of that number, not merely that the code
runs. The statistical tests (calibration, type I error, FDR) are run over
several seeds and assert on the distribution.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy import sparse

sys.path.insert(0, str(Path(__file__).parent))
from make_synthetic import make_dataset  # noqa: E402
from make_synthetic_gi import NTC_LABEL, PairSpec, gi_config, make_gi_dataset  # noqa: E402
from test_high_moi_membership_stats import _base_cfg  # noqa: E402

from perturbseq_pipeline import genetic_interactions as gi  # noqa: E402
from perturbseq_pipeline.config import Config  # noqa: E402


def _run(pairs, **cfg_overrides):
    seed = cfg_overrides.pop("seed", 1)
    data_kwargs = {k: cfg_overrides.pop(k) for k in list(cfg_overrides) if k in
                   ("n_genes", "n_reference", "n_lanes", "n_replicates", "noise", "high_moi_background",
                    "constant_guide_burden", "batch_shift")}
    d = make_gi_dataset(pairs, seed=seed, **data_kwargs)
    cfg = gi_config(**cfg_overrides)
    return d, cfg, gi.run_genetic_interactions(d.adata, cfg)


def _row(frame, a, b):
    sel = frame[(frame["target_a"] == a) & (frame["target_b"] == b)]
    assert len(sel) == 1, f"expected one row for {a}:{b}, got {len(sel)}"
    return sel.iloc[0]


# ---------------------------------------------------------------------------
# 1. The contrast itself
# ---------------------------------------------------------------------------


def test_interaction_equals_the_four_group_contrast():
    """With no covariates the coefficient is exactly Y_AB - Y_A - Y_B + Y_ref."""
    d, cfg, res = _run(
        [PairSpec("A", "B", interaction=0.5, n_interaction_genes=10)],
        noise=0.0,
        n_lanes=1,
        **{"genetic_interactions.depth_covariate": False},
    )
    sig = res.significance
    sel = sig[(sig["target_a"] == "A") & (sig["target_b"] == "B")]
    manual = (
        sel["mean_ab_observed"] - sel["mean_a_only"] - sel["mean_b_only"] + sel["mean_reference"]
    ).to_numpy()
    np.testing.assert_allclose(sel["interaction_effect"].to_numpy(), manual, atol=1e-8)


def _label_constructs(adata, a, b, labels):
    """Give the A+B cells construct ids, leaving everything else untouched."""
    targets = [str(t) for t in adata.uns["membership_targets"]]
    M = sparse.csr_matrix(adata.obsm["perturbation_membership"]).toarray()
    ab = (M[:, targets.index(a)] > 0) & (M[:, targets.index(b)] > 0)
    col = np.array(["single"] * adata.n_obs, dtype=object)
    idx = np.flatnonzero(ab)
    for k, j in enumerate(idx):
        col[j] = labels[k % len(labels)]
    adata.obs["pair_assignment"] = pd.Categorical(col)
    return ab


def test_interaction_scope_reports_construct_level_when_one_construct_delivers_the_pair():
    """Norman's case: a single construct per double, so the pair is construct-level only."""
    d, cfg, _ = _run([PairSpec("A", "B", interaction=0.5)], seed=71)
    _label_constructs(d.adata, "A", "B", ["A_B_c1"])
    res = gi.run_genetic_interactions(d.adata, cfg)
    row = _row(res.coverage, "A", "B")
    assert row["n_constructs_ab"] == 1
    assert row["interaction_scope"] == gi.SCOPE_CONSTRUCT


def test_interaction_scope_reports_construct_replicated_with_two_constructs():
    """Two realisations of A+B: a construct offset is no longer collinear with the interaction."""
    d, cfg, _ = _run([PairSpec("A", "B", interaction=0.5)], seed=71)
    _label_constructs(d.adata, "A", "B", ["A_B_c1", "A_B_c2"])
    res = gi.run_genetic_interactions(d.adata, cfg)
    row = _row(res.coverage, "A", "B")
    assert row["n_constructs_ab"] == 2
    assert row["interaction_scope"] == gi.SCOPE_CONSTRUCT_REPLICATED


def test_interaction_scope_is_descriptive_and_changes_no_estimate():
    """The qualifier is read off the design. It must not touch the fit.

    This is the regression guard for the schema change: the same data, with and
    without construct annotation, must give identical effects, standard errors,
    p-values and FDRs - only the new column differs.
    """
    d, cfg, before = _run([PairSpec("A", "B", interaction=0.5)], seed=71)
    _label_constructs(d.adata, "A", "B", ["A_B_c1", "A_B_c2"])
    after = gi.run_genetic_interactions(d.adata, cfg)

    key = ["target_a", "target_b", "gene"]
    lhs = before.significance.sort_values(key).reset_index(drop=True)
    rhs = after.significance.sort_values(key).reset_index(drop=True)
    assert list(lhs.columns) == list(rhs.columns)
    for col in ("interaction_effect", "standard_error", "ci_low", "ci_high", "pval", "fdr"):
        np.testing.assert_array_equal(lhs[col].to_numpy(), rhs[col].to_numpy())
    np.testing.assert_array_equal(
        before.effect_matrix.to_numpy(), after.effect_matrix.to_numpy()
    )
    # the coverage table gains nothing but the qualifier and the construct count
    changed = {
        c for c in before.coverage.columns
        if not before.coverage[c].equals(after.coverage[c])
    }
    assert changed <= {"interaction_scope", "n_constructs_ab"}


def test_interaction_scope_is_independent_cooccurrence_in_high_moi():
    """Random co-occurrence is not construct-confounded, and says so."""
    _, _, res = _run(
        [PairSpec("A", "B", interaction=-0.7, n_a=250, n_b=250, n_ab=250)],
        high_moi_background=6,
        n_reference=600,
        seed=23,
        **{"genetic_interactions.method": "high_moi"},
    )
    assert _row(res.coverage, "A", "B")["interaction_scope"] == gi.SCOPE_INDEPENDENT


def test_interaction_scope_is_not_separable_without_construct_annotation():
    """No construct column, designed mode: the question cannot be answered."""
    _, _, res = _run([PairSpec("A", "B", interaction=0.5)], seed=71)
    row = _row(res.coverage, "A", "B")
    assert bool(row["fitted"])
    assert row["interaction_scope"] == gi.SCOPE_UNKNOWN


def test_interaction_scope_is_not_separable_for_a_refused_pair():
    """A pair that is never fitted carries no scope claim."""
    _, _, res = _run([PairSpec("A", "B", interaction=0.0, n_ab=3)], seed=72)
    row = _row(res.coverage, "A", "B")
    assert not bool(row["fitted"])
    assert row["interaction_scope"] == gi.SCOPE_UNKNOWN


def test_known_numeric_example_on_the_normalized_scale():
    """The 'control 100, A 80, B 70, observed 20' example recovers an interaction of -30."""
    n = 60
    base = np.concatenate([np.full(n, 0), np.full(n, 1), np.full(n, 2), np.full(n, 3)])
    y = np.where(base == 0, 100.0, np.where(base == 1, 80.0, np.where(base == 2, 70.0, 20.0)))
    T = np.zeros((4 * n, 3), dtype=np.int8)
    T[base == 1, 0] = 1
    T[base == 2, 1] = 1
    T[base == 3, 0] = 1
    T[base == 3, 1] = 1
    T[base == 0, 2] = 1
    import anndata as ad

    obs = pd.DataFrame(
        {
            "is_ntc_only": base == 0,
            "perturbation_class": np.where(base == 0, "non-targeting", "targeting"),
            "total_counts": np.full(4 * n, 1000.0),
        },
        index=[f"c{i}" for i in range(4 * n)],
    )
    lognorm = np.log1p(y)[:, None] * np.ones((1, 4))
    a = ad.AnnData(X=sparse.csr_matrix(np.expm1(lognorm)), obs=obs, var=pd.DataFrame(index=list("WXYZ")))
    a.layers["lognorm"] = lognorm
    a.obsm["perturbation_membership"] = sparse.csr_matrix(T)
    a.uns["membership_targets"] = ["A", "B", NTC_LABEL]
    cfg = gi_config(
        **{
            "genetic_interactions.response_scale": "normalized",
            "genetic_interactions.genes": "all",
            "genetic_interactions.batch_key": None,
            "genetic_interactions.depth_covariate": False,
            "genetic_interactions.min_cells_reference": 10,
        }
    )
    res = gi.run_genetic_interactions(a, cfg)
    eff = res.effect_matrix.loc["A:B"]
    np.testing.assert_allclose(eff.to_numpy(), -30.0, atol=1e-6)


def test_pair_order_does_not_change_the_result():
    """A+B and B+A are the same hypothesis and give the same numbers."""
    d = make_gi_dataset([PairSpec("A", "B", interaction=-0.5)], seed=3)
    r1 = gi.run_genetic_interactions(d.adata, gi_config(**{"genetic_interactions.pairs": [["A", "B"]]}))
    r2 = gi.run_genetic_interactions(d.adata, gi_config(**{"genetic_interactions.pairs": [["B", "A"]]}))
    np.testing.assert_allclose(r1.effect_matrix.to_numpy(), r2.effect_matrix.to_numpy(), atol=1e-10)
    assert list(r1.effect_matrix.index) == list(r2.effect_matrix.index) == ["A:B"]


# ---------------------------------------------------------------------------
# 2. Effect recovery
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("truth", [-0.8, -0.3, 0.0, 0.4, 0.9])
def test_effect_recovery_across_signs(truth):
    d, cfg, res = _run([PairSpec("A", "B", interaction=truth, n_interaction_genes=20)], seed=7)
    est = res.effect_matrix.loc["A:B"]
    planted = d.truth.set_index("gene")["interaction"].reindex(est.index).to_numpy()
    on_truth = est.to_numpy()[planted != 0]
    on_null = est.to_numpy()[planted == 0]
    if truth != 0:
        assert abs(on_truth.mean() - truth) < 0.1, f"bias {on_truth.mean() - truth:.3f}"
    assert abs(on_null.mean()) < 0.06
    rmse = float(np.sqrt(np.mean((est.to_numpy() - planted) ** 2)))
    assert rmse < 0.12, rmse


def test_additive_null_is_not_called():
    """Strong, real main effects with an exactly additive joint response make no calls."""
    _, _, res = _run(
        [PairSpec("A", "B", interaction=0.0, effect_a=1.2, effect_b=-1.0, n_effect_genes=60)], seed=11
    )
    row = _row(res.summary, "A", "B")
    assert row["n_significant_positive"] + row["n_significant_negative"] <= 2
    assert row["pair_pvalue_resample"] > 0.05


def test_strong_main_effects_do_not_leak_into_the_interaction():
    """Main effects are recovered and the interaction stays at zero."""
    d, cfg, res = _run(
        [PairSpec("A", "B", interaction=0.0, effect_a=1.5, effect_b=1.5, n_effect_genes=50)], seed=13
    )
    sig = res.significance
    assert sig["main_effect_a"].abs().max() > 1.0  # the main effect is really there
    assert sig["interaction_effect"].abs().mean() < 0.08


def test_sign_concordance_over_many_seeds():
    signs = []
    for seed in range(6):
        d, _, res = _run([PairSpec("A", "B", interaction=-0.7, n_interaction_genes=20)], seed=seed)
        est = res.effect_matrix.loc["A:B"]
        planted = d.truth.set_index("gene")["interaction"].reindex(est.index)
        signs.append(float(np.mean(np.sign(est[planted != 0]) == -1)))
    assert min(signs) > 0.9, signs


# ---------------------------------------------------------------------------
# 3. Refusal framework
# ---------------------------------------------------------------------------


def test_same_target_is_not_an_interaction():
    """Two guides against one gene are not a pair; the stage refuses explicitly."""
    d = make_gi_dataset([PairSpec("A", "B", interaction=0.0)], seed=2)
    cfg = gi_config(**{"genetic_interactions.pairs": [["A", "A"]]})
    res = gi.run_genetic_interactions(d.adata, cfg)
    row = _row(res.coverage, "A", "A")
    assert row["feasibility"] == gi.STATUS_NOT_SUPPORTED
    assert "same target" in row["reason"]
    assert res.effect_matrix.empty


def test_several_guides_of_one_target_collapse_to_one_column():
    """The membership matrix is per target, so two guides of A cannot pair with each other."""
    d = make_gi_dataset([PairSpec("A", "B", interaction=0.0)], seed=2)
    mem = gi.build_membership(d.adata, gi_config())
    assert "A" in mem.targets and NTC_LABEL not in mem.targets
    assert len(mem.targets) == len(set(mem.targets))


def test_perfect_cooccurrence_is_refused_not_ridged_away():
    _, _, res = _run([PairSpec("A", "B", interaction=0.5, perfectly_cooccurring=True)], seed=5)
    row = _row(res.coverage, "A", "B")
    assert row["feasibility"] in (gi.STATUS_NOT_IDENTIFIABLE, gi.STATUS_INSUFFICIENT)
    assert "A:B" not in res.effect_matrix.index  # never written as a zero interaction


def test_undercovered_pair_is_refused():
    _, _, res = _run([PairSpec("A", "B", interaction=0.9, n_ab=4)], seed=5)
    row = _row(res.coverage, "A", "B")
    assert row["feasibility"] == gi.STATUS_INSUFFICIENT
    assert "n_cells_ab" in row["reason"]
    assert "A:B" not in res.effect_matrix.index


def test_missing_reference_group_is_refused():
    _, _, res = _run([PairSpec("A", "B", interaction=0.5)], n_reference=10, seed=5)
    row = _row(res.coverage, "A", "B")
    assert row["feasibility"] == gi.STATUS_NO_REFERENCE


def test_guide_burden_confounding_is_detected():
    """When burden tracks the product term exactly the pair is CONFOUNDED, not silently fitted."""
    _, _, res = _run([PairSpec("A", "B", interaction=0.5)], constant_guide_burden=False, seed=5)
    row = _row(res.coverage, "A", "B")
    assert row["feasibility"] == gi.STATUS_CONFOUNDED
    assert "guide burden" in row["reason"]


def test_batch_confounding_is_detected():
    d = make_gi_dataset([PairSpec("A", "B", interaction=0.5)], seed=5, n_lanes=2)
    # put every double-perturbation cell in one lane
    ab = d.adata.obs["design_group"].to_numpy() == "ab"
    lanes = d.adata.obs["lane_id"].to_numpy().copy()
    lanes[ab] = "lane1"
    d.adata.obs["lane_id"] = lanes
    res = gi.run_genetic_interactions(d.adata, gi_config())
    row = _row(res.coverage, "A", "B")
    assert row["feasibility"] == gi.STATUS_CONFOUNDED
    assert "lane" in row["reason"]


def test_refused_pairs_are_absent_from_the_effect_matrix_not_zero():
    _, _, res = _run(
        [PairSpec("A", "B", interaction=0.6), PairSpec("C", "D", interaction=0.6, n_ab=3)], seed=9
    )
    assert "A:B" in res.effect_matrix.index
    assert "C:D" not in res.effect_matrix.index
    assert _row(res.coverage, "C", "D")["feasibility"] == gi.STATUS_INSUFFICIENT


def test_single_guide_mode_yields_no_pairs():
    """One target per cell can never produce a co-occurring pair; the stage says so."""
    d = make_gi_dataset([PairSpec("A", "B", interaction=0.5)], seed=4)
    del d.adata.obsm["perturbation_membership"]
    del d.adata.uns["membership_targets"]
    cfg = gi_config(**{"guides.assignment_mode": "single_guide", "guides.ntc_label": NTC_LABEL})
    assert gi.run_genetic_interactions(d.adata, cfg) is None


# ---------------------------------------------------------------------------
# 4. Negative controls, calibration and multiple testing
# ---------------------------------------------------------------------------


def test_negative_control_pairs_are_calibrated_and_separate():
    d, cfg, res = _run([PairSpec("A", "B", interaction=0.0), PairSpec("C", "D", interaction=0.6)], seed=17)
    ctrl = res.control_significance
    assert not ctrl.empty
    assert ctrl["target_b"].str.startswith(gi.PSEUDO_PREFIX).all()
    # control pairs never appear among the reported pairs
    assert not res.effect_matrix.index.str.contains(gi.PSEUDO_PREFIX).any()
    assert not res.summary["target_b"].str.startswith(gi.PSEUDO_PREFIX).any()
    frac = float((ctrl["pval"] < 0.05).mean())
    assert frac < 0.15, f"negative-control p<0.05 rate {frac:.3f}"


def test_type_one_error_under_a_realistic_null():
    """Over several seeds, a pair with real main effects and no interaction is rarely called."""
    rates = []
    for seed in range(5):
        _, _, res = _run(
            [PairSpec("A", "B", interaction=0.0, effect_a=1.0, effect_b=-0.8, n_effect_genes=50)], seed=seed
        )
        sig = res.significance
        rates.append(float(sig["pval"].lt(0.05).mean()))
    assert np.mean(rates) < 0.12, rates


def test_empirical_fdr_of_the_call_set_is_reported_and_small():
    d, _, res = _run([PairSpec("A", "B", interaction=-0.7, n_interaction_genes=20)], seed=21)
    row = _row(res.summary, "A", "B")
    assert row["n_significant_negative"] >= 10
    assert row["empirical_fdr_of_calls"] < 0.3


def test_bh_families_are_exactly_what_they_claim():
    """``global`` is BH over the pooled hypotheses, ``pair`` is BH within each pair."""
    from perturbseq_pipeline.perturbation import benjamini_hochberg

    pairs = [PairSpec("A", "B", interaction=0.0), PairSpec("C", "D", interaction=0.4)]
    _, _, g = _run(pairs, seed=31, **{"genetic_interactions.fdr_scope": "global"})
    _, _, p = _run(pairs, seed=31, **{"genetic_interactions.fdr_scope": "pair"})
    gs = g.significance.sort_values(["target_a", "target_b", "gene"])
    ps = p.significance.sort_values(["target_a", "target_b", "gene"])
    np.testing.assert_allclose(gs["pval"].to_numpy(), ps["pval"].to_numpy(), atol=1e-12)
    np.testing.assert_allclose(
        gs["fdr"].to_numpy(), benjamini_hochberg(gs["pval"].to_numpy()), atol=1e-12
    )
    within = np.concatenate(
        [benjamini_hochberg(grp["pval"].to_numpy()) for _, grp in ps.groupby(["target_a", "target_b"], sort=True)]
    )
    np.testing.assert_allclose(ps["fdr"].to_numpy(), within, atol=1e-12)
    assert (g.qc.set_index("metric").loc["multiple_testing_family", "value"]
            != p.qc.set_index("metric").loc["multiple_testing_family", "value"])


def test_fdr_is_monotone_in_the_pvalue():
    _, _, res = _run([PairSpec("A", "B", interaction=0.5)], seed=33)
    s = res.significance.sort_values("pval")
    assert (np.diff(s["fdr"].to_numpy()) >= -1e-12).all()


def test_confidence_intervals_cover_the_truth():
    d, _, res = _run([PairSpec("A", "B", interaction=-0.6, n_interaction_genes=30)], seed=41)
    sig = res.significance
    planted = d.truth.set_index("gene")["interaction"]
    truth = planted.reindex(sig["gene"]).to_numpy()
    covered = (sig["ci_low"].to_numpy() <= truth) & (truth <= sig["ci_high"].to_numpy())
    assert covered.mean() > 0.88, covered.mean()


# ---------------------------------------------------------------------------
# 5. High-MOI mode
# ---------------------------------------------------------------------------


def test_high_moi_background_does_not_break_recovery():
    d, cfg, res = _run(
        [PairSpec("A", "B", interaction=-0.7, n_interaction_genes=20, n_a=250, n_b=250, n_ab=250)],
        high_moi_background=6,
        n_reference=600,
        seed=23,
        **{"genetic_interactions.method": "high_moi"},
    )
    assert res.info["design_mode"] == "high_moi"
    est = res.effect_matrix.loc["A:B"]
    planted = d.truth.set_index("gene")["interaction"].reindex(est.index)
    assert abs(float(est[planted != 0].mean()) + 0.7) < 0.15
    assert abs(float(est[planted == 0].mean())) < 0.08
    qc = res.qc.set_index("metric")["value"]
    assert qc["design_mode"] == "high_moi"


def test_auto_mode_refuses_to_guess():
    d = make_gi_dataset([PairSpec("A", "B", interaction=0.0)], high_moi_background=6, seed=25)
    cfg = gi_config(**{"guides.assignment_mode": "single_guide", "guides.ntc_label": NTC_LABEL})
    mem = gi.build_membership(d.adata, cfg)
    with pytest.raises(ValueError, match="cannot determine the experimental design"):
        gi.resolve_mode(cfg, mem)


def test_high_moi_nuisance_targets_are_carried():
    d, cfg, res = _run(
        [PairSpec("A", "B", interaction=0.0, n_a=250, n_b=250, n_ab=250)],
        high_moi_background=5,
        n_reference=500,
        seed=27,
        **{"genetic_interactions.method": "high_moi"},
    )
    row = _row(res.coverage, "A", "B")
    assert row["n_nuisance_targets"] >= 1


# ---------------------------------------------------------------------------
# 6. Replicates
# ---------------------------------------------------------------------------


def test_replicate_level_inference_is_used_when_available():
    d, cfg, res = _run(
        [PairSpec("A", "B", interaction=-0.7, n_a=400, n_b=400, n_ab=400, n_interaction_genes=20)],
        n_replicates=4,
        n_reference=800,
        seed=43,
        **{"genetic_interactions.replicate_key": "replicate"},
    )
    row = _row(res.summary, "A", "B")
    assert row["inference_level"] == "replicate"
    assert row["inference_method"] == "replicate_t"
    assert row["n_replicates_used"] == 4
    assert _row(res.coverage, "A", "B")["feasibility"] == gi.STATUS_TESTABLE
    assert row["n_significant_negative"] >= 5


def test_without_replicates_the_result_is_marked_exploratory():
    _, _, res = _run([PairSpec("A", "B", interaction=-0.6)], seed=45)
    row = _row(res.summary, "A", "B")
    assert row["feasibility"] == gi.STATUS_EXPLORATORY
    assert row["inference_level"] == "cell"
    assert "within_screen_inference" in row["flags"]


def test_require_replicates_refuses_without_them():
    d = make_gi_dataset([PairSpec("A", "B", interaction=-0.6)], seed=47, n_replicates=2)
    cfg = gi_config(
        **{
            "genetic_interactions.replicate_key": "replicate",
            "genetic_interactions.require_replicates": True,
            "genetic_interactions.min_replicates": 5,
        }
    )
    res = gi.run_genetic_interactions(d.adata, cfg)
    assert _row(res.coverage, "A", "B")["feasibility"] == gi.STATUS_EXPLORATORY


# ---------------------------------------------------------------------------
# 7. Engineering
# ---------------------------------------------------------------------------


def test_execution_is_deterministic():
    d = make_gi_dataset([PairSpec("A", "B", interaction=-0.5)], seed=51)
    a = gi.run_genetic_interactions(d.adata, gi_config())
    b = gi.run_genetic_interactions(d.adata, gi_config())
    pd.testing.assert_frame_equal(a.effect_matrix, b.effect_matrix)
    pd.testing.assert_frame_equal(
        a.summary.drop(columns=["limitations"]), b.summary.drop(columns=["limitations"])
    )
    pd.testing.assert_frame_equal(a.significance, b.significance)


def test_sparse_and_dense_responses_agree():
    d = make_gi_dataset([PairSpec("A", "B", interaction=-0.5)], seed=53)
    dense = gi.run_genetic_interactions(d.adata, gi_config())
    d.adata.layers["lognorm"] = sparse.csr_matrix(d.adata.layers["lognorm"])
    spa = gi.run_genetic_interactions(d.adata, gi_config())
    np.testing.assert_allclose(dense.effect_matrix.to_numpy(), spa.effect_matrix.to_numpy(), atol=1e-10)


def test_gene_chunking_does_not_change_the_result():
    d = make_gi_dataset([PairSpec("A", "B", interaction=-0.5)], seed=55)
    one = gi_config()
    one.scaling.effect_gene_chunk = 10_000
    many = gi_config()
    many.scaling.effect_gene_chunk = 7
    np.testing.assert_allclose(
        gi.run_genetic_interactions(d.adata, one).effect_matrix.to_numpy(),
        gi.run_genetic_interactions(d.adata, many).effect_matrix.to_numpy(),
        atol=1e-10,
    )


def test_missing_metadata_is_handled_gracefully():
    d = make_gi_dataset([PairSpec("A", "B", interaction=-0.5)], seed=57)
    for col in ("lane_id", "n_guides_assigned", "is_ntc_only"):
        del d.adata.obs[col]
    res = gi.run_genetic_interactions(d.adata, gi_config())
    assert "A:B" in res.effect_matrix.index
    qc = res.qc.set_index("metric")["value"]
    assert qc["batch_key"] == "lane_id"  # requested but absent: recorded, not fatal
    assert "random partition" in qc["resampling_blocks"]


def test_missing_total_counts_is_a_clear_error():
    d = make_gi_dataset([PairSpec("A", "B", interaction=0.0)], seed=59)
    del d.adata.obs["total_counts"]
    with pytest.raises(ValueError, match="total_counts"):
        gi.run_genetic_interactions(d.adata, gi_config())


def test_response_scale_changes_the_estimand():
    d = make_gi_dataset([PairSpec("A", "B", interaction=-0.6)], seed=61)
    log = gi.run_genetic_interactions(d.adata, gi_config())
    lin = gi.run_genetic_interactions(
        d.adata, gi_config(**{"genetic_interactions.response_scale": "normalized"})
    )
    assert not np.allclose(log.effect_matrix.to_numpy(), lin.effect_matrix.to_numpy())
    assert log.significance["response_scale"].unique().tolist() == ["lognorm"]
    assert lin.significance["response_scale"].unique().tolist() == ["normalized"]


def test_burden_sensitivity_is_reported():
    """Every fitted pair carries the estimate from the model without guide burden."""
    d = make_gi_dataset([PairSpec("A", "B", interaction=-0.5)], seed=63)
    rng = np.random.default_rng(1)
    d.adata.obs["n_guides_assigned"] = rng.integers(1, 6, size=d.adata.n_obs).astype(float)
    res = gi.run_genetic_interactions(d.adata, gi_config())
    sig = res.significance
    assert "effect_without_guide_burden" in sig.columns
    assert sig["effect_without_guide_burden"].notna().all()
    # the burden column is informative here, so it is kept and the two differ
    assert not np.allclose(
        sig["effect_without_guide_burden"].to_numpy(), sig["interaction_effect"].to_numpy()
    )
    qc = res.qc.set_index("metric")["value"]
    assert "burden_sensitivity_max_abs_shift" in qc.index


def test_output_schema_is_stable():
    _, _, res = _run([PairSpec("A", "B", interaction=-0.5)], seed=65)
    assert {
        "target_a",
        "target_b",
        "feasibility",
        "reason",
        "fitted",
        "n_cells_a_only",
        "n_cells_b_only",
        "n_cells_ab",
        "n_cells_reference",
        "interaction_scope",
    } <= set(res.coverage.columns)
    assert {
        "target_a",
        "target_b",
        "gene",
        "interaction_effect",
        "standard_error",
        "ci_low",
        "ci_high",
        "pval",
        "fdr",
        "inference_method",
        "inference_level",
        "response_scale",
        "flags",
    } <= set(res.significance.columns)
    assert {
        "n_genes_evaluated",
        "n_significant_positive",
        "n_significant_negative",
        "interaction_magnitude_rms",
        "pattern",
        "interpretation",
        "limitations",
    } <= set(res.summary.columns)
    assert {"metric", "value"} == set(res.qc.columns)


# ---------------------------------------------------------------------------
# 8. Configuration and orchestration
# ---------------------------------------------------------------------------


def test_higher_order_is_rejected():
    with pytest.raises(ValueError, match="max_order"):
        Config.from_dict(
            {"input": {"h5ad": "x.h5ad"}, "genetic_interactions": {"enabled": True, "max_order": 3}}
        ).validate()


def test_end_to_end_pipeline_run(tmp_path):
    from perturbseq_pipeline.cli import run_pipeline

    data = make_dataset(tmp_path / "synthetic", n_lanes=2, n_cells=300, moi=4)
    cfg = _base_cfg(data, tmp_path / "run", assignment_mode="high_moi", high_moi={"min_umi": 5})
    cfg.modules.program_enrichment.enabled = False
    cfg.genetic_interactions.enabled = True
    cfg.genetic_interactions.genes = "all"
    cfg.genetic_interactions.method = "high_moi"
    cfg.genetic_interactions.n_resamples = 30
    cfg.genetic_interactions.min_cells_single = 5
    cfg.genetic_interactions.min_cells_joint = 5
    cfg.genetic_interactions.min_cells_reference = 5
    cfg.validate()
    result = run_pipeline(cfg)
    tabledir = Path(cfg.run.outdir) / "tables"
    cov = pd.read_csv(tabledir / "interaction_coverage.csv")
    assert not cov.empty and "feasibility" in cov.columns
    qc = pd.read_csv(tabledir / "interaction_qc.csv").set_index("metric")["value"]
    assert qc["design_mode"] == "high_moi"
    status = result.module_status.set_index("module")["status"]
    assert status["genetic_interactions"] in ("completed", "skipped")
    if (tabledir / "interaction_effect_matrix.csv").exists():
        report = (Path(cfg.run.outdir) / "report.md").read_text()
        assert "Pairwise genetic interactions" in report
        html = (Path(cfg.run.outdir) / cfg.output.report_name).read_text()
        assert "genetic_interactions" in html
    # the stage is listed in the module status table even when it produces nothing
    assert "genetic_interactions" in set(result.module_status["module"])


def test_disabled_stage_writes_nothing_and_is_marked_disabled(tmp_path):
    from perturbseq_pipeline.cli import run_pipeline

    data = make_dataset(tmp_path / "synthetic", n_lanes=1, n_cells=250)
    cfg = _base_cfg(data, tmp_path / "run")
    cfg.modules.program_enrichment.enabled = False
    cfg.validate()
    assert cfg.genetic_interactions.enabled is False
    result = run_pipeline(cfg)
    tabledir = Path(cfg.run.outdir) / "tables"
    for name in (
        "interaction_coverage",
        "interaction_effect_matrix",
        "interaction_significance",
        "interaction_summary",
        "interaction_qc",
    ):
        assert not (tabledir / f"{name}.csv").exists()
    status = result.module_status.set_index("module")
    assert status.loc["genetic_interactions", "status"] == "disabled"
    report = (Path(cfg.run.outdir) / "report.md").read_text()
    # the stage is listed as disabled in the module-status table, but writes no section
    assert "departure of the joint response from the additive prediction" not in report
    assert "genetic_interactions.enabled: false" in report
    html = (Path(cfg.run.outdir) / cfg.output.report_name).read_text()
    assert 'id="genetic_interactions"' not in html


# ---------------------------------------------------------------------------
# 9. Calibration hazards found during validation
# ---------------------------------------------------------------------------


def test_guide_burden_is_dropped_when_the_design_already_explains_it():
    """In a high-MOI design the burden column is close to the membership row sum.

    Keeping it then adds no information and measurably inflates the type I error
    (0.047 -> 0.072 on this scenario during validation), so above
    ``max_burden_vif_r2`` it is dropped and the drop is recorded per pair.
    """
    _, _, res = _run(
        [PairSpec("A", "B", interaction=-0.5, n_a=250, n_b=250, n_ab=250)],
        high_moi_background=5,
        n_reference=500,
        constant_guide_burden=False,
        seed=63,
        **{"genetic_interactions.method": "high_moi"},
    )
    cov = res.coverage[~res.coverage["is_negative_control_pair"]]
    fitted = cov[cov["fitted"]]
    assert (fitted["burden_r2_on_design"] > 0.9).all()
    assert (fitted["burden_dropped_collinear"] == 1).all()
    qc = res.qc.set_index("metric")["value"]
    assert int(qc["burden_dropped_collinear_pairs"]) == len(fitted)


def test_guide_burden_is_kept_when_it_is_informative():
    d = make_gi_dataset([PairSpec("A", "B", interaction=-0.5)], seed=64)
    rng = np.random.default_rng(0)
    # a burden that is not a function of the membership
    d.adata.obs["n_guides_assigned"] = rng.integers(1, 6, size=d.adata.n_obs).astype(float)
    res = gi.run_genetic_interactions(d.adata, gi_config())
    cov = res.coverage[~res.coverage["is_negative_control_pair"]]
    row = cov[cov["fitted"]].iloc[0]
    assert row["burden_r2_on_design"] < 0.5
    assert row["burden_dropped_collinear"] == 0


def test_control_pseudo_targets_never_enter_a_real_pair_model():
    """The appended control columns live in the same matrix as the real targets.

    If they were allowed into the high-MOI nuisance set or the burden count, in a
    screen where control guides sit only in the reference cells the burden column
    would become a reference-group indicator and change the estimand.
    """
    d = make_gi_dataset(
        [PairSpec("A", "B", interaction=0.0, n_a=250, n_b=250, n_ab=250)],
        high_moi_background=3,
        n_reference=500,
        seed=67,
    )
    cfg = gi_config(**{"genetic_interactions.method": "high_moi"})
    mem = gi.build_membership(d.adata, cfg)
    ctx = gi._build_context(d.adata, cfg, mem, "high_moi")
    pseudo = gi._add_pseudo_targets(d.adata, cfg, mem)
    assert pseudo and mem.pseudo_mask.sum() == len(pseudo)
    design, status, _ = gi._assemble_design(ctx, cfg, "A", "B")
    assert design is not None
    assert not any(gi.PSEUDO_PREFIX in name for name in design.col_names)


def test_hc3_is_the_default_and_hc1_is_available():
    d = make_gi_dataset([PairSpec("A", "B", interaction=-0.5)], seed=69)
    assert gi_config().genetic_interactions.se_type == "hc3"
    hc3 = gi.run_genetic_interactions(d.adata, gi_config())
    hc1 = gi.run_genetic_interactions(d.adata, gi_config(**{"genetic_interactions.se_type": "hc1"}))
    # the point estimate does not depend on the variance estimator
    np.testing.assert_allclose(hc3.effect_matrix.to_numpy(), hc1.effect_matrix.to_numpy(), atol=1e-12)
    # HC3 divides residuals by 1 - leverage, so it is never the smaller error
    assert (hc3.significance["standard_error"].to_numpy()
            >= hc1.significance["standard_error"].to_numpy() - 1e-12).all()


def test_gaussian_multipliers_give_the_omnibus_null_its_dispersion():
    """Rademacher signs have v^2 = 1 exactly.

    The diagonal of a sum-of-squares statistic is then identical in every
    resample, which collapses the pair-level null. The effect is strongest with
    few blocks, so it is measured there: the Gaussian null must be clearly wider.
    """
    d = make_gi_dataset(
        [PairSpec("A", "B", interaction=0.0, effect_a=1.2, effect_b=-1.0, n_effect_genes=60)], seed=71
    )
    spread = {}
    for weights in ("rademacher", "gaussian"):
        cfg = gi_config(
            **{
                "genetic_interactions.resample_weights": weights,
                "genetic_interactions.n_resamples": 300,
                "genetic_interactions.n_resample_blocks": 12,
                "genetic_interactions.batch_key": None,
            }
        )
        mem = gi.build_membership(d.adata, cfg)
        ctx = gi._build_context(d.adata, cfg, mem, "designed")
        design, _, _ = gi._assemble_design(ctx, cfg, "A", "B")
        fit = gi._fit_pair(d.adata, cfg, ctx, design)
        null_T = np.nansum(np.square(fit.null_t.astype(float)), axis=1)
        spread[weights] = float(null_T.std() / max(null_T.mean(), 1e-12))
    assert spread["gaussian"] > 2 * spread["rademacher"], spread
    # and at the default settings the omnibus p-value of a true null is not at its floor
    floor = 0
    for seed in range(6):
        d2 = make_gi_dataset(
            [PairSpec("A", "B", interaction=0.0, effect_a=1.2, effect_b=-1.0, n_effect_genes=60)], seed=seed
        )
        res = gi.run_genetic_interactions(d2.adata, gi_config(**{"genetic_interactions.n_resamples": 100}))
        if float(res.summary.iloc[0]["pair_pvalue_resample"]) <= 1.0 / 101.0 + 1e-12:
            floor += 1
    assert floor == 0, floor
