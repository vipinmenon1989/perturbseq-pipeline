"""Replicate-aware pseudobulk analysis (PR 2).

The question these tests exist for: *is the effect reproducible across
independent experimental units?* — and, just as important, do we correctly
refuse to answer when the design cannot support it.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).parent))

from make_synthetic_heterogeneous import (  # noqa: E402
    SyntheticSpec,
    make_synthetic_heterogeneous,
)

from perturbseq_pipeline.cell_type.metadata import (  # noqa: E402
    resolve_cell_types,
    resolve_experimental_units,
)
from perturbseq_pipeline.cell_type.pseudobulk import (  # noqa: E402
    DESIGN_BLOCKED,
    DESIGN_PAIRED,
    REASON_NO_COUNTS,
    REASON_ONE_UNIT,
    SCOPE_REPLICATE,
    build_pseudobulk,
    choose_design,
    compare_cell_and_replicate_level,
    confounding_diagnostics,
    feasibility_matrix,
    leave_one_unit_out,
    replicate_concordance,
)
from perturbseq_pipeline.cell_type.pseudobulk import (  # noqa: E402
    test_replicate_level as replicate_level,
)
from perturbseq_pipeline.cell_type.replicate_workflow import run_replicate_stage  # noqa: E402
from perturbseq_pipeline.config import Config  # noqa: E402


def _cfg(**overrides) -> Config:
    cfg = Config()
    cfg.cell_type.enabled = True
    cfg.cell_type.annotation.column = "cell_type_truth"
    cfg.replicate.enabled = True
    cfg.replicate.unit_column = "unit"
    cfg.replicate.min_replicates = 3
    cfg.replicate.min_cells_per_sample = 20
    cfg.replicate.genes = "hvg"
    cfg.replicate.max_genes = 200
    for key, value in overrides.items():
        setattr(cfg.replicate, key, value)
    return cfg


@pytest.fixture(scope="module")
def synthetic():
    return make_synthetic_heterogeneous(SyntheticSpec(seed=3))


def _prepare(adata, cfg):
    ctx = resolve_cell_types(adata, cfg)
    units = resolve_experimental_units(
        adata, cfg, min_control_cells=cfg.replicate.min_cells_per_sample, fallback_columns=("unit",)
    )
    return ctx, units


# Aggregation


def test_pseudobulk_sums_raw_counts_exactly(synthetic):
    cfg = _cfg()
    adata = synthetic.copy()
    ctx, units = _prepare(adata, cfg)
    pb = build_pseudobulk(adata, cfg, ctx, units)
    assert pb.ok
    # Every cell of one group must be accounted for, and the sum must be exact.
    sample = pb.samples.iloc[0]
    unit, cell_type, target = sample["experimental_unit"], sample["cell_type"], sample["target_gene"]
    mask = (
        (units.units.to_numpy() == unit)
        & (ctx.labels.to_numpy() == cell_type)
        & (adata.obs["target_gene"].astype(str).to_numpy() == target)
    )
    expected = np.asarray(adata.layers["counts"][mask].sum(axis=0, dtype=np.float64)).ravel()
    observed = pb.counts.loc[sample["sample_id"]].to_numpy()
    assert np.array_equal(observed, expected)
    assert int(mask.sum()) == int(sample["n_cells"])


def test_pseudobulk_accumulates_in_float64():
    """A float32 sum is not exact above ~1.7e7; pseudobulk totals reach that."""
    spec = SyntheticSpec(seed=5, n_units=2, n_cells_per_unit_per_type=60, mean_counts=3e5)
    adata = make_synthetic_heterogeneous(spec)
    adata.layers["counts"] = adata.layers["counts"].astype(np.float32)
    cfg = _cfg(min_replicates=2)
    ctx, units = _prepare(adata, cfg)
    pb = build_pseudobulk(adata, cfg, ctx, units)
    assert pb.counts.to_numpy().dtype == np.float64
    sample = pb.samples.sort_values("total_counts").iloc[-1]
    mask = (
        (units.units.to_numpy() == sample["experimental_unit"])
        & (ctx.labels.to_numpy() == sample["cell_type"])
        & (adata.obs["target_gene"].astype(str).to_numpy() == sample["target_gene"])
    )
    exact = np.asarray(adata.layers["counts"][mask].sum(axis=0, dtype=np.float64)).ravel().sum()
    assert float(pb.counts.loc[sample["sample_id"]].sum()) == pytest.approx(exact, rel=0, abs=1e-6)


def test_ambiguous_cells_are_never_folded_into_a_group(synthetic):
    cfg = _cfg()
    adata = synthetic.copy()
    klass = adata.obs["perturbation_class"].astype(str).to_numpy().copy()
    klass[:200] = "ambiguous"
    adata.obs["perturbation_class"] = pd.Categorical(klass)
    ctx, units = _prepare(adata, cfg)
    pb = build_pseudobulk(adata, cfg, ctx, units)
    assert int(pb.samples["n_cells"].sum()) == adata.n_obs - 200
    assert any("ambiguous" in note for note in pb.notes)


# Refusals


def test_refuses_without_raw_counts(synthetic):
    cfg = _cfg()
    adata = synthetic.copy()
    del adata.layers["counts"]
    adata.X = adata.layers["lognorm"].copy()
    ctx, units = _prepare(adata, cfg)
    pb = build_pseudobulk(adata, cfg, ctx, units)
    assert not pb.ok
    assert REASON_NO_COUNTS in pb.notes


def test_refuses_with_a_single_unit():
    adata = make_synthetic_heterogeneous(SyntheticSpec(seed=4, n_units=1))
    cfg = _cfg()
    ctx, units = _prepare(adata, cfg)
    pb = build_pseudobulk(adata, cfg, ctx, units)
    assert not pb.ok
    assert REASON_ONE_UNIT in pb.notes


def test_too_few_units_is_reported_not_tested():
    adata = make_synthetic_heterogeneous(SyntheticSpec(seed=6, n_units=2, units_per_batch=2))
    cfg = _cfg(min_replicates=5)
    stage = run_replicate_stage(adata, cfg, None, unit_fallback_columns=("unit",))
    assert not stage.ran
    assert stage.status == "skipped"
    assert "min_replicates" in stage.status_note


# The scientific question


def test_real_effects_are_reproducible_and_null_effects_are_not(synthetic):
    cfg = _cfg()
    adata = synthetic.copy()
    ctx, units = _prepare(adata, cfg)
    pb = build_pseudobulk(adata, cfg, ctx, units)
    pb.design, _ = choose_design(pb, cfg)
    assert pb.design == DESIGN_PAIRED
    truth = adata.uns["ground_truth"]
    genes = truth["effect_genes"][:40]
    res = replicate_level(pb, cfg, genes=genes)
    assert not res.empty
    assert (res["statistical_scope"] == SCOPE_REPLICATE).all()

    def n_sig(target, cell_type):
        sel = res[(res["target_gene"] == target) & (res["cell_type"] == cell_type)]
        return int((sel["fdr"] < cfg.replicate.fdr_alpha).sum())

    context_type = truth["context_cell_type"]
    assert n_sig("GLOBAL1", "progenitor") > 0
    assert n_sig("CONTEXT1", context_type) > 0
    # The context effect is absent where it was not applied.
    assert n_sig("CONTEXT1", "progenitor") == 0
    # The null perturbation is not *supported*. BH controls the false discovery
    # proportion over all tests, not the per-contrast count, so with many true
    # discoveries a couple of nulls may cross the line; what must hold is that
    # the null is nowhere near the real effects.
    null_hits = sum(n_sig("NULL1", ct) for ct in ctx.categories)
    real_hits = n_sig("GLOBAL1", "progenitor") + n_sig("CONTEXT1", context_type)
    assert null_hits < 0.1 * real_hits, f"null target produced {null_hits} hits vs {real_hits} real"


def test_effects_come_with_confidence_intervals(synthetic):
    cfg = _cfg()
    adata = synthetic.copy()
    ctx, units = _prepare(adata, cfg)
    pb = build_pseudobulk(adata, cfg, ctx, units)
    pb.design, _ = choose_design(pb, cfg)
    res = replicate_level(pb, cfg, genes=adata.uns["ground_truth"]["effect_genes"][:20])
    assert {"ci_low", "ci_high", "n_units"} <= set(res.columns)
    finite = res[np.isfinite(res["ci_low"]) & np.isfinite(res["ci_high"])]
    assert len(finite) > 0
    assert (finite["ci_low"] <= finite["log2fc"]).all()
    assert (finite["log2fc"] <= finite["ci_high"]).all()


def test_pseudoreplication_is_visible_in_the_comparison(synthetic):
    """Cell-level significance without replicate support must be reported, not hidden."""
    cfg = _cfg()
    adata = synthetic.copy()
    ctx, units = _prepare(adata, cfg)
    pb = build_pseudobulk(adata, cfg, ctx, units)
    pb.design, _ = choose_design(pb, cfg)
    genes = adata.uns["ground_truth"]["effect_genes"][:20]
    rep = replicate_level(pb, cfg, genes=genes)
    # A fabricated cell-level table claiming hits everywhere, including for the null target.
    cell_level = pd.DataFrame(
        [
            {"target_gene": t, "cell_type": ct, "gene": g, "fdr": 0.001}
            for t in ("GLOBAL1", "NULL1")
            for ct in ctx.categories
            for g in genes
        ]
    )
    cmp = compare_cell_and_replicate_level(cell_level, rep, cfg)
    null_rows = cmp[cmp["target_gene"] == "NULL1"]
    global_rows = cmp[cmp["target_gene"] == "GLOBAL1"]
    # Both targets look equally significant at cell level (by construction).
    assert (null_rows["n_genes_sig_cell_level"] > 0).all()
    assert (global_rows["n_genes_sig_cell_level"] > 0).all()
    # Replicate-level testing separates them: that gap is the whole point.
    assert null_rows["n_genes_sig_replicate_level"].sum() < 0.1 * global_rows[
        "n_genes_sig_replicate_level"
    ].sum()


def test_one_dominant_unit_is_exposed_by_leave_one_out():
    """An effect carried by a single unit must not look reproducible."""
    spec = SyntheticSpec(seed=9, n_units=5, units_per_batch=5)
    adata = make_synthetic_heterogeneous(spec)
    cfg = _cfg(min_replicates=3, leave_one_out_top_n=10)
    ctx, units = _prepare(adata, cfg)
    pb = build_pseudobulk(adata, cfg, ctx, units)
    pb.design, _ = choose_design(pb, cfg)
    genes = adata.uns["ground_truth"]["effect_genes"][:10]
    # Inflate one unit's NULL1 profile so its "effect" rests entirely on that unit.
    ids = pb.samples[(pb.samples["target_gene"] == "NULL1") & (pb.samples["experimental_unit"] == "unit1")][
        "sample_id"
    ]
    pb.counts.loc[ids, genes] = pb.counts.loc[ids, genes] * 40
    res = replicate_level(pb, cfg, genes=genes)
    loo = leave_one_unit_out(pb, cfg, res, top_n=10)
    assert not loo.empty
    null_loo = loo[loo["target_gene"] == "NULL1"]
    if not null_loo.empty:
        swing = null_loo.groupby("gene")["delta"].apply(lambda s: s.abs().max())
        assert swing.max() > 0.5, "removing the dominant unit should move the estimate substantially"


def test_replicate_heterogeneity_lowers_concordance():
    """Units that disagree must show it, rather than averaging into a clean result."""
    homogeneous = make_synthetic_heterogeneous(SyntheticSpec(seed=12, effect_heterogeneity_sd=0.0))
    heterogeneous = make_synthetic_heterogeneous(SyntheticSpec(seed=12, effect_heterogeneity_sd=2.5))
    cfg = _cfg()
    scores = {}
    for name, adata in (("homogeneous", homogeneous), ("heterogeneous", heterogeneous)):
        ctx, units = _prepare(adata, cfg)
        pb = build_pseudobulk(adata, cfg, ctx, units)
        pb.design, _ = choose_design(pb, cfg)
        conc = replicate_concordance(pb, cfg)
        scores[name] = float(conc["median_pairwise_r"].median())
    assert scores["homogeneous"] > scores["heterogeneous"]


def test_confounding_between_target_and_unit_is_detected():
    """When targets are unevenly distributed across units, say so."""
    adata = make_synthetic_heterogeneous(SyntheticSpec(seed=15))
    cfg = _cfg()
    ctx, units = _prepare(adata, cfg)
    clean = confounding_diagnostics(adata, units, ctx)
    assert not clean.empty
    assert (clean.loc[clean["factor"] == "experimental_unit", "interpretation"] == "weak or no association").all()

    # Now confound it: give each unit only one target.
    confounded = adata.copy()
    targets = confounded.obs["target_gene"].astype(str).to_numpy().copy()
    unit_values = confounded.obs["unit"].astype(str).to_numpy()
    real = [t for t in np.unique(targets) if t != "non-targeting"]
    for i, unit in enumerate(np.unique(unit_values)):
        mask = (unit_values == unit) & (targets != "non-targeting")
        targets[mask] = real[i % len(real)]
    confounded.obs["target_gene"] = pd.Categorical(targets)
    ctx2, units2 = _prepare(confounded, cfg)
    dirty = confounding_diagnostics(confounded, units2, ctx2)
    v_clean = float(clean.loc[clean["factor"] == "experimental_unit", "cramers_v"].iloc[0])
    v_dirty = float(dirty.loc[dirty["factor"] == "experimental_unit", "cramers_v"].iloc[0])
    assert v_dirty > v_clean
    assert (dirty.loc[dirty["factor"] == "experimental_unit", "interpretation"] == "strongly confounded").all()


def test_feasibility_matrix_explains_every_untestable_contrast(synthetic):
    cfg = _cfg(min_replicates=99)
    adata = synthetic.copy()
    ctx, units = _prepare(adata, cfg)
    pb = build_pseudobulk(adata, cfg, ctx, units)
    pb.design, _ = choose_design(pb, cfg)
    feas = feasibility_matrix(pb, cfg)
    assert not feas.empty
    assert not feas["testable"].any()
    assert (feas["reason_if_not"].str.len() > 0).all()


# Stage driver


def test_stage_runs_end_to_end(synthetic):
    cfg = _cfg()
    stage = run_replicate_stage(synthetic.copy(), cfg, None, unit_fallback_columns=("unit",))
    assert stage.ran
    assert stage.pseudobulk.design == DESIGN_PAIRED
    for name in ("replicate_differential", "replicate_feasibility", "replicate_pseudobulk_samples"):
        assert name in stage.tables and not stage.tables[name].empty


def test_blocked_design_is_chosen_when_units_lack_controls():
    """Uniformly perturbed units: perturbation assigned at the unit level."""
    adata = make_synthetic_heterogeneous(SyntheticSpec(seed=21, n_units=6, units_per_batch=3))
    # Make each unit carry a single target and no controls, i.e. uniform perturbation.
    targets = adata.obs["target_gene"].astype(str).to_numpy().copy()
    units_arr = adata.obs["unit"].astype(str).to_numpy()
    assignment = {u: ("GLOBAL1" if i % 2 == 0 else "non-targeting") for i, u in enumerate(np.unique(units_arr))}
    klass = adata.obs["perturbation_class"].astype(str).to_numpy().copy()
    for unit, target in assignment.items():
        mask = units_arr == unit
        targets[mask] = target
        klass[mask] = "non-targeting" if target == "non-targeting" else "targeting"
    adata.obs["target_gene"] = pd.Categorical(targets)
    adata.obs["perturbation_class"] = pd.Categorical(klass)
    cfg = _cfg(method="nb_glm", min_replicates=3)
    ctx, units = _prepare(adata, cfg)
    pb = build_pseudobulk(adata, cfg, ctx, units)
    design, notes = choose_design(pb, cfg)
    assert design == DESIGN_BLOCKED
    assert any("blocking factor" in n for n in notes)


def test_replicate_config_round_trips_through_yaml(tmp_path):
    cfg = _cfg()
    cfg.input.mode = "h5ad"
    cfg.input.h5ad = str(tmp_path / "x.h5ad")
    path = tmp_path / "cfg.yaml"
    cfg.dump_yaml(path)
    loaded = Config.from_yaml(path)
    assert loaded.replicate.enabled is True
    assert loaded.replicate.unit_column == "unit"
    assert loaded.replicate.min_replicates == 3


def test_replicate_defaults_are_off():
    cfg = Config()
    assert cfg.replicate.enabled is False


def test_untestable_contrasts_are_not_reported_as_no_effect(synthetic):
    """Insufficient replication must be labelled as such, never as a negative result."""
    cfg = _cfg(min_replicates=99)  # nothing can be tested
    adata = synthetic.copy()
    ctx, units = _prepare(adata, cfg)
    pb = build_pseudobulk(adata, cfg, ctx, units)
    pb.design, _ = choose_design(pb, cfg)
    feas = feasibility_matrix(pb, cfg)
    genes = adata.uns["ground_truth"]["effect_genes"][:10]
    cell_level = pd.DataFrame(
        [
            {"target_gene": "GLOBAL1", "cell_type": ct, "gene": g, "fdr": 0.001}
            for ct in ctx.categories
            for g in genes
        ]
    )
    cmp = compare_cell_and_replicate_level(cell_level, pd.DataFrame(), cfg, feasibility=feas)
    assert not cmp.empty
    assert not cmp["replicate_testable"].any()
    assert (cmp["verdict"] == "not testable (insufficient replication)").all()
    # The misleading reading must be impossible: nothing says "not reproducible".
    assert not cmp["verdict"].str.contains("not reproducible").any()


def test_stage_warns_when_most_contrasts_are_untestable(synthetic):
    cfg = _cfg(min_replicates=99)
    stage = run_replicate_stage(synthetic.copy(), cfg, None, unit_fallback_columns=("unit",))
    assert stage.status == "skipped"
    assert "min_replicates" in stage.status_note
