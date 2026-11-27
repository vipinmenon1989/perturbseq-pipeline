"""Cell-type-specific perturbation analysis (PR 1).

The scientific test the module exists for: a perturbation acting in one cell
type must be distinguishable from one acting in all of them.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).parent))

from perturbseq_pipeline.cell_type.metadata import (
    OBS_CELL_TYPE,
    annotation_coverage,
    resolve_cell_types,
    resolve_experimental_units,
)
from perturbseq_pipeline.cell_type.perturbation import (
    SCOPE_CELL_LEVEL,
    context_specificity,
    target_expression_by_cell_type,
)
# Imported under an alias: pytest would otherwise collect the function itself,
# because its name begins with 'test_'.
from perturbseq_pipeline.cell_type.perturbation import test_within_cell_type as within_cell_type
from perturbseq_pipeline.cell_type.workflow import run_cell_type_stage
from perturbseq_pipeline.cli import apply_mode_flags
from perturbseq_pipeline.config import Config

from make_synthetic_heterogeneous import SyntheticSpec, make_synthetic_heterogeneous  # noqa: E402


@pytest.fixture(scope="module")
def synthetic():
    return make_synthetic_heterogeneous(SyntheticSpec(seed=7))


def _cfg(**overrides) -> Config:
    cfg = Config()
    cfg.cell_type.enabled = True
    cfg.cell_type.annotation.column = "cell_type_truth"
    cfg.cell_type.min_cells_per_group = 30
    cfg.cell_type.min_control_cells = 30
    cfg.cell_type.genes = "hvg"
    for key, value in overrides.items():
        setattr(cfg.cell_type, key, value)
    return cfg


# Annotation sources


def test_resolve_cell_types_from_obs_column(synthetic):
    cfg = _cfg()
    ctx = resolve_cell_types(synthetic.copy(), cfg)
    assert ctx.source == "obs"
    assert set(ctx.categories) == {"progenitor", "intermediate", "neuron"}
    assert ctx.coverage == 1.0


def test_cell_type_mode_refuses_to_guess_an_annotation(synthetic):
    cfg = Config()
    cfg.cell_type.enabled = True
    with pytest.raises(ValueError, match="needs an annotation source"):
        resolve_cell_types(synthetic.copy(), cfg)


def test_cluster_column_is_accepted_only_with_a_warning_note(synthetic):
    adata = synthetic.copy()
    adata.obs["leiden"] = adata.obs["cell_type_truth"].astype(str)
    cfg = _cfg()
    cfg.cell_type.annotation.column = "leiden"
    ctx = resolve_cell_types(adata, cfg)
    assert any("not biological cell types" in note for note in ctx.notes)


def test_external_annotation_table(synthetic, tmp_path):
    adata = synthetic.copy()
    table = tmp_path / "annot.csv"
    pd.DataFrame(
        {"cell": adata.obs_names, "cell_type": adata.obs["cell_type_truth"].astype(str)}
    ).to_csv(table, index=False)
    cfg = _cfg()
    cfg.cell_type.annotation.column = None
    cfg.cell_type.annotation.table = str(table)
    ctx = resolve_cell_types(adata, cfg)
    assert ctx.source == "table"
    assert ctx.coverage == 1.0
    assert (adata.obs[OBS_CELL_TYPE].astype(str) == adata.obs["cell_type_truth"].astype(str)).all()


def test_partial_annotation_is_reported_not_filled_in(synthetic):
    adata = synthetic.copy()
    labels = adata.obs["cell_type_truth"].astype(str).to_numpy().copy()
    labels[: len(labels) // 4] = None
    adata.obs["partial"] = pd.Categorical(labels)
    cfg = _cfg()
    cfg.cell_type.annotation.column = "partial"
    ctx = resolve_cell_types(adata, cfg)
    assert 0.7 < ctx.coverage < 0.8
    cov = annotation_coverage(adata, ctx, cfg)
    assert (cov.loc[~cov["is_annotated"], "n_cells"] > 0).all()


def test_min_coverage_is_enforced(synthetic):
    adata = synthetic.copy()
    labels = adata.obs["cell_type_truth"].astype(str).to_numpy().copy()
    labels[: len(labels) // 2] = None
    adata.obs["partial"] = pd.Categorical(labels)
    cfg = _cfg()
    cfg.cell_type.annotation.column = "partial"
    cfg.cell_type.annotation.min_coverage = 0.9
    with pytest.raises(ValueError, match="below"):
        resolve_cell_types(adata, cfg)


def test_marker_based_annotation_recovers_identities(synthetic, tmp_path):
    adata = synthetic.copy()
    # Build a marker reference from the genes that define each identity block.
    from make_synthetic_heterogeneous import _marker_blocks

    spec = SyntheticSpec(seed=7)
    blocks = _marker_blocks(spec)
    rows = []
    for name in spec.cell_types:
        for idx in blocks[name][:12]:
            rows.append({"cell_type": name, "gene": adata.var_names[idx]})
    path = tmp_path / "markers.csv"
    pd.DataFrame(rows).to_csv(path, index=False)
    cfg = _cfg()
    cfg.cell_type.annotation.column = None
    cfg.cell_type.annotation.markers = str(path)
    ctx = resolve_cell_types(adata, cfg)
    assert ctx.source == "markers"
    agreement = (ctx.labels.to_numpy() == adata.obs["cell_type_truth"].astype(str).to_numpy()).mean()
    assert agreement > 0.9, f"marker scoring recovered only {agreement:.1%} of identities"


# The scientific question


def test_context_specific_effect_is_distinguishable_from_a_global_one(synthetic):
    cfg = _cfg()
    adata = synthetic.copy()
    ctx = resolve_cell_types(adata, cfg)
    results = within_cell_type(adata, ctx, cfg)
    summary = results.summary
    assert not summary.empty

    truth = adata.uns["ground_truth"]
    context_type = truth["context_cell_type"]

    glob = summary[summary["target_gene"] == "GLOBAL1"].set_index("cell_type")
    ctxt = summary[summary["target_gene"] == "CONTEXT1"].set_index("cell_type")
    null = summary[summary["target_gene"] == "NULL1"].set_index("cell_type")

    # The global perturbation is detected in every identity.
    assert (glob["n_genes_fdr_sig"] > 0).all()
    # The context perturbation is detected where it acts, and is much weaker elsewhere.
    assert ctxt.loc[context_type, "n_genes_fdr_sig"] > 0
    elsewhere = ctxt.drop(index=context_type)
    assert ctxt.loc[context_type, "effect_magnitude"] > 3 * elsewhere["effect_magnitude"].max()
    # The null perturbation produces far fewer hits than either real effect.
    assert null["n_genes_fdr_sig"].max() < glob["n_genes_fdr_sig"].min()


def test_context_specificity_ranks_the_context_target_above_the_global_one(synthetic):
    cfg = _cfg()
    adata = synthetic.copy()
    ctx = resolve_cell_types(adata, cfg)
    results = within_cell_type(adata, ctx, cfg)
    spec = context_specificity(results.summary).set_index("target_gene")
    assert spec.loc["CONTEXT1", "context_specificity"] > spec.loc["GLOBAL1", "context_specificity"]
    assert spec.loc["CONTEXT1", "max_effect_cell_type"] == adata.uns["ground_truth"]["context_cell_type"]


def test_affected_genes_are_the_ones_that_were_perturbed(synthetic):
    cfg = _cfg()
    adata = synthetic.copy()
    ctx = resolve_cell_types(adata, cfg)
    results = within_cell_type(adata, ctx, cfg)
    truth = set(adata.uns["ground_truth"]["effect_genes"])
    hits = results.differential[
        (results.differential["target_gene"] == "GLOBAL1")
        & (results.differential["cell_type"] == "progenitor")
        & (results.differential["fdr"] < 0.05)
    ]
    assert len(hits) > 0
    recovered = truth & set(hits["gene"])
    assert len(recovered) >= 0.6 * len(truth), f"recovered only {len(recovered)}/{len(truth)} planted genes"
    assert (hits.loc[hits["gene"].isin(truth), "log2fc"] > 0).all()


# Guard rails


def test_every_cell_level_table_declares_its_scope(synthetic):
    cfg = _cfg()
    adata = synthetic.copy()
    ctx = resolve_cell_types(adata, cfg)
    results = within_cell_type(adata, ctx, cfg)
    for table in (results.summary, results.differential, results.target_expression):
        if not table.empty:
            assert (table["statistical_scope"] == SCOPE_CELL_LEVEL).all()


def test_insufficient_cells_are_skipped_with_a_reason(synthetic):
    cfg = _cfg(min_cells_per_group=10_000)
    adata = synthetic.copy()
    ctx = resolve_cell_types(adata, cfg)
    results = within_cell_type(adata, ctx, cfg)
    assert results.summary.empty
    assert not results.skipped.empty
    assert results.skipped["reason"].str.contains("perturbed cells").any()


def test_target_expression_is_reported_without_judging_the_knockout(synthetic):
    cfg = _cfg()
    adata = synthetic.copy()
    ctx = resolve_cell_types(adata, cfg)
    table = target_expression_by_cell_type(adata, ctx, cfg)
    assert not table.empty
    # No column implies a verdict on whether the perturbation 'worked'.
    forbidden = {"is_hit", "effective", "knockdown", "pct_knockdown", "is_effective"}
    assert not forbidden & {c.lower() for c in table.columns}


def test_guide_concordance_is_empty_when_each_target_has_one_guide(synthetic):
    cfg = _cfg()
    adata = synthetic.copy()
    ctx = resolve_cell_types(adata, cfg)
    results = within_cell_type(adata, ctx, cfg)
    assert results.guide_concordance.empty


def test_guide_concordance_runs_when_guides_are_independent():
    adata = make_synthetic_heterogeneous(SyntheticSpec(seed=11, n_guides_per_target=3))
    cfg = _cfg()
    ctx = resolve_cell_types(adata, cfg)
    results = within_cell_type(adata, ctx, cfg)
    assert not results.guide_concordance.empty
    assert (results.guide_concordance["n_guides"] >= 2).all()


def test_experimental_units_need_controls_to_be_eligible(synthetic):
    cfg = _cfg()
    adata = synthetic.copy()
    units = resolve_experimental_units(adata, cfg, fallback_columns=("unit",))
    assert units.column == "unit"
    assert units.n_units == adata.uns["ground_truth"]["n_units"]
    assert units.n_eligible == units.n_units


def test_units_with_missing_values_are_refused(synthetic):
    adata = synthetic.copy()
    values = adata.obs["unit"].astype(str).to_numpy().copy()
    values[:10] = None
    adata.obs["broken_unit"] = pd.Categorical(values)
    cfg = _cfg()
    units = resolve_experimental_units(adata, cfg, fallback_columns=("broken_unit",))
    assert units.column == ""
    assert any("missing values" in note for note in units.notes)


# Stage driver and CLI


def test_stage_runs_end_to_end_and_names_its_tables(synthetic):
    cfg = _cfg()
    stage = run_cell_type_stage(synthetic.copy(), cfg, registry=None, unit_fallback_columns=("unit",))
    assert stage.ran
    assert stage.status == "completed"
    for name in ("cell_type_summary", "cell_type_representation", "cell_type_coverage"):
        assert name in stage.tables and not stage.tables[name].empty
    assert any("not independent replicates" in note for note in stage.notes)


def test_single_guide_designs_say_why_concordance_is_absent(synthetic):
    cfg = _cfg()
    stage = run_cell_type_stage(synthetic.copy(), cfg, registry=None, unit_fallback_columns=("unit",))
    assert any("single guide label" in note for note in stage.notes)


def test_mode_flags_are_off_by_default_and_organoid_implies_cell_type():
    cfg = Config()
    assert cfg.cell_type.enabled is False
    apply_mode_flags(cfg)
    assert cfg.cell_type.enabled is False
    apply_mode_flags(cfg, cell_type=True)
    assert cfg.cell_type.enabled is True
    other = Config()
    apply_mode_flags(other, organoid=True)
    assert other.cell_type.enabled is True


def test_both_flags_together_equal_organoid_alone():
    a, b = Config(), Config()
    apply_mode_flags(a, cell_type=True, organoid=True)
    apply_mode_flags(b, organoid=True)
    assert a.cell_type.enabled == b.cell_type.enabled is True


def test_cell_type_config_round_trips_through_yaml(tmp_path):
    cfg = _cfg()
    cfg.input.mode = "h5ad"
    cfg.input.h5ad = str(tmp_path / "input.h5ad")
    path = tmp_path / "cfg.yaml"
    cfg.dump_yaml(path)
    loaded = Config.from_yaml(path)
    assert loaded.cell_type.enabled is True
    assert loaded.cell_type.annotation.column == "cell_type_truth"
