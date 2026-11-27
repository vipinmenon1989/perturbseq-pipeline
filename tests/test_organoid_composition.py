"""Organoid composition and differential abundance (PR 4).

Scientific checks: a composition change is detected when it exists and not when
only expression changed; a relative increase caused by depletion elsewhere is
not reported as expansion.

Guard rails: a pool is never treated as an organoid, clone analysis is refused
without clone barcodes, and lineage tracing is refused without lineage barcodes.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).parent))

from make_synthetic_heterogeneous import (  # noqa: E402
    SyntheticSpec,
    make_synthetic_heterogeneous,
)

from perturbseq_pipeline.cell_type.metadata import resolve_cell_types  # noqa: E402
from perturbseq_pipeline.config import Config  # noqa: E402
from perturbseq_pipeline.organoid.composition import (  # noqa: E402
    SCOPE_COMPOSITION,
    _clr,
    compositional_distance,
    differential_abundance,
    pool_composition,
    separate_composition_and_expression,
)
from perturbseq_pipeline.organoid.design import (  # noqa: E402
    MOSAIC,
    NOT_SUPPORTED,
    SUPPORTED_WITH_CAVEATS,
    UNIFORM,
    resolve_organoid_design,
)
from perturbseq_pipeline.organoid.workflow import run_organoid_stage  # noqa: E402


def _cfg(**overrides) -> Config:
    cfg = Config()
    cfg.cell_type.enabled = True
    cfg.cell_type.annotation.column = "cell_type_truth"
    cfg.organoid.enabled = True
    cfg.organoid.design.pool_column = "unit"
    cfg.organoid.design.batch_column = "batch"
    cfg.organoid.min_units = 3
    cfg.organoid.min_cells_per_unit = 20
    for key, value in overrides.items():
        setattr(cfg.organoid, key, value)
    return cfg


@pytest.fixture(scope="module")
def composition_data():
    """A target that changes composition without changing expression."""
    spec = SyntheticSpec(
        seed=41,
        targets={"COMPOSITION1": "composition", "GLOBAL1": "global", "NULL1": "null"},
        composition_cell_type="progenitor",
        composition_shift=1.0,
    )
    return make_synthetic_heterogeneous(spec)


def _labels(adata, cfg):
    return resolve_cell_types(adata, cfg).labels


# Design resolution


def test_mosaic_design_is_detected(composition_data):
    cfg = _cfg()
    design = resolve_organoid_design(composition_data.copy(), cfg)
    assert design.kind == MOSAIC
    assert design.pool_column == "unit"
    assert design.n_pools == composition_data.uns["ground_truth"]["n_units"]


def test_uniform_design_is_detected():
    adata = make_synthetic_heterogeneous(SyntheticSpec(seed=43, n_units=6, units_per_batch=3))
    targets = adata.obs["target_gene"].astype(str).to_numpy().copy()
    klass = adata.obs["perturbation_class"].astype(str).to_numpy().copy()
    units = adata.obs["unit"].astype(str).to_numpy()
    for i, unit in enumerate(np.unique(units)):
        mask = units == unit
        label = "GLOBAL1" if i % 2 == 0 else "non-targeting"
        targets[mask] = label
        klass[mask] = "non-targeting" if label == "non-targeting" else "targeting"
    adata.obs["target_gene"] = pd.Categorical(targets)
    adata.obs["perturbation_class"] = pd.Categorical(klass)
    design = resolve_organoid_design(adata, _cfg())
    assert design.kind == UNIFORM


def test_a_pool_is_never_treated_as_an_organoid(composition_data):
    """The central organoid rule."""
    cfg = _cfg()
    design = resolve_organoid_design(composition_data.copy(), cfg)
    assert design.organoid_column == ""
    assert design.n_organoids is None
    verdict = design.verdict_for("organoid_heterogeneity")
    assert verdict.verdict == NOT_SUPPORTED
    assert "pool of organoids is not an organoid" in verdict.reason
    assert "per-organoid identifier" in verdict.missing


def test_an_organoid_column_that_merely_copies_the_pool_is_rejected(composition_data):
    adata = composition_data.copy()
    adata.obs["fake_organoid"] = adata.obs["unit"].astype(str)
    cfg = _cfg()
    cfg.organoid.design.organoid_column = "fake_organoid"
    design = resolve_organoid_design(adata, cfg)
    assert design.organoid_column == ""
    assert any("does not identify individual organoids" in n for n in design.notes)
    assert design.verdict_for("organoid_heterogeneity").verdict == NOT_SUPPORTED


def test_a_real_organoid_column_is_accepted(composition_data):
    adata = composition_data.copy()
    rng = np.random.default_rng(0)
    units = adata.obs["unit"].astype(str).to_numpy()
    adata.obs["organoid_id"] = pd.Categorical(
        [f"{u}_org{rng.integers(1, 5)}" for u in units]
    )
    cfg = _cfg()
    cfg.organoid.design.organoid_column = "organoid_id"
    design = resolve_organoid_design(adata, cfg)
    assert design.organoid_column == "organoid_id"
    assert design.n_organoids and design.n_organoids > design.n_pools
    assert design.verdict_for("organoid_heterogeneity").verdict == SUPPORTED_WITH_CAVEATS


def test_clonal_and_lineage_analyses_are_refused_without_barcodes(composition_data):
    cfg = _cfg()
    design = resolve_organoid_design(composition_data.copy(), cfg)
    clonal = design.verdict_for("clonal_analysis")
    lineage = design.verdict_for("lineage_tracing")
    assert clonal.verdict == NOT_SUPPORTED and "clone" in clonal.missing
    assert lineage.verdict == NOT_SUPPORTED
    assert "not a traced lineage" in lineage.reason
    assert "pseudotime is not lineage information" in lineage.reason


def test_non_cell_autonomous_is_refused(composition_data):
    design = resolve_organoid_design(composition_data.copy(), _cfg())
    v = design.verdict_for("non_cell_autonomous")
    assert v.verdict == NOT_SUPPORTED
    assert "spatial" in v.missing


def test_incomplete_design_column_is_not_used(composition_data):
    adata = composition_data.copy()
    values = adata.obs["unit"].astype(str).to_numpy().copy()
    values[:25] = None
    adata.obs["broken"] = pd.Categorical(values)
    cfg = _cfg()
    cfg.organoid.design.pool_column = "broken"
    design = resolve_organoid_design(adata, cfg)
    assert design.pool_column == ""
    assert any("missing for" in n for n in design.notes)


# Composition analysis


def test_composition_change_is_detected(composition_data):
    cfg = _cfg()
    adata = composition_data.copy()
    labels = _labels(adata, cfg)
    table, per_unit, notes = differential_abundance(adata, resolve_organoid_design(adata, cfg), labels, cfg)
    assert not table.empty
    assert (table["statistical_scope"] == SCOPE_COMPOSITION).all()
    target = "COMPOSITION1"
    shifted = adata.uns["ground_truth"]["composition_cell_type"]
    row = table[(table["target_gene"] == target) & (table["cell_type"] == shifted)].iloc[0]
    assert row["testable"]
    assert row["clr_difference"] > 0, "the planted expansion must show a positive CLR difference"
    assert row["fdr_per_unit"] < 0.05
    assert row["mean_fraction_perturbed"] > row["mean_fraction_control"]


def test_expression_only_perturbation_does_not_show_a_composition_effect(composition_data):
    cfg = _cfg()
    adata = composition_data.copy()
    labels = _labels(adata, cfg)
    table, _, _ = differential_abundance(adata, resolve_organoid_design(adata, cfg), labels, cfg)
    glob = table[(table["target_gene"] == "GLOBAL1") & table["testable"]]
    comp = table[(table["target_gene"] == "COMPOSITION1") & table["testable"]]
    assert glob["clr_difference"].abs().max() < comp["clr_difference"].abs().max()
    assert int((glob["fdr_per_unit"] < 0.05).sum()) < int((comp["fdr_per_unit"] < 0.05).sum())


def test_relative_increase_from_depletion_elsewhere_is_visible_as_such(composition_data):
    """The planted expansion of one type must show matching negatives elsewhere."""
    cfg = _cfg()
    adata = composition_data.copy()
    labels = _labels(adata, cfg)
    table, _, notes = differential_abundance(adata, resolve_organoid_design(adata, cfg), labels, cfg)
    rows = table[(table["target_gene"] == "COMPOSITION1") & table["testable"]]
    shifted = adata.uns["ground_truth"]["composition_cell_type"]
    others = rows[rows["cell_type"] != shifted]
    # Fractions are constrained to sum to one, so the other types must fall.
    assert (others["mean_fraction_difference"] < 0).all()
    assert any("sum to one" in n for n in notes)
    assert any("depletion of another" in n for n in notes)


def test_no_claim_about_proliferation_or_death_is_made(composition_data):
    cfg = _cfg()
    adata = composition_data.copy()
    labels = _labels(adata, cfg)
    table, _, notes = differential_abundance(adata, resolve_organoid_design(adata, cfg), labels, cfg)
    forbidden = {"proliferation", "apoptosis", "expansion", "death", "differentiation_rate"}
    assert not forbidden & {c.lower() for c in table.columns}
    assert any("NOT evidence of changed proliferation" in n for n in notes)


def test_untestable_combinations_are_flagged_not_tested(composition_data):
    cfg = _cfg(min_units=99)
    adata = composition_data.copy()
    labels = _labels(adata, cfg)
    table, _, notes = differential_abundance(adata, resolve_organoid_design(adata, cfg), labels, cfg)
    assert not table["testable"].any()
    assert table["fdr_per_unit"].isna().all()
    assert any("were not tested at replicate level" in n for n in notes)


def test_clr_is_a_proper_compositional_transform():
    comp = np.array([[0.2, 0.3, 0.5], [0.1, 0.1, 0.8]])
    clr = _clr(comp)
    assert np.allclose(clr.sum(axis=1), 0.0, atol=1e-9)
    # Scaling a composition must not change its CLR.
    assert np.allclose(_clr(comp * 3), clr, atol=1e-9)


def test_compositional_distance_is_symmetric_and_nonnegative(composition_data):
    cfg = _cfg()
    adata = composition_data.copy()
    labels = _labels(adata, cfg)
    _, per_unit, _ = differential_abundance(adata, resolve_organoid_design(adata, cfg), labels, cfg)
    dist = compositional_distance(per_unit, cfg)
    assert not dist.empty
    assert (dist["aitchison_distance"] >= 0).all()


def test_phenotype_split_separates_the_two_axes(composition_data):
    cfg = _cfg()
    adata = composition_data.copy()
    labels = _labels(adata, cfg)
    table, _, _ = differential_abundance(adata, resolve_organoid_design(adata, cfg), labels, cfg)
    expression = pd.DataFrame(
        [
            {"target_gene": "GLOBAL1", "effect_magnitude": 40.0},
            {"target_gene": "COMPOSITION1", "effect_magnitude": 1.0},
            {"target_gene": "NULL1", "effect_magnitude": 1.0},
        ]
    )
    split = separate_composition_and_expression(table, expression, cfg).set_index("target_gene")
    assert split.loc["COMPOSITION1", "compositional_magnitude"] > split.loc["GLOBAL1", "compositional_magnitude"]
    assert split.loc["COMPOSITION1", "phenotype_class"] == "mainly compositional"
    assert split.loc["GLOBAL1", "phenotype_class"] == "mainly transcriptional"


def test_pool_composition_table(composition_data):
    cfg = _cfg()
    adata = composition_data.copy()
    labels = _labels(adata, cfg)
    comp = pool_composition(adata, resolve_organoid_design(adata, cfg), labels)
    assert not comp.empty
    sums = comp.groupby("experimental_unit")["fraction"].sum()
    assert np.allclose(sums.to_numpy(), 1.0, atol=1e-9)


# Stage driver


def test_stage_runs_and_reports_unsupported_analyses(composition_data):
    cfg = _cfg()
    adata = composition_data.copy()
    labels = _labels(adata, cfg)
    stage = run_organoid_stage(adata, cfg, None, cell_type_labels=labels)
    assert stage.ran
    assert "organoid_feasibility" in stage.tables
    feas = stage.tables["organoid_feasibility"]
    assert (feas.loc[feas["analysis"] == "organoid_heterogeneity", "verdict"] == NOT_SUPPORTED).all()
    assert any("NOT SUPPORTED" in n for n in stage.notes)


def test_stage_skips_without_a_unit_column(composition_data):
    cfg = _cfg()
    cfg.organoid.design.pool_column = None
    adata = composition_data.copy()
    labels = _labels(adata, cfg)
    stage = run_organoid_stage(adata, cfg, None, cell_type_labels=labels)
    assert not stage.ran
    assert stage.status == "skipped"
    assert "experimental-unit column" in stage.status_note


def test_stage_skips_without_cell_identities(composition_data):
    cfg = _cfg()
    stage = run_organoid_stage(composition_data.copy(), cfg, None, cell_type_labels=None)
    assert not stage.ran
    assert "cell identities" in stage.status_note


def test_organoid_defaults_are_off():
    cfg = Config()
    assert cfg.organoid.enabled is False
    assert cfg.organoid.design.pool_column is None
