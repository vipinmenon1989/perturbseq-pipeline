"""Integrated organoid perturbation atlas (PR 6).

The atlas must join what exists, say what does not, and never let a missing
measurement masquerade as a measured zero — the failure mode that silently
corrupts anything trained on these tables downstream.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).parent))

from perturbseq_pipeline.config import Config  # noqa: E402
from perturbseq_pipeline.organoid.atlas import (  # noqa: E402
    STATUS_DISABLED,
    STATUS_NOT_TESTABLE,
    STATUS_OK,
    build_atlas,
)
from perturbseq_pipeline.organoid.atlas_workflow import (  # noqa: E402
    run_atlas_stage,
    write_atlas_artifacts,
)


def _cfg() -> Config:
    cfg = Config()
    cfg.atlas.enabled = True
    return cfg


def _cell_type_summary() -> pd.DataFrame:
    """A minimal transcriptional dimension, enough to give the atlas an index."""
    idx = pd.DataFrame(
        [("A", "ct1"), ("A", "ct2"), ("B", "ct1"), ("B", "ct2")],
        columns=["target_gene", "cell_type"],
    )
    return idx.assign(
        n_perturbed=[100, 90, 80, 70],
        n_control=[50, 50, 50, 50],
        effect_magnitude=[10.0, 2.0, 5.0, 4.0],
        n_genes_fdr_sig=[20, 1, 8, 6],
    )


@pytest.fixture
def pieces():
    """One table per dimension, as the stages would produce them."""
    keys = [("A", "ct1"), ("A", "ct2"), ("B", "ct1"), ("B", "ct2")]
    idx = pd.DataFrame(keys, columns=["target_gene", "cell_type"])
    cell_type_summary = idx.assign(
        n_perturbed=[100, 90, 80, 70],
        n_control=[50, 50, 50, 50],
        effect_magnitude=[10.0, 2.0, 5.0, 4.0],
        n_genes_fdr_sig=[20, 1, 8, 6],
    )
    replicate_results = pd.DataFrame(
        [
            {"target_gene": t, "cell_type": c, "gene": f"G{i}", "fdr": 0.01 if t == "A" else 0.5,
             "log2fc": 1.0, "n_units": 5}
            for (t, c) in keys
            for i in range(3)
        ]
    )
    replicate_comparison = idx.assign(
        verdict=["reproducible across units", "not testable (insufficient replication)",
                 "tested, not reproducible at this power", "reproducible across units"],
        replicate_testable=[True, False, True, True],
    )
    context_distance = idx.assign(
        energy_distance=[3.0, 1.0, 2.0, 1.5], mmd=[0.3, 0.1, 0.2, 0.15], fdr=[0.01, 0.4, 0.02, 0.3],
        representation="X_pca",
    )
    abundance = idx.assign(
        clr_difference=[0.5, -0.2, 0.1, 0.0],
        fdr_per_unit=[0.01, 0.9, 0.5, 0.8],
        fdr_cmh=[0.001, 0.4, 0.2, 0.6],
        n_units_paired=[5, 5, 5, 5],
        testable=[True, True, False, True],
    )
    trajectory_shifts = pd.DataFrame(
        [{"target_gene": "A", "median_shift": 0.2, "fdr_cell_level": 0.01},
         {"target_gene": "B", "median_shift": -0.01, "fdr_cell_level": 0.8}]
    )
    composition_per_unit = pd.DataFrame(
        [{"target_gene": t, "experimental_unit": f"u{u}", "n_cells_in_group": 40}
         for t in ("A", "B") for u in range(1, 6)]
    )
    return dict(
        cell_type_summary=cell_type_summary,
        replicate_results=replicate_results,
        replicate_comparison=replicate_comparison,
        context_distance=context_distance,
        abundance=abundance,
        trajectory_shifts=trajectory_shifts,
        composition_per_unit=composition_per_unit,
    )


# Joining


def test_atlas_joins_every_supplied_dimension(pieces):
    atlas = build_atlas(_cfg(), **pieces)
    assert atlas.ran
    assert len(atlas.by_cell_type) == 4
    assert set(atlas.by_cell_type["target_gene"]) == {"A", "B"}
    for col in ("transcriptional_magnitude", "energy_distance", "clr_difference", "pseudotime_shift"):
        assert col in atlas.by_cell_type.columns
    contributed = atlas.dimensions[atlas.dimensions["contributed"]]
    assert len(contributed) >= 5


def test_atlas_runs_with_only_one_dimension(pieces):
    atlas = build_atlas(_cfg(), cell_type_summary=pieces["cell_type_summary"])
    assert atlas.ran
    assert atlas.by_cell_type["transcriptional_magnitude"].notna().all()
    off = atlas.dimensions[~atlas.dimensions["contributed"]]
    assert len(off) > 0
    assert (off["reason"] == STATUS_DISABLED).all()


def test_atlas_is_empty_without_any_input():
    atlas = build_atlas(_cfg())
    assert not atlas.ran
    assert any("nothing to join" in n for n in atlas.notes)


# The rule that matters most


def test_missing_measurements_are_nan_not_zero(pieces):
    """A dimension that never ran must not look like a measured zero."""
    partial = dict(pieces)
    partial.pop("abundance")
    atlas = build_atlas(_cfg(), **partial)
    assert atlas.by_cell_type["clr_difference"].isna().all()
    assert (atlas.by_cell_type["clr_difference_status"] == STATUS_DISABLED).all()
    # And nothing silently filled it in.
    assert not (atlas.by_cell_type["clr_difference"] == 0).any()


def test_untestable_is_distinguished_from_measured(pieces):
    atlas = build_atlas(_cfg(), **pieces)
    row = atlas.by_cell_type.set_index(["target_gene", "cell_type"]).loc[("A", "ct2")]
    assert row["n_de_genes_replicate_level_status"] == STATUS_NOT_TESTABLE
    other = atlas.by_cell_type.set_index(["target_gene", "cell_type"]).loc[("A", "ct1")]
    assert other["n_de_genes_replicate_level_status"] == STATUS_OK
    # Abundance: ('B','ct1') was flagged untestable.
    b = atlas.by_cell_type.set_index(["target_gene", "cell_type"]).loc[("B", "ct1")]
    assert b["clr_difference_status"] == STATUS_NOT_TESTABLE


def test_every_numeric_dimension_has_a_status_column(pieces):
    atlas = build_atlas(_cfg(), **pieces)
    numeric = [c for c in atlas.by_cell_type.columns if c.endswith("_status")]
    assert len(numeric) >= 8
    for col in numeric:
        base = col.replace("_status", "")
        assert base in atlas.by_cell_type.columns
        allowed = {STATUS_OK, STATUS_NOT_TESTABLE, STATUS_DISABLED, "not reported by the stage"}
        assert set(atlas.by_cell_type[col].unique()) <= allowed


# No composite score


def test_no_single_composite_score_is_produced(pieces):
    atlas = build_atlas(_cfg(), **pieces)
    banned = {"composite_score", "overall_score", "perturbation_score", "combined_score", "total_score"}
    for frame in (atlas.by_cell_type, atlas.by_target, atlas.features):
        assert not banned & {c.lower() for c in frame.columns}
    assert any("no single composite score" in n.lower() for n in atlas.notes)


def test_dimensions_stay_separate_in_the_rollup(pieces):
    atlas = build_atlas(_cfg(), **pieces)
    cols = set(atlas.by_target.columns)
    assert "mean_transcriptional_magnitude" in cols
    assert "mean_energy_distance" in cols
    assert "mean_clr_difference" in cols


# Machine-readable output


def test_feature_matrix_is_numeric_with_missingness_flags(pieces):
    atlas = build_atlas(_cfg(), **pieces)
    feats = atlas.features
    assert not feats.empty
    value_cols = [c for c in feats.columns if c not in ("target_gene", "cell_type") and not c.endswith("_is_missing")]
    assert value_cols
    for col in value_cols:
        assert pd.api.types.is_numeric_dtype(feats[col])
        assert f"{col}_is_missing" in feats.columns
        assert set(feats[f"{col}_is_missing"].unique()) <= {0, 1}


def test_unit_support_enables_a_leakage_free_split(pieces):
    atlas = build_atlas(_cfg(), **pieces)
    assert not atlas.unit_support.empty
    assert {"target_gene", "experimental_unit"} <= set(atlas.unit_support.columns)
    assert atlas.unit_support["experimental_unit"].nunique() == 5
    assert any("leakage-free" in n for n in atlas.notes)


def test_schema_is_written_and_documents_missingness(pieces, tmp_path):
    stage = run_atlas_stage(
        _cfg(),
        None,
        cell_type_stage=type("S", (), {"tables": {"cell_type_summary": pieces["cell_type_summary"]}})(),
        organoid_stage=type("S", (), {"tables": {"organoid_differential_abundance": pieces["abundance"],
                                                 "organoid_composition_per_unit": pieces["composition_per_unit"]}})(),
    )
    assert stage.ran
    written = write_atlas_artifacts(stage, tmp_path, _cfg())
    assert written
    schema = json.loads((tmp_path / "atlas_schema.json").read_text())
    assert "never encoded as zero" in schema["missingness"]
    assert "Group by" in schema["leakage"]
    assert schema["n_rows"] == 4


# Stage driver


def test_stage_names_its_tables(pieces):
    stage = run_atlas_stage(
        _cfg(),
        None,
        cell_type_stage=type("S", (), {"tables": {"cell_type_summary": pieces["cell_type_summary"]}})(),
        context_stage=type("S", (), {"tables": {"context_distance": pieces["context_distance"]}})(),
    )
    assert stage.ran
    for name in ("atlas_by_cell_type", "atlas_by_target", "atlas_dimensions", "atlas_features_ml"):
        assert name in stage.tables and not stage.tables[name].empty


def test_stage_skips_cleanly_when_nothing_ran():
    stage = run_atlas_stage(_cfg(), None)
    assert not stage.ran
    assert stage.status == "skipped"


def test_atlas_defaults_are_off():
    assert Config().atlas.enabled is False


# ---------------------------------------------------------------------------
# A stage that was switched off and a stage that ran and found nothing
# testable are different facts. Recording both as "stage disabled" is the exact
# conflation the atlas exists to prevent.
# ---------------------------------------------------------------------------


def test_absent_dimension_distinguishes_disabled_from_not_testable():
    from perturbseq_pipeline.organoid.atlas import (
        STATUS_DISABLED,
        STATUS_FAILED,
        STATUS_MISSING,
        STATUS_NOT_TESTABLE,
        _absent_reason,
    )

    assert _absent_reason("replicate", {"replicate": "disabled"}) == STATUS_DISABLED
    assert _absent_reason("replicate", {"replicate": "skipped"}) == STATUS_NOT_TESTABLE
    assert _absent_reason("replicate", {"replicate": "failed"}) == STATUS_FAILED
    assert _absent_reason("replicate", {"replicate": "completed"}) == STATUS_MISSING


def test_skipped_replicate_stage_is_not_testable_not_disabled():
    """Regression: a replicate stage that ran and found nothing was reported
    as 'stage disabled', which reads as 'you did not ask for it'."""
    from perturbseq_pipeline.organoid.atlas import (
        STATUS_DISABLED,
        STATUS_NOT_TESTABLE,
        build_atlas,
    )

    cfg = _cfg()
    cfg.replicate.enabled = True
    atlas = build_atlas(
        cfg,
        cell_type_summary=_cell_type_summary(),
        replicate_results=None,          # the stage ran but produced nothing
        replicate_comparison=None,
        stage_status={"cell_type": "completed", "replicate": "skipped"},
    )
    rows = atlas.dimensions.set_index("dimension")["reason"]
    assert rows["replicate-aware DE"] == STATUS_NOT_TESTABLE
    assert rows["replicate-aware DE"] != STATUS_DISABLED
    assert (atlas.by_cell_type["n_de_genes_replicate_level_status"] == STATUS_NOT_TESTABLE).all()


def test_disabled_replicate_stage_is_still_reported_as_disabled():
    from perturbseq_pipeline.organoid.atlas import STATUS_DISABLED, build_atlas

    cfg = _cfg()
    cfg.replicate.enabled = False
    atlas = build_atlas(
        cfg,
        cell_type_summary=_cell_type_summary(),
        stage_status={"cell_type": "completed", "replicate": "disabled"},
    )
    rows = atlas.dimensions.set_index("dimension")["reason"]
    assert rows["replicate-aware DE"] == STATUS_DISABLED
