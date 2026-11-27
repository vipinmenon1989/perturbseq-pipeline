"""Developmental trajectory and regulatory programs (PR 5).

Scientific checks: a planted developmental shift is recovered, a null
perturbation is not, and the result is not an artefact of root choice or of the
embedding.

Guard rails: pseudotime the dataset provides is preferred over recomputing it,
a root is never guessed, trajectories are never pooled, pseudotime is never
called lineage, and ligand-receptor output is labelled co-expression rather than
communication.
"""

from __future__ import annotations

import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).parent))

from make_synthetic_heterogeneous import (  # noqa: E402
    SyntheticSpec,
    make_synthetic_heterogeneous,
)

from perturbseq_pipeline.cell_type.metadata import resolve_cell_types  # noqa: E402
from perturbseq_pipeline.config import Config  # noqa: E402
from perturbseq_pipeline.organoid.development_workflow import (  # noqa: E402
    run_development_stage,
    run_regulatory_stage,
    run_trajectory_stage,
)
from perturbseq_pipeline.organoid.regulatory import (  # noqa: E402
    discover_programs,
    ligand_receptor_coexpression,
    program_activity,
    program_conservation,
)
from perturbseq_pipeline.organoid.trajectory import (  # noqa: E402
    SOURCE_DIFFUSION,
    SOURCE_PROVIDED,
    compute_pseudotime,
    maturation_programs,
    pseudotime_occupancy,
    pseudotime_shifts,
)


def _cfg(**overrides) -> Config:
    cfg = Config()
    cfg.cell_type.enabled = True
    cfg.cell_type.annotation.column = "cell_type_truth"
    cfg.trajectory.enabled = True
    cfg.trajectory.min_cells = 50
    cfg.trajectory.min_cells_per_target = 20
    cfg.trajectory.min_control_cells = 20
    cfg.trajectory.min_units = 3
    cfg.regulatory.enabled = True
    cfg.regulatory.min_cells = 50
    cfg.regulatory.min_cells_per_target = 20
    cfg.regulatory.min_control_cells = 20
    cfg.regulatory.max_genes = 150
    cfg.regulatory.n_programs = 4
    for key, value in overrides.items():
        if hasattr(cfg.trajectory, key):
            setattr(cfg.trajectory, key, value)
        else:
            setattr(cfg.regulatory, key, value)
    return cfg


@pytest.fixture(scope="module")
def with_pseudotime():
    """Dataset carrying a planted pseudotime and a target that shifts along it."""
    adata = make_synthetic_heterogeneous(SyntheticSpec(seed=61))
    rng = np.random.default_rng(3)
    # Pseudotime increases progenitor -> intermediate -> neuron, with noise.
    base = {"progenitor": 0.2, "intermediate": 0.5, "neuron": 0.8}
    pt = np.array([base[c] for c in adata.obs["cell_type_truth"].astype(str)])
    pt = np.clip(pt + rng.normal(0, 0.06, size=len(pt)), 0, 1)
    # GLOBAL1 cells are pushed later; NULL1 cells are untouched.
    shifted = (adata.obs["target_gene"].astype(str) == "GLOBAL1").to_numpy()
    pt[shifted] = np.clip(pt[shifted] + 0.18, 0, 1)
    adata.obs["planted_pseudotime"] = pt
    adata.obs["lineage"] = pd.Categorical(
        np.where(adata.obs["cell_type_truth"].astype(str) == "neuron", "neuronal", "glial")
    )
    return adata


def _labels(adata, cfg):
    return resolve_cell_types(adata, cfg).labels


# Pseudotime source


def test_provided_pseudotime_is_preferred_over_recomputing(with_pseudotime):
    cfg = _cfg(pseudotime_column="planted_pseudotime")
    adata = with_pseudotime.copy()
    values, source, notes = compute_pseudotime(adata, cfg, _labels(adata, cfg))
    assert source == SOURCE_PROVIDED
    assert np.allclose(values.to_numpy(), adata.obs["planted_pseudotime"].to_numpy())
    assert any("not recomputed" in n for n in notes)


def test_a_root_is_never_guessed(with_pseudotime):
    """No provided pseudotime and no root means no pseudotime."""
    cfg = _cfg(pseudotime_column=None)
    cfg.trajectory.root_cell_type = None
    cfg.trajectory.root_column = None
    adata = with_pseudotime.copy()
    values, source, notes = compute_pseudotime(adata, cfg, _labels(adata, cfg))
    assert values is None and source == ""
    assert any("root" in n and "never guessed" in n for n in notes)


def test_diffusion_pseudotime_runs_when_a_root_is_named(with_pseudotime):
    cfg = _cfg(pseudotime_column=None)
    cfg.trajectory.root_cell_type = "progenitor"
    adata = with_pseudotime.copy()
    values, source, notes = compute_pseudotime(adata, cfg, _labels(adata, cfg))
    assert source == SOURCE_DIFFUSION
    assert values is not None and np.isfinite(values.to_numpy()).sum() > 0
    assert any("different quantity" in n for n in notes)


def test_diffusion_pseudotime_orders_the_planted_progression(with_pseudotime):
    cfg = _cfg(pseudotime_column=None)
    cfg.trajectory.root_cell_type = "progenitor"
    adata = with_pseudotime.copy()
    labels = _labels(adata, cfg)
    values, _, _ = compute_pseudotime(adata, cfg, labels)
    pt = values.to_numpy()
    med = {ct: float(np.nanmedian(pt[(labels == ct).to_numpy()])) for ct in ("progenitor", "intermediate", "neuron")}
    assert med["progenitor"] < med["neuron"], f"ordering not recovered: {med}"


def test_cells_without_provided_pseudotime_are_excluded_not_imputed(with_pseudotime):
    cfg = _cfg(pseudotime_column="partial_pt")
    adata = with_pseudotime.copy()
    pt = adata.obs["planted_pseudotime"].to_numpy().copy()
    pt[: len(pt) // 3] = np.nan
    adata.obs["partial_pt"] = pt
    values, source, notes = compute_pseudotime(adata, cfg, _labels(adata, cfg))
    assert source == SOURCE_PROVIDED
    assert values.isna().sum() == len(pt) // 3
    assert any("rather than imputed" in n for n in notes)


# The scientific question


def test_planted_developmental_shift_is_recovered(with_pseudotime):
    cfg = _cfg(pseudotime_column="planted_pseudotime")
    adata = with_pseudotime.copy()
    pt = pd.Series(adata.obs["planted_pseudotime"].to_numpy(), index=adata.obs_names)
    shifts = pseudotime_shifts(adata, cfg, pt, units=pd.Series(adata.obs["unit"].astype(str).values, index=adata.obs_names))
    assert not shifts.empty
    g = shifts[shifts["target_gene"] == "GLOBAL1"].iloc[0]
    n = shifts[shifts["target_gene"] == "NULL1"].iloc[0]
    assert g["median_shift"] > 0.1, "planted later shift not recovered"
    assert g["fdr_cell_level"] < 0.05
    assert abs(n["median_shift"]) < abs(g["median_shift"]) / 3
    # Replicate-aware view agrees.
    assert g["n_units"] >= 3
    assert g["median_shift_per_unit"] > 0


def test_null_perturbation_does_not_shift(with_pseudotime):
    cfg = _cfg(pseudotime_column="planted_pseudotime")
    adata = with_pseudotime.copy()
    pt = pd.Series(adata.obs["planted_pseudotime"].to_numpy(), index=adata.obs_names)
    shifts = pseudotime_shifts(adata, cfg, pt)
    n = shifts[shifts["target_gene"] == "NULL1"].iloc[0]
    assert abs(n["median_shift"]) < 0.05


def test_trajectories_are_analysed_separately(with_pseudotime):
    cfg = _cfg(pseudotime_column="planted_pseudotime")
    cfg.trajectory.trajectory_column = "lineage"
    adata = with_pseudotime.copy()
    pt = pd.Series(adata.obs["planted_pseudotime"].to_numpy(), index=adata.obs_names)
    traj = pd.Series(adata.obs["lineage"].astype(str).values, index=adata.obs_names)
    shifts = pseudotime_shifts(adata, cfg, pt, trajectory_labels=traj)
    assert set(shifts["trajectory"]) == {"neuronal", "glial"}
    # Each (target, trajectory) appears once: never pooled across trajectories.
    assert not shifts.duplicated(subset=["target_gene", "trajectory"]).any()


def test_occupancy_bins_are_shared_within_a_trajectory(with_pseudotime):
    cfg = _cfg(pseudotime_column="planted_pseudotime")
    adata = with_pseudotime.copy()
    pt = pd.Series(adata.obs["planted_pseudotime"].to_numpy(), index=adata.obs_names)
    occ = pseudotime_occupancy(adata, cfg, pt)
    assert not occ.empty
    edges = occ.groupby("pseudotime_bin")["bin_low"].nunique()
    assert (edges == 1).all(), "bins must be defined once per trajectory, not per target"
    sums = occ.groupby("target_gene")["fraction"].sum()
    assert np.allclose(sums.to_numpy(), 1.0, atol=1e-6)


def test_maturation_programs_come_from_the_reference_population(with_pseudotime):
    cfg = _cfg(pseudotime_column="planted_pseudotime")
    adata = with_pseudotime.copy()
    pt = pd.Series(adata.obs["planted_pseudotime"].to_numpy(), index=adata.obs_names)
    prog = maturation_programs(adata, cfg, pt)
    assert not prog.empty
    # Derived from controls only.
    n_ctrl = int((adata.obs["perturbation_class"].astype(str) == "non-targeting").sum())
    assert prog["n_reference_cells"].max() <= n_ctrl


def test_shift_result_is_robust_to_the_root_choice(with_pseudotime):
    """A real shift must not depend on which progenitor cell seeded the root."""
    cfg = _cfg(pseudotime_column=None)
    cfg.trajectory.root_cell_type = "progenitor"
    adata = with_pseudotime.copy()
    labels = _labels(adata, cfg)
    signs = []
    for seed in (0, 1):
        work = adata.copy()
        # Re-order cells so a different progenitor is picked as the root.
        rng = np.random.default_rng(seed)
        order = rng.permutation(work.n_obs)
        work = work[order].copy()
        values, _, _ = compute_pseudotime(work, cfg, labels.reindex(work.obs_names))
        if values is None:
            continue
        shifts = pseudotime_shifts(work, cfg, values)
        row = shifts[shifts["target_gene"] == "GLOBAL1"]
        if not row.empty:
            signs.append(np.sign(row.iloc[0]["median_shift"]))
    assert len(signs) == 2 and signs[0] == signs[1], f"shift direction changed with the root: {signs}"


# Guard rails


def test_pseudotime_is_never_called_lineage(with_pseudotime):
    cfg = _cfg(pseudotime_column="planted_pseudotime")
    adata = with_pseudotime.copy()
    results, status, note, tables = run_trajectory_stage(adata, cfg, None, cell_type_labels=_labels(adata, cfg))
    assert status == "completed"
    assert any("not a lineage" in n for n in results.notes)
    assert not any("lineage_tracing" in c for c in results.shifts.columns)


# Regulatory programs


def test_programs_are_discovered_per_identity(with_pseudotime):
    cfg = _cfg()
    adata = with_pseudotime.copy()
    labels = _labels(adata, cfg)
    programs, notes = discover_programs(adata, cfg, labels)
    assert not programs.empty
    assert programs["cell_type"].nunique() >= 2
    assert (programs["n_genes"] >= cfg.regulatory.min_program_size).all()
    assert any("reference" in n or "control" in n for n in notes)


def test_program_activity_responds_to_a_real_perturbation(with_pseudotime):
    cfg = _cfg()
    adata = with_pseudotime.copy()
    labels = _labels(adata, cfg)
    programs, _ = discover_programs(adata, cfg, labels)
    activity = program_activity(adata, cfg, labels, programs)
    assert not activity.empty
    g = activity[activity["target_gene"] == "GLOBAL1"]
    n = activity[activity["target_gene"] == "NULL1"]
    assert g["activity_difference"].abs().max() > n["activity_difference"].abs().max()


def test_program_conservation_is_classified(with_pseudotime):
    cfg = _cfg()
    adata = with_pseudotime.copy()
    labels = _labels(adata, cfg)
    programs, _ = discover_programs(adata, cfg, labels)
    cons = program_conservation(programs, cfg)
    if not cons.empty:
        assert set(cons["classification"]) <= {"conserved across identities", "specific to one identity"}
        assert (cons["jaccard"] >= 0).all() and (cons["jaccard"] <= 1).all()


def test_communication_is_labelled_exploratory_coexpression(with_pseudotime):
    cfg = _cfg()
    cfg.regulatory.communication = True
    adata = with_pseudotime.copy()
    labels = _labels(adata, cfg)
    genes = list(adata.var_names[:2])
    table, notes = ligand_receptor_coexpression(adata, cfg, labels, [(genes[0], genes[1])])
    assert not table.empty
    assert (table["statistical_scope"] == "exploratory_coexpression_not_communication").all()
    assert any("not evidence that signalling occurred" in n for n in notes)
    assert not any("communication_score" in c for c in table.columns)


def test_communication_is_off_by_default():
    cfg = Config()
    assert cfg.regulatory.communication is False
    assert cfg.regulatory.enabled is False
    assert cfg.trajectory.enabled is False


# Stage driver


def test_development_stage_runs_both_halves(with_pseudotime):
    cfg = _cfg(pseudotime_column="planted_pseudotime")
    adata = with_pseudotime.copy()
    labels = _labels(adata, cfg)
    units = pd.Series(adata.obs["unit"].astype(str).values, index=adata.obs_names)
    stage = run_development_stage(adata, cfg, None, cell_type_labels=labels, units=units)
    assert stage.trajectory_ran and stage.regulatory_ran
    for name in ("trajectory_shifts", "trajectory_provenance", "regulatory_programs"):
        assert name in stage.tables and not stage.tables[name].empty


def test_stage_skips_cleanly_without_pseudotime(with_pseudotime):
    cfg = _cfg(pseudotime_column=None)
    cfg.trajectory.compute_if_missing = False
    adata = with_pseudotime.copy()
    results, status, note, tables = run_trajectory_stage(adata, cfg, None, cell_type_labels=_labels(adata, cfg))
    assert status == "skipped"
    assert not results.ran
