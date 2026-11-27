"""Developmental trajectory analysis.

The question: does the perturbation shift *where along development* cells sit,
rather than only what they express at a fixed position?

Two sources of pseudotime, in this order of preference:

``provided``
    A pseudotime column the dataset already carries. Preferred whenever it
    exists, because recomputing it with a different method answers a different
    question and silently replaces the authors' quantity with ours.
``diffusion``
    Scanpy's diffusion pseudotime, computed from a **reference population** (by
    default the controls) and then applied to all cells, so the trajectory is
    not defined by the perturbations being tested.

What this module refuses to do
------------------------------
* It does not read developmental order off UMAP geometry.
* It does not call pseudotime "lineage": a pseudotemporal ordering is not a
  traced lineage, and the feasibility gate in :mod:`.design` says so.
* It does not invent a root. A root must be named, as a cell type or an obs
  column; without one, diffusion pseudotime is not computed.
* It does not compare pseudotime values across trajectories that were fitted
  separately; each trajectory is analysed on its own scale.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

import anndata as ad
import numpy as np
import pandas as pd
from scipy import stats

from ..config import Config
from ..guides import CLASS_NTC, CLASS_TARGETING, OBS_CLASS, OBS_TARGET
from ..perturbation import benjamini_hochberg

logger = logging.getLogger(__name__)

SCOPE_TRAJECTORY = "trajectory"
SOURCE_PROVIDED = "provided"
SOURCE_DIFFUSION = "diffusion"


@dataclass
class TrajectoryResults:
    """Pseudotime and the perturbation-associated shifts along it."""

    #: Per-cell pseudotime actually used, aligned to obs_names.
    pseudotime: Optional[pd.Series] = None
    source: str = ""
    #: Per trajectory: how pseudotime was obtained and over how many cells.
    provenance: pd.DataFrame = field(default_factory=pd.DataFrame)
    #: Per (target, trajectory): shift in pseudotime vs control.
    shifts: pd.DataFrame = field(default_factory=pd.DataFrame)
    #: Per (target, trajectory, bin): cell counts along pseudotime.
    occupancy: pd.DataFrame = field(default_factory=pd.DataFrame)
    #: Genes correlated with pseudotime in the reference population.
    maturation_programs: pd.DataFrame = field(default_factory=pd.DataFrame)
    notes: List[str] = field(default_factory=list)

    @property
    def ran(self) -> bool:
        return not self.shifts.empty


def _reference_mask(adata: ad.AnnData, cfg: Config) -> np.ndarray:
    """Cells the trajectory is built from (controls by default)."""
    if OBS_CLASS not in adata.obs.columns:
        return np.ones(adata.n_obs, dtype=bool)
    klass = adata.obs[OBS_CLASS].astype(str).to_numpy()
    if cfg.trajectory.reference == "control":
        return klass == CLASS_NTC
    if cfg.trajectory.reference == "unperturbed_and_control":
        return np.isin(klass, [CLASS_NTC]) | ~np.isin(klass, [CLASS_TARGETING])
    return np.ones(adata.n_obs, dtype=bool)


def _resolve_root(adata: ad.AnnData, cfg: Config, subset: np.ndarray, cell_types: pd.Series) -> Optional[int]:
    """Index of the root cell, from a named cell type or obs column. Never guessed."""
    tcfg = cfg.trajectory
    if tcfg.root_cell_type:
        mask = subset & (cell_types.to_numpy() == tcfg.root_cell_type)
        if not mask.any():
            return None
        return int(np.flatnonzero(mask)[0])
    if tcfg.root_column and tcfg.root_column in adata.obs.columns:
        values = adata.obs[tcfg.root_column].astype(str).to_numpy()
        mask = subset & (values == str(tcfg.root_value))
        if not mask.any():
            return None
        return int(np.flatnonzero(mask)[0])
    return None


def compute_pseudotime(
    adata: ad.AnnData,
    cfg: Config,
    cell_types: pd.Series,
    *,
    trajectory_mask: Optional[np.ndarray] = None,
    label: str = "all",
) -> Tuple[Optional[pd.Series], str, List[str]]:
    """Pseudotime for one trajectory: provided if available, else diffusion."""
    tcfg = cfg.trajectory
    notes: List[str] = []
    mask = np.ones(adata.n_obs, dtype=bool) if trajectory_mask is None else np.asarray(trajectory_mask, dtype=bool)

    if tcfg.pseudotime_column and tcfg.pseudotime_column in adata.obs.columns:
        values = pd.to_numeric(adata.obs[tcfg.pseudotime_column], errors="coerce")
        covered = values.notna().to_numpy() & mask
        if covered.sum() >= tcfg.min_cells:
            out = pd.Series(np.where(covered, values.to_numpy(), np.nan), index=adata.obs_names)
            notes.append(
                f"[{label}] using the dataset's own pseudotime from obs[{tcfg.pseudotime_column!r}] "
                f"({int(covered.sum()):,} of {int(mask.sum()):,} cells in this trajectory). "
                "It was not recomputed: a different method would answer a different question."
            )
            if covered.sum() < mask.sum():
                notes.append(
                    f"[{label}] {int(mask.sum() - covered.sum()):,} cells of this trajectory have no "
                    "provided pseudotime and are excluded from pseudotime analyses rather than imputed."
                )
            return out, SOURCE_PROVIDED, notes
        notes.append(
            f"[{label}] obs[{tcfg.pseudotime_column!r}] covers only {int(covered.sum())} cells "
            f"(need {tcfg.min_cells}); falling back to diffusion pseudotime."
        )

    if not tcfg.compute_if_missing:
        notes.append(f"[{label}] no usable pseudotime and trajectory.compute_if_missing is false.")
        return None, "", notes

    root = _resolve_root(adata, cfg, mask & _reference_mask(adata, cfg), cell_types)
    if root is None:
        notes.append(
            f"[{label}] no root cell could be resolved. Set trajectory.root_cell_type (recommended) or "
            "trajectory.root_column/root_value. A root is never guessed, so pseudotime is not computed."
        )
        return None, "", notes

    import scanpy as sc

    ref = mask & _reference_mask(adata, cfg)
    if ref.sum() < tcfg.min_cells:
        notes.append(f"[{label}] reference population has {int(ref.sum())} cells (need {tcfg.min_cells}).")
        return None, "", notes

    work = adata[mask].copy()
    try:
        rep = tcfg.representation if tcfg.representation in work.obsm else "X_pca"
        sc.pp.neighbors(work, n_neighbors=tcfg.n_neighbors, use_rep=rep)
        sc.tl.diffmap(work, n_comps=min(tcfg.n_diffusion_components, work.n_obs - 2))
        local_root = int(np.flatnonzero(np.flatnonzero(mask) == root)[0])
        work.uns["iroot"] = local_root
        sc.tl.dpt(work)
        values = pd.Series(np.nan, index=adata.obs_names)
        values.loc[work.obs_names] = work.obs["dpt_pseudotime"].to_numpy()
    except Exception as exc:  # pragma: no cover
        notes.append(f"[{label}] diffusion pseudotime failed: {exc}")
        return None, "", notes
    finally:
        del work

    notes.append(
        f"[{label}] diffusion pseudotime computed on {rep} from a root in "
        f"{tcfg.root_cell_type or tcfg.root_value!r}, over {int(mask.sum()):,} cells. "
        "This is a different quantity from any pseudotime the authors published."
    )
    return values, SOURCE_DIFFUSION, notes


def pseudotime_shifts(
    adata: ad.AnnData,
    cfg: Config,
    pseudotime: pd.Series,
    *,
    trajectory_labels: Optional[pd.Series] = None,
    units: Optional[pd.Series] = None,
) -> pd.DataFrame:
    """Does a perturbation move cells along the trajectory?

    Reported two ways: a cell-level distribution shift, and — when experimental
    units exist — the mean per-unit difference, which is the replicate-aware
    version. Trajectories are analysed separately and never pooled, because
    pseudotime fitted on one trajectory is not on the same scale as another.
    """
    tcfg = cfg.trajectory
    targets = adata.obs[OBS_TARGET].astype(str).to_numpy()
    klass = adata.obs[OBS_CLASS].astype(str).to_numpy()
    pt = pseudotime.reindex(adata.obs_names).to_numpy(dtype=float)
    traj = (
        trajectory_labels.reindex(adata.obs_names).astype(str).to_numpy()
        if trajectory_labels is not None
        else np.full(adata.n_obs, "all")
    )
    unit_values = units.reindex(adata.obs_names).astype(str).to_numpy() if units is not None else None

    rows = []
    for trajectory in sorted(set(traj[~pd.isna(pt)])):
        in_traj = (traj == trajectory) & np.isfinite(pt)
        ctrl = in_traj & (klass == CLASS_NTC)
        if ctrl.sum() < tcfg.min_control_cells:
            continue
        ctrl_pt = pt[ctrl]
        for target in sorted(set(targets[in_traj & (klass == CLASS_TARGETING)])):
            pert = in_traj & (targets == target)
            if pert.sum() < tcfg.min_cells_per_target:
                continue
            pert_pt = pt[pert]
            ks, ks_p = stats.ks_2samp(pert_pt, ctrl_pt)
            mw_p = stats.mannwhitneyu(pert_pt, ctrl_pt, alternative="two-sided").pvalue
            row = {
                "target_gene": target,
                "trajectory": trajectory,
                "n_cells": int(pert.sum()),
                "n_control": int(ctrl.sum()),
                "median_pseudotime_perturbed": float(np.median(pert_pt)),
                "median_pseudotime_control": float(np.median(ctrl_pt)),
                "median_shift": float(np.median(pert_pt) - np.median(ctrl_pt)),
                "ks_statistic": float(ks),
                "pvalue_cell_level": float(mw_p),
                "statistical_scope": "cell_level_exploratory",
            }
            # Replicate-aware version, when units exist.
            if unit_values is not None:
                diffs = []
                for unit in np.unique(unit_values[in_traj]):
                    p_mask = pert & (unit_values == unit)
                    c_mask = ctrl & (unit_values == unit)
                    if p_mask.sum() >= 10 and c_mask.sum() >= 10:
                        diffs.append(float(np.median(pt[p_mask]) - np.median(pt[c_mask])))
                row["n_units"] = len(diffs)
                if len(diffs) >= cfg.trajectory.min_units:
                    arr = np.asarray(diffs)
                    row["median_shift_per_unit"] = float(arr.mean())
                    row["pvalue_per_unit"] = float(stats.ttest_1samp(arr, 0.0).pvalue)
                    sem = float(stats.sem(arr)) if len(arr) > 1 else np.nan
                    half = sem * stats.t.ppf(0.975, len(arr) - 1) if np.isfinite(sem) and sem > 0 else 0.0
                    row["ci_low"] = row["median_shift_per_unit"] - half
                    row["ci_high"] = row["median_shift_per_unit"] + half
                else:
                    row["median_shift_per_unit"] = np.nan
                    row["pvalue_per_unit"] = np.nan
                    row["ci_low"] = row["ci_high"] = np.nan
            rows.append(row)

    out = pd.DataFrame(rows)
    if out.empty:
        return out
    out["fdr_cell_level"] = benjamini_hochberg(out["pvalue_cell_level"].fillna(1.0).to_numpy())
    if "pvalue_per_unit" in out.columns:
        valid = out["pvalue_per_unit"].notna()
        out["fdr_per_unit"] = np.nan
        if valid.any():
            out.loc[valid, "fdr_per_unit"] = benjamini_hochberg(out.loc[valid, "pvalue_per_unit"].to_numpy())
    return out.sort_values("pvalue_cell_level").reset_index(drop=True)


def pseudotime_occupancy(
    adata: ad.AnnData,
    cfg: Config,
    pseudotime: pd.Series,
    *,
    trajectory_labels: Optional[pd.Series] = None,
) -> pd.DataFrame:
    """Fraction of each perturbation's cells in each pseudotime bin."""
    tcfg = cfg.trajectory
    pt = pseudotime.reindex(adata.obs_names).to_numpy(dtype=float)
    targets = adata.obs[OBS_TARGET].astype(str).to_numpy()
    traj = (
        trajectory_labels.reindex(adata.obs_names).astype(str).to_numpy()
        if trajectory_labels is not None
        else np.full(adata.n_obs, "all")
    )
    rows = []
    for trajectory in sorted(set(traj[np.isfinite(pt)])):
        in_traj = (traj == trajectory) & np.isfinite(pt)
        if in_traj.sum() < tcfg.min_cells:
            continue
        # Bins are defined on the whole trajectory so every target shares them.
        edges = np.quantile(pt[in_traj], np.linspace(0, 1, tcfg.n_pseudotime_bins + 1))
        edges[-1] += 1e-9
        for target in sorted(set(targets[in_traj])):
            mask = in_traj & (targets == target)
            if mask.sum() < tcfg.min_cells_per_target:
                continue
            counts, _ = np.histogram(pt[mask], bins=edges)
            total = counts.sum()
            for i, n in enumerate(counts):
                rows.append(
                    {
                        "target_gene": target,
                        "trajectory": trajectory,
                        "pseudotime_bin": i,
                        "bin_low": float(edges[i]),
                        "bin_high": float(edges[i + 1]),
                        "n_cells": int(n),
                        "fraction": float(n / total) if total else np.nan,
                    }
                )
    return pd.DataFrame(rows)


def maturation_programs(
    adata: ad.AnnData,
    cfg: Config,
    pseudotime: pd.Series,
    *,
    trajectory_labels: Optional[pd.Series] = None,
) -> pd.DataFrame:
    """Genes whose expression tracks pseudotime in the reference population.

    Derived from control cells only, so the programme is a property of normal
    development rather than of the perturbations being tested.
    """
    from ..cluster import LOGNORM_LAYER

    tcfg = cfg.trajectory
    matrix = adata.layers[LOGNORM_LAYER] if LOGNORM_LAYER in adata.layers else adata.X
    pt = pseudotime.reindex(adata.obs_names).to_numpy(dtype=float)
    ref = _reference_mask(adata, cfg) & np.isfinite(pt)
    traj = (
        trajectory_labels.reindex(adata.obs_names).astype(str).to_numpy()
        if trajectory_labels is not None
        else np.full(adata.n_obs, "all")
    )
    genes = (
        np.flatnonzero(adata.var["highly_variable"].to_numpy())
        if "highly_variable" in adata.var.columns
        else np.arange(adata.n_vars)
    )
    genes = genes[: tcfg.max_genes]
    rows = []
    for trajectory in sorted(set(traj[ref])):
        mask = ref & (traj == trajectory)
        if mask.sum() < tcfg.min_cells:
            continue
        import scipy.sparse as sp

        sub = matrix[mask][:, genes]
        block = np.asarray(sub.todense()) if sp.issparse(sub) else np.asarray(sub)
        order = pt[mask]
        for j, gi in enumerate(genes):
            values = block[:, j]
            if np.allclose(values, values[0]):
                continue
            rho, p = stats.spearmanr(order, values)
            rows.append(
                {
                    "trajectory": trajectory,
                    "gene": str(adata.var_names[gi]),
                    "spearman_rho": float(rho),
                    "pvalue": float(p),
                    "n_reference_cells": int(mask.sum()),
                    "direction": "increases with pseudotime" if rho > 0 else "decreases with pseudotime",
                }
            )
        del block
    out = pd.DataFrame(rows)
    if out.empty:
        return out
    out["fdr"] = benjamini_hochberg(out["pvalue"].fillna(1.0).to_numpy())
    return out.sort_values(["trajectory", "pvalue"]).reset_index(drop=True)
