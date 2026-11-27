"""Context-specific perturbation scoring.

The existing PS score, lochNESS, energy distance and MMD implementations are
**reused unchanged**. This module runs them once per cellular identity against a
cell-type-matched reference, and adds the comparisons that only make sense once
you have more than one context:

* how strongly a perturbation alters state *within* each identity;
* whether perturbations that look alike in one identity look alike in another;
* which perturbations are globally strong versus context-restricted.

Three correctness rules are enforced rather than merely documented.

**Shared coordinates.** Cross-context comparisons are computed on the parent
object's embedding, so every context is measured in the same space. Distances
fitted independently per context are *not* comparable, and the module says so
in its diagnostics instead of silently putting them on one axis.

**Calibration.** PS scores derived from different reference populations are on
different scales. They are reported per context with their reference size and
composition, and the cross-context table carries a rank-based comparison
alongside the raw values.

**Exchangeability.** When the experiment assigns perturbation at the level of an
experimental unit, permuting individual cells breaks the design. Where a unit
column is available, the permutation null is restricted to permute labels
*within* units; otherwise the stage records that its null is cell-level.
"""

from __future__ import annotations

import copy
import logging
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

import anndata as ad
import numpy as np
import pandas as pd
from scipy import stats

from ..config import Config
from ..distance import compute_energy_distance, compute_mmd
from ..guides import CLASS_NTC, CLASS_TARGETING, OBS_CLASS, OBS_TARGET
from .metadata import CellTypeContext, ExperimentalUnits

logger = logging.getLogger(__name__)

SCOPE_CONTEXT = "context_specific"


@dataclass
class ContextScoreResults:
    """Per-context scores and the cross-context comparisons."""

    #: One row per (target, cell type): distance statistics in the shared space.
    distance: pd.DataFrame = field(default_factory=pd.DataFrame)
    #: One row per (target, cell type): PS summary, when the PS extra is present.
    ps: pd.DataFrame = field(default_factory=pd.DataFrame)
    #: Split-half replication of the PS score: a diagnostic of its in-sample
    #: circularity, never a corrected score.
    ps_split_half: pd.DataFrame = field(default_factory=pd.DataFrame)
    #: One row per (target, cell type): lochNESS summary.
    lochness: pd.DataFrame = field(default_factory=pd.DataFrame)
    #: Target x target similarity per context, stacked long.
    similarity: pd.DataFrame = field(default_factory=pd.DataFrame)
    #: Global vs context-specific response per target.
    cross_context: pd.DataFrame = field(default_factory=pd.DataFrame)
    #: Reference population size and composition per context.
    calibration: pd.DataFrame = field(default_factory=pd.DataFrame)
    #: Phenotype clusters within each context.
    phenotype_modules: pd.DataFrame = field(default_factory=pd.DataFrame)
    notes: List[str] = field(default_factory=list)

    @property
    def ran(self) -> bool:
        return not self.distance.empty or not self.ps.empty or not self.lochness.empty


def _representation(expr: ad.AnnData, cfg: Config) -> Tuple[np.ndarray, str]:
    """The shared coordinate system every context is measured in."""
    key = cfg.context_scores.representation
    if key in expr.obsm:
        return np.asarray(expr.obsm[key]), key
    for fallback in ("X_pca", "X_harmony", "X_umap"):
        if fallback in expr.obsm:
            logger.info("context scores: %r not found, using %r", key, fallback)
            return np.asarray(expr.obsm[fallback]), fallback
    raise ValueError(
        f"context_scores.representation={key!r} is not in obsm and no fallback embedding exists. "
        f"Available: {sorted(expr.obsm)}"
    )


def _subsample(indices: np.ndarray, limit: int, rng: np.random.Generator) -> np.ndarray:
    if limit > 0 and len(indices) > limit:
        return np.sort(rng.choice(indices, limit, replace=False))
    return indices


def _unit_restricted_permutation(
    labels: np.ndarray, units: Optional[np.ndarray], rng: np.random.Generator
) -> np.ndarray:
    """Permute labels within experimental units, preserving the design.

    With no unit information this is an ordinary cell-level permutation, and the
    caller records that the null is cell-level.
    """
    out = labels.copy()
    if units is None:
        rng.shuffle(out)
        return out
    for unit in np.unique(units):
        mask = units == unit
        values = out[mask]
        rng.shuffle(values)
        out[mask] = values
    return out


def context_distance(
    expr: ad.AnnData,
    ctx: CellTypeContext,
    cfg: Config,
    units: Optional[ExperimentalUnits] = None,
) -> Tuple[pd.DataFrame, List[str]]:
    """Energy distance and MMD per (target, cell type), in the shared space.

    Reuses :func:`..distance.compute_energy_distance` and
    :func:`..distance.compute_mmd` unchanged; only the populations handed to
    them are context-restricted.
    """
    ccfg = cfg.context_scores
    coords, rep_key = _representation(expr, cfg)
    labels = ctx.labels.reindex(expr.obs_names).to_numpy()
    targets = expr.obs[OBS_TARGET].astype(str).to_numpy()
    klass = expr.obs[OBS_CLASS].astype(str).to_numpy()
    unit_values = (
        units.units.reindex(expr.obs_names).astype(str).to_numpy() if units is not None and units.column else None
    )
    notes: List[str] = []
    if unit_values is None:
        notes.append(
            "Permutation null is cell-level: no experimental-unit column was available, so cells are "
            "exchangeable only under the assumption that perturbation was assigned per cell."
        )
    else:
        notes.append(
            f"Permutation null is restricted within {units.column!r}: labels are permuted inside each "
            "experimental unit, preserving the level at which perturbation was assigned."
        )

    rng = np.random.default_rng(ccfg.random_seed)
    rows = []
    for cell_type in ctx.categories:
        in_type = labels == cell_type
        ctrl_idx = np.flatnonzero(in_type & (klass == CLASS_NTC))
        if len(ctrl_idx) < ccfg.min_control_cells:
            continue
        ctrl_use = _subsample(ctrl_idx, ccfg.max_control_cells, rng)
        Y = coords[ctrl_use]
        for target in sorted(set(targets[in_type & (klass == CLASS_TARGETING)])):
            pert_idx = np.flatnonzero(in_type & (targets == target) & (klass == CLASS_TARGETING))
            if len(pert_idx) < ccfg.min_cells:
                continue
            pert_use = _subsample(pert_idx, ccfg.max_cells_per_target, rng)
            X = coords[pert_use]
            edist = compute_energy_distance(X, Y)
            mmd = compute_mmd(X, Y) if ccfg.compute_mmd else np.nan
            # Permutation null, restricted to units when they exist.
            pool = np.r_[pert_use, ctrl_use]
            is_pert = np.r_[np.ones(len(pert_use), bool), np.zeros(len(ctrl_use), bool)]
            pool_units = unit_values[pool] if unit_values is not None else None
            null = np.empty(ccfg.n_permutations, dtype=float)
            for i in range(ccfg.n_permutations):
                shuffled = _unit_restricted_permutation(is_pert, pool_units, rng)
                if shuffled.sum() < 2 or (~shuffled).sum() < 2:
                    null[i] = np.nan
                    continue
                null[i] = compute_energy_distance(coords[pool[shuffled]], coords[pool[~shuffled]])
            valid = null[np.isfinite(null)]
            pval = (float((valid >= edist).sum()) + 1) / (len(valid) + 1) if len(valid) else np.nan
            rows.append(
                {
                    "target_gene": target,
                    "cell_type": cell_type,
                    "n_cells": int(len(pert_idx)),
                    "n_control": int(len(ctrl_idx)),
                    "representation": rep_key,
                    "energy_distance": float(edist),
                    "mmd": float(mmd) if mmd == mmd else np.nan,
                    "pvalue": pval,
                    "n_permutations": int(len(valid)),
                    "null_type": "within_unit" if unit_values is not None else "cell_level",
                    "statistical_scope": SCOPE_CONTEXT,
                }
            )
    out = pd.DataFrame(rows)
    if not out.empty:
        from ..perturbation import benjamini_hochberg

        out["fdr"] = benjamini_hochberg(out["pvalue"].fillna(1.0).to_numpy())
        out = out.sort_values(["cell_type", "energy_distance"], ascending=[True, False]).reset_index(drop=True)
    return out, notes


def context_ps_scores(expr: ad.AnnData, ctx: CellTypeContext, cfg: Config) -> Tuple[pd.DataFrame, List[str]]:
    """PS score per (target, cell type), reusing the existing implementation.

    Each context is scored against its own cell-type-matched control
    population, which is the point — and also the reason the resulting scales
    are not directly comparable between contexts. The calibration table records
    the reference each context used.
    """
    from ..ps_score import compute_ps_scores

    ccfg = cfg.context_scores
    labels = ctx.labels.reindex(expr.obs_names).to_numpy()
    notes = [
        "PS scores are computed per cell type against that cell type's own control cells. Scores from "
        "different contexts come from different reference populations and are NOT on a common scale; "
        "compare them by rank, or use the shared-space distance for magnitude comparisons.",
        "The PS signature is derived from the same cells it scores. This circularity is inherent to the "
        "existing implementation and is unchanged here. Enable context_scores.ps_split_half for a "
        "split-half replication diagnostic that measures how far the in-sample score reproduces on "
        "disjoint cells; it quantifies the circularity but does not remove it.",
    ]
    frames = []
    for cell_type in ctx.categories:
        mask = labels == cell_type
        n_ctrl = int(((expr.obs[OBS_CLASS].astype(str) == CLASS_NTC).to_numpy() & mask).sum())
        if mask.sum() < ccfg.min_cells or n_ctrl < ccfg.min_control_cells:
            continue
        sub = expr[mask].copy()
        sub_cfg = copy.deepcopy(cfg)
        sub_cfg.ps_score.enabled = True
        sub_cfg.ps_score.min_cells_per_target = ccfg.min_cells
        sub_cfg.ps_score.min_control_cells = ccfg.min_control_cells
        sub_cfg.ps_score.compute_lda_umap = False
        try:
            result = compute_ps_scores(sub, sub_cfg)
        except Exception as exc:  # pragma: no cover - optional extra may be absent
            notes.append(f"PS score failed for {cell_type}: {exc}")
            continue
        if result is None or result.summary.empty:
            continue
        frame = result.summary.copy()
        frame["cell_type"] = cell_type
        frame["n_reference_cells"] = n_ctrl
        frame["statistical_scope"] = SCOPE_CONTEXT
        frames.append(frame)
        del sub
    out = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
    return out, notes


def _stratified_halves(
    targets: np.ndarray, classes: np.ndarray, seed: int
) -> Tuple[np.ndarray, np.ndarray]:
    """Split cells into two disjoint halves, balanced within each (class, target).

    Splitting at random over the whole context would let one half end up with
    most of a target's cells, so the two halves would not be comparable. The
    split is therefore stratified: every (guide class, target gene) group is
    dealt alternately into the two halves.
    """
    rng = np.random.default_rng(seed)
    fold = np.zeros(len(targets), dtype=np.int8)
    key = pd.Series([f"{c}|{t}" for c, t in zip(classes, targets)])
    for _, idx in key.groupby(key, observed=True).groups.items():
        pos = np.asarray(idx, dtype=int)
        rng.shuffle(pos)
        fold[pos[1::2]] = 1
    return fold == 0, fold == 1


def context_ps_split_half(
    expr: ad.AnnData, ctx: CellTypeContext, cfg: Config
) -> Tuple[pd.DataFrame, List[str]]:
    """Split-half replication of the PS score, exposing its in-sample circularity.

    The PS signature is derived from the very cells it then scores. That
    circularity belongs to the existing ``pertps`` implementation and is **not**
    modified here: applying one half's signature to the other half would mean
    reaching into a validated external method and redesigning it.

    What this does instead is run the *unchanged* implementation twice, on two
    disjoint stratified halves of each context, and report whether the two
    independent estimates agree. A score carried by real signal reproduces
    across halves; a score that mostly fits the cells that defined it does not.

    This is a diagnostic of how much the circularity matters, not a correction
    for it, and the output says so. Each half has about half the cells, so the
    per-target minimum is halved as well and recorded in ``min_cells_used``.
    """
    from ..ps_score import compute_ps_scores

    ccfg = cfg.context_scores
    labels = ctx.labels.reindex(expr.obs_names).to_numpy()
    klass_all = expr.obs[OBS_CLASS].astype(str).to_numpy()
    target_all = expr.obs[OBS_TARGET].astype(str).to_numpy()
    min_cells_half = max(10, int(ccfg.min_cells) // 2)
    min_ctrl_half = max(10, int(ccfg.min_control_cells) // 2)
    notes = [
        "Split-half PS replication: the existing PS implementation was run independently on two "
        "disjoint, stratified halves of each identity. Agreement between the halves measures how far "
        "the in-sample PS score reproduces on cells that did not define its signature. Disagreement "
        "indicates the score is substantially in-sample; it does NOT by itself mean the perturbation "
        "has no effect.",
        f"Each half carries about half the cells, so per-target minima were halved for this diagnostic "
        f"(min_cells_per_target={min_cells_half}, min_control_cells={min_ctrl_half}). Split-half values "
        "are therefore noisier than the reported in-sample score and are not a replacement for it.",
    ]

    rows: List[dict] = []
    for cell_type in ctx.categories:
        mask = labels == cell_type
        n_ctrl = int(((klass_all == CLASS_NTC) & mask).sum())
        if mask.sum() < ccfg.min_cells or n_ctrl < ccfg.min_control_cells:
            continue
        idx = np.flatnonzero(mask)
        half_a, half_b = _stratified_halves(target_all[idx], klass_all[idx], ccfg.random_seed)
        summaries = []
        usable = True
        for fold_name, fold_mask in (("a", half_a), ("b", half_b)):
            sel = idx[fold_mask]
            if len(sel) < min_cells_half or int((klass_all[sel] == CLASS_NTC).sum()) < min_ctrl_half:
                notes.append(
                    f"{cell_type}: split-half not attempted; fold {fold_name} has "
                    f"{len(sel)} cells and {int((klass_all[sel] == CLASS_NTC).sum())} controls."
                )
                usable = False
                break
            sub = expr[sel].copy()
            sub_cfg = copy.deepcopy(cfg)
            sub_cfg.ps_score.enabled = True
            sub_cfg.ps_score.min_cells_per_target = min_cells_half
            sub_cfg.ps_score.min_control_cells = min_ctrl_half
            sub_cfg.ps_score.compute_lda_umap = False
            try:
                result = compute_ps_scores(sub, sub_cfg)
            except Exception as exc:  # pragma: no cover - optional extra may be absent
                notes.append(f"Split-half PS failed for {cell_type} fold {fold_name}: {exc}")
                usable = False
                del sub
                break
            del sub
            if result is None or result.summary.empty:
                usable = False
                break
            summaries.append(result.summary.set_index("target_gene"))
        if not usable or len(summaries) != 2:
            continue
        a, b = summaries
        shared = sorted(set(a.index) & set(b.index))
        if not shared:
            notes.append(f"{cell_type}: no target scored in both halves; split-half not reportable.")
            continue
        va = a.loc[shared, "mean_ps"].astype(float)
        vb = b.loc[shared, "mean_ps"].astype(float)
        if len(shared) >= 3 and va.std() > 0 and vb.std() > 0:
            rho = float(stats.spearmanr(va.to_numpy(), vb.to_numpy()).statistic)
        else:
            rho = float("nan")
        for target in shared:
            rows.append(
                {
                    "cell_type": cell_type,
                    "target_gene": target,
                    "n_cells_fold_a": int(a.loc[target, "n_perturbed_cells"]),
                    "n_cells_fold_b": int(b.loc[target, "n_perturbed_cells"]),
                    "mean_ps_fold_a": float(a.loc[target, "mean_ps"]),
                    "mean_ps_fold_b": float(b.loc[target, "mean_ps"]),
                    "mean_ps_difference": float(a.loc[target, "mean_ps"] - b.loc[target, "mean_ps"]),
                    "split_half_spearman": rho,
                    "n_targets_compared": int(len(shared)),
                    "min_cells_used": int(min_cells_half),
                    "statistical_scope": SCOPE_CONTEXT,
                    "interpretation": (
                        "diagnostic of in-sample circularity; not a corrected PS score"
                    ),
                }
            )
    out = pd.DataFrame(rows)
    if not out.empty:
        out = out.sort_values(["cell_type", "target_gene"]).reset_index(drop=True)
    return out, notes


def context_lochness(
    expr: ad.AnnData, ctx: CellTypeContext, cfg: Config
) -> Tuple[pd.DataFrame, List[str]]:
    """lochNESS per cell type, reusing the existing implementation."""
    from ..lochness import compute_lochness

    ccfg = cfg.context_scores
    labels = ctx.labels.reindex(expr.obs_names).to_numpy()
    notes = [
        "lochNESS is computed within each cell type, so a neighbourhood is drawn from cells of one "
        "identity only. This removes the cell-type composition signal that an unstratified run mixes in."
    ]
    frames = []
    for cell_type in ctx.categories:
        mask = labels == cell_type
        if mask.sum() < ccfg.min_cells_for_lochness:
            continue
        sub = expr[mask].copy()
        sub_cfg = copy.deepcopy(cfg)
        sub_cfg.lochness.enabled = True
        sub_cfg.lochness.min_cells_per_target = ccfg.min_cells
        # The neighbourhood must be smaller than the context it is drawn from.
        sub_cfg.lochness.n_neighbors = int(min(cfg.lochness.n_neighbors, max(10, mask.sum() // 4)))
        try:
            result = compute_lochness(sub, sub_cfg)
        except Exception as exc:  # pragma: no cover
            notes.append(f"lochNESS failed for {cell_type}: {exc}")
            continue
        if result is None or result.summary.empty:
            continue
        frame = result.summary.copy()
        frame["cell_type"] = cell_type
        frame["n_neighbors_used"] = sub_cfg.lochness.n_neighbors
        frame["statistical_scope"] = SCOPE_CONTEXT
        frames.append(frame)
        del sub
    out = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
    return out, notes


def context_similarity(distance_table: pd.DataFrame, expr: ad.AnnData, ctx: CellTypeContext, cfg: Config) -> pd.DataFrame:
    """Target x target phenotypic similarity within each context.

    Computed in the shared representation so that the matrices of different
    contexts can be compared with each other.
    """
    if distance_table.empty:
        return pd.DataFrame()
    ccfg = cfg.context_scores
    coords, _ = _representation(expr, cfg)
    labels = ctx.labels.reindex(expr.obs_names).to_numpy()
    targets = expr.obs[OBS_TARGET].astype(str).to_numpy()
    klass = expr.obs[OBS_CLASS].astype(str).to_numpy()
    rng = np.random.default_rng(ccfg.random_seed)
    rows = []
    for cell_type, grp in distance_table.groupby("cell_type", observed=True):
        names = sorted(grp["target_gene"].astype(str).unique())
        if len(names) < 2:
            continue
        centroids = {}
        for target in names:
            idx = np.flatnonzero((labels == cell_type) & (targets == target) & (klass == CLASS_TARGETING))
            idx = _subsample(idx, ccfg.max_cells_per_target, rng)
            if len(idx) >= ccfg.min_cells:
                centroids[target] = coords[idx].mean(axis=0)
        names = [n for n in names if n in centroids]
        for i, a in enumerate(names):
            for b in names[i + 1 :]:
                d = float(np.linalg.norm(centroids[a] - centroids[b]))
                rows.append({"cell_type": cell_type, "target_a": a, "target_b": b, "centroid_distance": d})
    return pd.DataFrame(rows)


def cross_context_comparison(distance_table: pd.DataFrame, cfg: Config) -> pd.DataFrame:
    """Is a perturbation globally strong, or strong in one context only?

    Uses the shared-space energy distance, so the per-context values really are
    comparable. Rank agreement across contexts is reported alongside the raw
    spread.
    """
    if distance_table.empty:
        return pd.DataFrame()
    rows = []
    piv = distance_table.pivot_table(index="target_gene", columns="cell_type", values="energy_distance")
    ranks = piv.rank(ascending=False)
    for target in piv.index:
        values = piv.loc[target].dropna()
        if len(values) < 2:
            continue
        rows.append(
            {
                "target_gene": target,
                "n_contexts": int(len(values)),
                "mean_energy_distance": float(values.mean()),
                "max_energy_distance": float(values.max()),
                "min_energy_distance": float(values.min()),
                "strongest_context": str(values.idxmax()),
                "weakest_context": str(values.idxmin()),
                "fold_range": float(values.max() / max(values.min(), 1e-12)),
                "coefficient_of_variation": float(values.std(ddof=1) / max(values.mean(), 1e-12)),
                "median_rank": float(ranks.loc[target].dropna().median()),
                "rank_spread": float(ranks.loc[target].dropna().max() - ranks.loc[target].dropna().min()),
                "statistical_scope": SCOPE_CONTEXT,
            }
        )
    out = pd.DataFrame(rows)
    if out.empty:
        return out
    return out.sort_values("coefficient_of_variation", ascending=False).reset_index(drop=True)


def calibration_table(expr: ad.AnnData, ctx: CellTypeContext, cfg: Config) -> pd.DataFrame:
    """Reference population behind each context's scores.

    Scores derived from small or compositionally different references are not
    interchangeable; this table is what makes that visible.
    """
    labels = ctx.labels.reindex(expr.obs_names).to_numpy()
    klass = expr.obs[OBS_CLASS].astype(str).to_numpy()
    rows = []
    for cell_type in ctx.categories:
        mask = labels == cell_type
        n_ctrl = int((mask & (klass == CLASS_NTC)).sum())
        n_pert = int((mask & (klass == CLASS_TARGETING)).sum())
        rows.append(
            {
                "cell_type": cell_type,
                "n_cells": int(mask.sum()),
                "n_control_cells": n_ctrl,
                "n_perturbed_cells": n_pert,
                "control_fraction": round(n_ctrl / max(int(mask.sum()), 1), 4),
                "reference_adequate": n_ctrl >= cfg.context_scores.min_control_cells,
                "note": (
                    ""
                    if n_ctrl >= cfg.context_scores.min_control_cells
                    else f"fewer than {cfg.context_scores.min_control_cells} control cells: scores for this "
                    "context were not computed"
                ),
            }
        )
    return pd.DataFrame(rows)


def phenotype_modules_per_context(similarity: pd.DataFrame, cfg: Config) -> pd.DataFrame:
    """Cluster perturbations by phenotypic similarity inside each context."""
    if similarity.empty:
        return pd.DataFrame()
    from scipy.cluster.hierarchy import fcluster, linkage
    from scipy.spatial.distance import squareform

    rows = []
    for cell_type, grp in similarity.groupby("cell_type", observed=True):
        names = sorted(set(grp["target_a"]) | set(grp["target_b"]))
        if len(names) < 3:
            continue
        index = {n: i for i, n in enumerate(names)}
        mat = np.zeros((len(names), len(names)))
        for row in grp.itertuples():
            i, j = index[row.target_a], index[row.target_b]
            mat[i, j] = mat[j, i] = row.centroid_distance
        try:
            link = linkage(squareform(mat, checks=False), method=cfg.context_scores.linkage_method)
            clusters = fcluster(link, t=cfg.context_scores.n_phenotype_modules, criterion="maxclust")
        except Exception:  # pragma: no cover
            continue
        for name, cluster in zip(names, clusters):
            rows.append(
                {
                    "cell_type": cell_type,
                    "target_gene": name,
                    "phenotype_module": int(cluster),
                    "statistical_scope": SCOPE_CONTEXT,
                }
            )
    return pd.DataFrame(rows)
