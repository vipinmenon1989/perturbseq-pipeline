"""Within-cell-type perturbation analysis.

The default pipeline asks "what does this perturbation do?". This module asks
"what does it do *here*?" — comparing perturbed against control cells inside each
cellular identity, so that an effect confined to one cell type is distinguishable
from one shared across all of them.

Statistical scope
-----------------
Every test here is a **cell-level** test: cells of one target inside one cell
type against control cells of the same cell type. Cells are not independent
replicates, so every result produced here carries ``statistical_scope =
'cell_level_exploratory'``. Replicate-level inference is PR 2's job, and the two
are deliberately kept in separate tables so they cannot be confused.

Knockout caveat
---------------
``target_expression_by_cell_type`` reports each target's own transcript per cell
type because it is informative, not because it is a validity criterion. A CRISPR
knockout produces frameshifts; the transcript may fall, stay flat, or rise. No
function in this module filters, ranks or flags a perturbation by transcript
depletion.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse as sp
from scipy import stats

from ..cluster import LOGNORM_LAYER
from ..config import Config
from ..guides import CLASS_NTC, CLASS_TARGETING, OBS_CLASS, OBS_GUIDE, OBS_TARGET
from ..perturbation import benjamini_hochberg
from .metadata import OBS_CELL_TYPE, CellTypeContext

logger = logging.getLogger(__name__)

#: Value written to the ``statistical_scope`` column of every table below.
SCOPE_CELL_LEVEL = "cell_level_exploratory"


@dataclass
class CellTypeResults:
    """Everything the cell-type stage produces."""

    #: One row per (target, cell type, gene) that was tested.
    differential: pd.DataFrame = field(default_factory=pd.DataFrame)
    #: One row per (target, cell type): effect size summary and testability.
    summary: pd.DataFrame = field(default_factory=pd.DataFrame)
    #: Cells per target per cell type.
    representation: pd.DataFrame = field(default_factory=pd.DataFrame)
    #: Cells per target per experimental unit.
    representation_by_unit: pd.DataFrame = field(default_factory=pd.DataFrame)
    #: Target's own transcript per cell type.
    target_expression: pd.DataFrame = field(default_factory=pd.DataFrame)
    #: Per-identity annotation coverage and testability.
    coverage: pd.DataFrame = field(default_factory=pd.DataFrame)
    #: Contrasts that were not attempted, with the reason.
    skipped: pd.DataFrame = field(default_factory=pd.DataFrame)
    #: Per-guide agreement within a cell type, when guides are independent.
    guide_concordance: pd.DataFrame = field(default_factory=pd.DataFrame)
    notes: List[str] = field(default_factory=list)

    @property
    def n_contrasts(self) -> int:
        return 0 if self.summary.empty else int(len(self.summary))

    @property
    def cell_types_tested(self) -> List[str]:
        if self.summary.empty:
            return []
        return sorted(self.summary["cell_type"].astype(str).unique())


def _expression(expr: ad.AnnData):
    """Log-normalized matrix used for every comparison (never scaled values)."""
    if LOGNORM_LAYER in expr.layers:
        return expr.layers[LOGNORM_LAYER]
    return expr.X


def _as_csc(matrix):
    return matrix.tocsc() if sp.issparse(matrix) else matrix


def _column(matrix, index: int) -> np.ndarray:
    if sp.issparse(matrix):
        return np.asarray(matrix[:, index].todense()).ravel()
    return np.asarray(matrix[:, index]).ravel()


def _control_mask(expr: ad.AnnData, cfg: Config, target: str) -> np.ndarray:
    """Control cells, using the pipeline's existing control vocabulary."""
    klass = expr.obs[OBS_CLASS].astype(str).to_numpy()
    if cfg.cell_type.control == "ntc":
        return klass == CLASS_NTC
    targets = expr.obs[OBS_TARGET].astype(str).to_numpy()
    return (klass == CLASS_TARGETING) & (targets != target)


def cell_type_representation(
    expr: ad.AnnData,
    ctx: CellTypeContext,
    *,
    unit: Optional[pd.Series] = None,
) -> Dict[str, pd.DataFrame]:
    """Cells per target per cell type, and per experimental unit."""
    targets = expr.obs[OBS_TARGET].astype(str)
    labels = ctx.labels.reindex(expr.obs_names)
    by_type = pd.crosstab(targets, labels)
    by_type.index.name = "target_gene"
    by_type.columns.name = "cell_type"
    out = {"representation": by_type.reset_index()}
    frac = by_type.div(by_type.sum(axis=1).replace(0, np.nan), axis=0)
    out["representation_fraction"] = frac.reset_index()
    if unit is not None:
        by_unit = pd.crosstab(targets, unit.reindex(expr.obs_names).astype(str))
        by_unit.index.name = "target_gene"
        by_unit.columns.name = "experimental_unit"
        out["representation_by_unit"] = by_unit.reset_index()
    return out


def target_expression_by_cell_type(
    expr: ad.AnnData,
    ctx: CellTypeContext,
    cfg: Config,
    targets: Optional[Sequence[str]] = None,
) -> pd.DataFrame:
    """Each target's own transcript, perturbed vs control, within each cell type.

    Descriptive only. A knockout need not reduce its own transcript, so nothing
    here is used to judge whether a perturbation worked.
    """
    matrix = _as_csc(_expression(expr))
    labels = ctx.labels.reindex(expr.obs_names).to_numpy()
    target_col = expr.obs[OBS_TARGET].astype(str).to_numpy()
    klass = expr.obs[OBS_CLASS].astype(str).to_numpy()
    if targets is None:
        targets = sorted(set(target_col[klass == CLASS_TARGETING]))
    var_index = {str(g): i for i, g in enumerate(expr.var_names)}
    ccfg = cfg.cell_type
    rows = []
    for gene in targets:
        idx = var_index.get(str(gene))
        if idx is None:
            continue
        values = _column(matrix, idx)
        ctrl_all = _control_mask(expr, cfg, gene)
        for cell_type in ctx.categories:
            in_type = labels == cell_type
            pert = in_type & (target_col == gene)
            ctrl = in_type & ctrl_all
            if pert.sum() < ccfg.min_cells_per_group or ctrl.sum() < ccfg.min_control_cells:
                continue
            p_vals, c_vals = values[pert], values[ctrl]
            stat, pval = (
                stats.mannwhitneyu(p_vals, c_vals, alternative="two-sided")
                if len(p_vals) > 2 and len(c_vals) > 2
                else (np.nan, np.nan)
            )
            rows.append(
                {
                    "target_gene": gene,
                    "cell_type": cell_type,
                    "n_perturbed": int(pert.sum()),
                    "n_control": int(ctrl.sum()),
                    "mean_lognorm_perturbed": float(p_vals.mean()),
                    "mean_lognorm_control": float(c_vals.mean()),
                    "log2fc": _log2fc(p_vals, c_vals),
                    "pct_expressing_perturbed": float(100 * (p_vals > 0).mean()),
                    "pct_expressing_control": float(100 * (c_vals > 0).mean()),
                    "mannwhitney_p": float(pval) if pval == pval else np.nan,
                    "statistical_scope": SCOPE_CELL_LEVEL,
                }
            )
    out = pd.DataFrame(rows)
    if not out.empty:
        out["fdr"] = benjamini_hochberg(out["mannwhitney_p"].fillna(1.0).to_numpy())
        out = out.sort_values(["target_gene", "cell_type"]).reset_index(drop=True)
    return out


def _log2fc(perturbed: np.ndarray, control: np.ndarray, pseudo: float = 0.01) -> float:
    """Fold change on the linear scale recovered from log1p values."""
    a = float(np.expm1(np.mean(perturbed))) + pseudo
    b = float(np.expm1(np.mean(control))) + pseudo
    return float(np.log2(a / b))


def _select_genes(expr: ad.AnnData, cfg: Config) -> np.ndarray:
    """Genes tested per contrast."""
    ccfg = cfg.cell_type
    if ccfg.genes == "all":
        genes = np.arange(expr.n_vars)
    else:
        if "highly_variable" in expr.var.columns:
            genes = np.flatnonzero(expr.var["highly_variable"].to_numpy())
        else:
            genes = np.arange(expr.n_vars)
    if len(genes) > ccfg.max_genes:
        # Keep the most expressed, deterministically, rather than a random slice.
        matrix = _expression(expr)
        totals = np.asarray(matrix[:, genes].sum(axis=0)).ravel()
        genes = genes[np.argsort(-totals)[: ccfg.max_genes]]
        genes.sort()
    return genes


def _mann_whitney_block(values: np.ndarray, pert: np.ndarray, ctrl: np.ndarray) -> tuple:
    """Vectorized two-sided Mann-Whitney over a (cells x genes) dense block."""
    a, b = values[pert], values[ctrl]
    if a.shape[0] < 3 or b.shape[0] < 3:
        n = values.shape[1]
        return np.full(n, np.nan), np.full(n, np.nan)
    stat, pvals = stats.mannwhitneyu(a, b, alternative="two-sided", axis=0)
    return np.asarray(stat, dtype=float), np.asarray(pvals, dtype=float)


def test_within_cell_type(
    expr: ad.AnnData,
    ctx: CellTypeContext,
    cfg: Config,
    *,
    unit: Optional[pd.Series] = None,
) -> CellTypeResults:
    """Perturbed vs control within each cell type, for every testable contrast.

    Returns per-gene statistics plus a per-contrast summary and an explicit
    table of everything that was skipped and why.
    """
    ccfg = cfg.cell_type
    labels = ctx.labels.reindex(expr.obs_names).to_numpy()
    target_col = expr.obs[OBS_TARGET].astype(str).to_numpy()
    klass = expr.obs[OBS_CLASS].astype(str).to_numpy()
    all_targets = sorted(set(target_col[klass == CLASS_TARGETING]))
    gene_idx = _select_genes(expr, cfg)
    matrix = _expression(expr)
    notes: List[str] = [
        "Cell-level tests: cells within one cell type are not independent replicates. "
        "Treat every p-value in this table as exploratory.",
    ]
    if ccfg.control == "ntc":
        notes.append("Control population: non-targeting cells of the same cell type.")
    else:
        notes.append("Control population: cells assigned to a different target, within the same cell type.")

    rows: List[pd.DataFrame] = []
    summary_rows: List[dict] = []
    skipped_rows: List[dict] = []
    gene_names = expr.var_names.to_numpy()[gene_idx]

    for cell_type in ctx.categories:
        in_type = labels == cell_type
        n_type = int(in_type.sum())
        # Dense block for this cell type only: cells x selected genes.
        sub = matrix[in_type][:, gene_idx]
        block = np.asarray(sub.todense()) if sp.issparse(sub) else np.asarray(sub)
        type_targets = target_col[in_type]
        type_klass = klass[in_type]
        for target in all_targets:
            pert = type_targets == target
            ctrl_all = _control_mask(expr, cfg, target)[in_type]
            n_pert, n_ctrl = int(pert.sum()), int(ctrl_all.sum())
            if n_pert < ccfg.min_cells_per_group or n_ctrl < ccfg.min_control_cells:
                skipped_rows.append(
                    {
                        "target_gene": target,
                        "cell_type": cell_type,
                        "n_perturbed": n_pert,
                        "n_control": n_ctrl,
                        "n_cells_in_type": n_type,
                        "reason": (
                            f"fewer than {ccfg.min_cells_per_group} perturbed cells"
                            if n_pert < ccfg.min_cells_per_group
                            else f"fewer than {ccfg.min_control_cells} control cells"
                        ),
                    }
                )
                continue
            stat, pvals = _mann_whitney_block(block, pert, ctrl_all)
            mean_p = block[pert].mean(axis=0)
            mean_c = block[ctrl_all].mean(axis=0)
            lfc = np.log2((np.expm1(mean_p) + 0.01) / (np.expm1(mean_c) + 0.01))
            fdr = benjamini_hochberg(np.nan_to_num(pvals, nan=1.0))
            frame = pd.DataFrame(
                {
                    "target_gene": target,
                    "cell_type": cell_type,
                    "gene": gene_names,
                    "n_perturbed": n_pert,
                    "n_control": n_ctrl,
                    "mean_lognorm_perturbed": mean_p,
                    "mean_lognorm_control": mean_c,
                    "log2fc": lfc,
                    "pvalue": pvals,
                    "fdr": fdr,
                    "statistical_scope": SCOPE_CELL_LEVEL,
                }
            )
            n_sig = int((frame["fdr"] < ccfg.fdr_alpha).sum())
            rows.append(frame[frame["fdr"] < ccfg.fdr_alpha] if n_sig else frame.head(0))
            summary_rows.append(
                {
                    "target_gene": target,
                    "cell_type": cell_type,
                    "n_perturbed": n_pert,
                    "n_control": n_ctrl,
                    "n_genes_tested": int(len(gene_names)),
                    "n_genes_fdr_sig": n_sig,
                    "median_abs_log2fc_sig": (
                        float(np.median(np.abs(frame.loc[frame["fdr"] < ccfg.fdr_alpha, "log2fc"]))) if n_sig else 0.0
                    ),
                    "max_abs_log2fc": float(np.nanmax(np.abs(lfc))) if len(lfc) else np.nan,
                    "effect_magnitude": float(np.sqrt(np.nansum(lfc**2))),
                    "statistical_scope": SCOPE_CELL_LEVEL,
                }
            )
        del block

    differential = (
        pd.concat(rows, ignore_index=True) if rows else pd.DataFrame(columns=["target_gene", "cell_type", "gene"])
    )
    summary = pd.DataFrame(summary_rows)
    if not summary.empty:
        summary = summary.sort_values(["target_gene", "cell_type"]).reset_index(drop=True)
    skipped = pd.DataFrame(skipped_rows)

    results = CellTypeResults(
        differential=differential,
        summary=summary,
        skipped=skipped,
        notes=notes,
    )
    rep = cell_type_representation(expr, ctx, unit=unit)
    results.representation = rep["representation"]
    results.representation_by_unit = rep.get("representation_by_unit", pd.DataFrame())
    if ccfg.target_expression:
        results.target_expression = target_expression_by_cell_type(expr, ctx, cfg, all_targets)
    if ccfg.guide_concordance:
        results.guide_concordance = _guide_concordance(expr, ctx, cfg, summary)
    logger.info(
        "Cell-type analysis: %d contrasts tested across %d identities, %d skipped",
        len(summary),
        summary["cell_type"].nunique() if not summary.empty else 0,
        len(skipped),
    )
    return results


def _guide_concordance(expr: ad.AnnData, ctx: CellTypeContext, cfg: Config, summary: pd.DataFrame) -> pd.DataFrame:
    """Do independent guides for one target agree within a cell type?

    Only produced when a target really has several independently observed
    guides. In designs where one label corresponds to one guide (or to a
    cassette that cannot be resolved into its guides), this returns an empty
    table with the reason recorded by the caller.
    """
    if OBS_GUIDE not in expr.obs.columns or summary.empty:
        return pd.DataFrame()
    guides = expr.obs[OBS_GUIDE].astype(str)
    targets = expr.obs[OBS_TARGET].astype(str)
    per_target = guides.groupby(targets).nunique()
    if (per_target > 1).sum() == 0:
        return pd.DataFrame()
    ccfg = cfg.cell_type
    labels = ctx.labels.reindex(expr.obs_names)
    matrix = _as_csc(_expression(expr))
    var_index = {str(g): i for i, g in enumerate(expr.var_names)}
    rows = []
    for (target, cell_type), _ in summary.set_index(["target_gene", "cell_type"]).iterrows():
        if per_target.get(target, 0) < 2:
            continue
        idx = var_index.get(str(target))
        if idx is None:
            continue
        values = _column(matrix, idx)
        in_type = (labels == cell_type).to_numpy()
        ctrl = in_type & _control_mask(expr, cfg, target)
        if ctrl.sum() < ccfg.min_control_cells:
            continue
        control_mean = float(values[ctrl].mean())
        per_guide = []
        for guide in sorted(guides[(targets == target)].unique()):
            mask = in_type & (guides == guide).to_numpy()
            if mask.sum() < ccfg.min_cells_per_guide:
                continue
            per_guide.append((guide, int(mask.sum()), _log2fc(values[mask], values[ctrl])))
        if len(per_guide) < 2:
            continue
        lfcs = np.array([x[2] for x in per_guide])
        rows.append(
            {
                "target_gene": target,
                "cell_type": cell_type,
                "n_guides": len(per_guide),
                "guides": ";".join(x[0] for x in per_guide),
                "mean_log2fc": float(lfcs.mean()),
                "sd_log2fc": float(lfcs.std(ddof=1)) if len(lfcs) > 1 else np.nan,
                "all_same_sign": bool(np.all(lfcs > 0) or np.all(lfcs < 0)),
                "control_mean_lognorm": control_mean,
                "statistical_scope": SCOPE_CELL_LEVEL,
            }
        )
    return pd.DataFrame(rows)


def context_specificity(summary: pd.DataFrame, *, min_cell_types: int = 2) -> pd.DataFrame:
    """How unevenly a target's effect is distributed across cell types.

    Descriptive: it ranks targets by the spread of their per-cell-type effect
    magnitudes, so that an effect confined to one identity stands out from one
    shared by all. It makes no claim of significance.
    """
    if summary.empty:
        return pd.DataFrame()
    rows = []
    for target, grp in summary.groupby("target_gene"):
        if len(grp) < min_cell_types:
            continue
        mags = grp["effect_magnitude"].to_numpy(dtype=float)
        total = float(np.nansum(mags))
        share = mags / total if total > 0 else np.zeros_like(mags)
        # Normalized entropy: 1 = effect spread evenly, 0 = confined to one type.
        with np.errstate(divide="ignore", invalid="ignore"):
            ent = -np.nansum(np.where(share > 0, share * np.log(share), 0.0))
        evenness = float(ent / np.log(len(mags))) if len(mags) > 1 else np.nan
        best = grp.iloc[int(np.nanargmax(mags))]
        rows.append(
            {
                "target_gene": target,
                "n_cell_types_tested": int(len(grp)),
                "total_effect_magnitude": round(total, 4),
                "max_effect_cell_type": str(best["cell_type"]),
                "max_effect_magnitude": round(float(best["effect_magnitude"]), 4),
                "effect_evenness": round(evenness, 4) if evenness == evenness else np.nan,
                "context_specificity": round(1 - evenness, 4) if evenness == evenness else np.nan,
                "n_genes_fdr_sig_total": int(grp["n_genes_fdr_sig"].sum()),
                "statistical_scope": SCOPE_CELL_LEVEL,
            }
        )
    out = pd.DataFrame(rows)
    return out.sort_values("context_specificity", ascending=False).reset_index(drop=True) if not out.empty else out
