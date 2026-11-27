"""Cell-type-specific regulatory programs.

Which co-regulated gene programs respond to a perturbation, and are those
programs conserved across cellular identities or specific to one?

The existing co-functional module and pathway-enrichment implementations are
reused; this module runs them per identity and adds the conserved-versus-
context-specific comparison, which needs more than one context to exist.

Communication analysis
----------------------
Ligand–receptor scoring is included only as an **exploratory** output and only
when explicitly enabled. Co-expression of a ligand and a receptor across
dissociated, pooled cells is not evidence that signalling occurred: there is no
spatial information, the cells were physically separated before sequencing, and
in a mosaic organoid the neighbourhood of any cell is unknown. Every row and the
report section say so.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse as sp
from scipy import stats

from ..cluster import LOGNORM_LAYER
from ..config import Config
from ..guides import CLASS_NTC, CLASS_TARGETING, OBS_CLASS, OBS_TARGET
from ..perturbation import benjamini_hochberg

logger = logging.getLogger(__name__)

SCOPE_REGULATORY = "context_specific_exploratory"


@dataclass
class RegulatoryResults:
    """Per-identity programs and their conservation across identities."""

    #: Per (cell type, program): member genes and size.
    programs: pd.DataFrame = field(default_factory=pd.DataFrame)
    #: Per (target, cell type, program): program activity change vs control.
    activity: pd.DataFrame = field(default_factory=pd.DataFrame)
    #: Per program pair across identities: overlap / conservation.
    conservation: pd.DataFrame = field(default_factory=pd.DataFrame)
    #: Pathway enrichment per program, when gene sets are available.
    enrichment: pd.DataFrame = field(default_factory=pd.DataFrame)
    #: Exploratory ligand-receptor co-expression, when enabled.
    communication: pd.DataFrame = field(default_factory=pd.DataFrame)
    notes: List[str] = field(default_factory=list)

    @property
    def ran(self) -> bool:
        return not self.programs.empty


def _matrix(adata: ad.AnnData):
    return adata.layers[LOGNORM_LAYER] if LOGNORM_LAYER in adata.layers else adata.X


def _dense(matrix, rows: np.ndarray, cols: np.ndarray) -> np.ndarray:
    sub = matrix[rows][:, cols]
    return np.asarray(sub.todense()) if sp.issparse(sub) else np.asarray(sub)


def discover_programs(
    adata: ad.AnnData,
    cfg: Config,
    cell_types: pd.Series,
) -> Tuple[pd.DataFrame, List[str]]:
    """Co-expression programs within each identity, from the reference cells.

    Programs are found on control cells so that they describe the identity's own
    regulatory structure rather than the perturbation responses under test.
    """
    rcfg = cfg.regulatory
    notes: List[str] = []
    matrix = _matrix(adata)
    labels = cell_types.reindex(adata.obs_names).astype(str).to_numpy()
    klass = adata.obs[OBS_CLASS].astype(str).to_numpy() if OBS_CLASS in adata.obs.columns else None
    genes = (
        np.flatnonzero(adata.var["highly_variable"].to_numpy())
        if "highly_variable" in adata.var.columns
        else np.arange(adata.n_vars)
    )
    genes = genes[: rcfg.max_genes]
    gene_names = adata.var_names.to_numpy()[genes]

    rows = []
    for cell_type in sorted(set(labels)):
        ref = labels == cell_type
        if klass is not None and rcfg.reference == "control":
            ref = ref & (klass == CLASS_NTC)
        if ref.sum() < rcfg.min_cells:
            continue
        block = _dense(matrix, np.flatnonzero(ref), genes)
        keep = block.std(axis=0) > 0
        if keep.sum() < rcfg.min_program_size * 2:
            del block
            continue
        sub = block[:, keep]
        names = gene_names[keep]
        corr = np.corrcoef(sub, rowvar=False)
        corr = np.nan_to_num(corr, nan=0.0)
        try:
            from scipy.cluster.hierarchy import fcluster, linkage
            from scipy.spatial.distance import squareform

            dist = np.clip(1.0 - corr, 0.0, 2.0)
            np.fill_diagonal(dist, 0.0)
            link = linkage(squareform(dist, checks=False), method=rcfg.linkage_method)
            clusters = fcluster(link, t=rcfg.n_programs, criterion="maxclust")
        except Exception as exc:  # pragma: no cover
            notes.append(f"program discovery failed for {cell_type}: {exc}")
            del block, sub
            continue
        for program in np.unique(clusters):
            members = names[clusters == program]
            if len(members) < rcfg.min_program_size:
                continue
            rows.append(
                {
                    "cell_type": cell_type,
                    "program": f"{cell_type}_P{int(program)}",
                    "n_genes": int(len(members)),
                    "genes": ";".join(map(str, members[: rcfg.max_genes_reported])),
                    "n_reference_cells": int(ref.sum()),
                }
            )
        del block, sub
    out = pd.DataFrame(rows)
    if out.empty:
        notes.append("no identity had enough reference cells and variable genes to define a program")
    else:
        notes.append(
            f"{len(out)} programs across {out['cell_type'].nunique()} identities, defined on "
            f"{rcfg.reference} cells so they describe the identity's regulatory structure rather than "
            "the perturbation responses being tested."
        )
    return out, notes


def program_activity(
    adata: ad.AnnData,
    cfg: Config,
    cell_types: pd.Series,
    programs: pd.DataFrame,
    *,
    units: Optional[pd.Series] = None,
) -> pd.DataFrame:
    """Change in each program's mean expression, perturbed vs control."""
    if programs.empty:
        return pd.DataFrame()
    rcfg = cfg.regulatory
    matrix = _matrix(adata)
    labels = cell_types.reindex(adata.obs_names).astype(str).to_numpy()
    targets = adata.obs[OBS_TARGET].astype(str).to_numpy()
    klass = adata.obs[OBS_CLASS].astype(str).to_numpy()
    var_index = {str(g): i for i, g in enumerate(adata.var_names)}
    unit_values = units.reindex(adata.obs_names).astype(str).to_numpy() if units is not None else None

    rows = []
    for _, prog in programs.iterrows():
        cell_type = str(prog["cell_type"])
        members = [var_index[g] for g in str(prog["genes"]).split(";") if g in var_index]
        if len(members) < rcfg.min_program_size:
            continue
        cols = np.asarray(members)
        in_type = labels == cell_type
        ctrl = in_type & (klass == CLASS_NTC)
        if ctrl.sum() < rcfg.min_control_cells:
            continue
        ctrl_score = _dense(matrix, np.flatnonzero(ctrl), cols).mean(axis=1)
        for target in sorted(set(targets[in_type & (klass == CLASS_TARGETING)])):
            pert = in_type & (targets == target)
            if pert.sum() < rcfg.min_cells_per_target:
                continue
            pert_score = _dense(matrix, np.flatnonzero(pert), cols).mean(axis=1)
            p = float(stats.mannwhitneyu(pert_score, ctrl_score, alternative="two-sided").pvalue)
            row = {
                "target_gene": target,
                "cell_type": cell_type,
                "program": str(prog["program"]),
                "n_cells": int(pert.sum()),
                "n_control": int(ctrl.sum()),
                "mean_activity_perturbed": float(pert_score.mean()),
                "mean_activity_control": float(ctrl_score.mean()),
                "activity_difference": float(pert_score.mean() - ctrl_score.mean()),
                "pvalue_cell_level": p,
                "statistical_scope": SCOPE_REGULATORY,
            }
            if unit_values is not None:
                diffs = []
                for unit in np.unique(unit_values[in_type]):
                    pm = pert & (unit_values == unit)
                    cm = ctrl & (unit_values == unit)
                    if pm.sum() >= 10 and cm.sum() >= 10:
                        diffs.append(
                            float(
                                _dense(matrix, np.flatnonzero(pm), cols).mean()
                                - _dense(matrix, np.flatnonzero(cm), cols).mean()
                            )
                        )
                row["n_units"] = len(diffs)
                row["activity_difference_per_unit"] = float(np.mean(diffs)) if diffs else np.nan
                row["pvalue_per_unit"] = (
                    float(stats.ttest_1samp(np.asarray(diffs), 0.0).pvalue) if len(diffs) >= rcfg.min_units else np.nan
                )
            rows.append(row)
    out = pd.DataFrame(rows)
    if out.empty:
        return out
    out["fdr_cell_level"] = benjamini_hochberg(out["pvalue_cell_level"].fillna(1.0).to_numpy())
    if "pvalue_per_unit" in out.columns and out["pvalue_per_unit"].notna().any():
        valid = out["pvalue_per_unit"].notna()
        out["fdr_per_unit"] = np.nan
        out.loc[valid, "fdr_per_unit"] = benjamini_hochberg(out.loc[valid, "pvalue_per_unit"].to_numpy())
    return out.sort_values("pvalue_cell_level").reset_index(drop=True)


def program_conservation(programs: pd.DataFrame, cfg: Config) -> pd.DataFrame:
    """Which programs recur across identities, and which are specific to one?"""
    if programs.empty or programs["cell_type"].nunique() < 2:
        return pd.DataFrame()
    sets = {
        str(r["program"]): (str(r["cell_type"]), set(str(r["genes"]).split(";")))
        for _, r in programs.iterrows()
    }
    rows = []
    names = sorted(sets)
    for i, a in enumerate(names):
        ct_a, genes_a = sets[a]
        for b in names[i + 1 :]:
            ct_b, genes_b = sets[b]
            if ct_a == ct_b:
                continue
            inter = len(genes_a & genes_b)
            union = len(genes_a | genes_b)
            rows.append(
                {
                    "program_a": a,
                    "cell_type_a": ct_a,
                    "program_b": b,
                    "cell_type_b": ct_b,
                    "n_shared_genes": inter,
                    "jaccard": float(inter / union) if union else 0.0,
                }
            )
    out = pd.DataFrame(rows)
    if out.empty:
        return out
    # Per program: its best match in another identity.
    best = (
        pd.concat(
            [
                out.rename(columns={"program_a": "program", "cell_type_a": "cell_type", "program_b": "match"})[
                    ["program", "cell_type", "match", "jaccard"]
                ],
                out.rename(columns={"program_b": "program", "cell_type_b": "cell_type", "program_a": "match"})[
                    ["program", "cell_type", "match", "jaccard"]
                ],
            ]
        )
        .sort_values("jaccard", ascending=False)
        .groupby("program", as_index=False)
        .first()
    )
    best["classification"] = np.where(
        best["jaccard"] >= cfg.regulatory.conserved_jaccard,
        "conserved across identities",
        "specific to one identity",
    )
    return best.sort_values("jaccard", ascending=False).reset_index(drop=True)


def ligand_receptor_coexpression(
    adata: ad.AnnData,
    cfg: Config,
    cell_types: pd.Series,
    pairs: Sequence[Tuple[str, str]],
) -> Tuple[pd.DataFrame, List[str]]:
    """EXPLORATORY ligand-receptor co-expression between identities.

    This is co-expression, not communication. See the module docstring.
    """
    notes = [
        "Ligand-receptor output is EXPLORATORY co-expression only. The cells were dissociated and "
        "pooled before sequencing, so there is no spatial or neighbourhood information, and "
        "co-expression of a ligand and a receptor is not evidence that signalling occurred.",
    ]
    if not pairs:
        return pd.DataFrame(), notes + ["no ligand-receptor pairs configured; nothing computed"]
    matrix = _matrix(adata)
    labels = cell_types.reindex(adata.obs_names).astype(str).to_numpy()
    var_index = {str(g): i for i, g in enumerate(adata.var_names)}
    identities = sorted(set(labels))
    rows = []
    for ligand, receptor in pairs:
        li, ri = var_index.get(str(ligand)), var_index.get(str(receptor))
        if li is None or ri is None:
            continue
        for source in identities:
            s_mask = np.flatnonzero(labels == source)
            if len(s_mask) < cfg.regulatory.min_cells:
                continue
            l_expr = _dense(matrix, s_mask, np.array([li])).ravel()
            for target_type in identities:
                t_mask = np.flatnonzero(labels == target_type)
                if len(t_mask) < cfg.regulatory.min_cells:
                    continue
                r_expr = _dense(matrix, t_mask, np.array([ri])).ravel()
                rows.append(
                    {
                        "ligand": str(ligand),
                        "receptor": str(receptor),
                        "source_cell_type": source,
                        "target_cell_type": target_type,
                        "mean_ligand": float(l_expr.mean()),
                        "pct_expressing_ligand": float(100 * (l_expr > 0).mean()),
                        "mean_receptor": float(r_expr.mean()),
                        "pct_expressing_receptor": float(100 * (r_expr > 0).mean()),
                        "coexpression_score": float(l_expr.mean() * r_expr.mean()),
                        "statistical_scope": "exploratory_coexpression_not_communication",
                    }
                )
    return pd.DataFrame(rows), notes
