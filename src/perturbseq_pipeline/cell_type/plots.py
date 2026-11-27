"""Figures for the cell-type stage.

Every figure states its statistical scope in the caption. Nothing is drawn for
an analysis that did not run: the caller checks for an empty table first.
"""

from __future__ import annotations

import logging
from typing import List, Optional

import anndata as ad
import numpy as np
import pandas as pd

from ..config import Config
from ..guides import CLASS_NTC, OBS_CLASS, OBS_TARGET
from ..plots import FigureRegistry
from .metadata import CellTypeContext
from .perturbation import CellTypeResults

logger = logging.getLogger(__name__)

SECTION_CELL_TYPE = "cell_type"

_SCOPE_NOTE = (
    "Statistical scope: cell-level, exploratory — cells within a cell type are not independent "
    "replicates. See the replicate-aware section for inference."
)


def _mpl():
    import matplotlib

    matplotlib.use("Agg", force=False)
    import matplotlib.pyplot as plt

    return plt


def _heatmap(ax, data: pd.DataFrame, cmap: str, *, center_zero: bool = False, label: str = ""):
    values = data.to_numpy(dtype=float)
    if center_zero:
        limit = float(np.nanmax(np.abs(values))) if np.isfinite(values).any() else 1.0
        im = ax.imshow(values, cmap=cmap, aspect="auto", vmin=-limit, vmax=limit)
    else:
        im = ax.imshow(values, cmap=cmap, aspect="auto")
    ax.set_xticks(range(data.shape[1]))
    ax.set_xticklabels(data.columns, rotation=90, fontsize=7)
    ax.set_yticks(range(data.shape[0]))
    ax.set_yticklabels(data.index, fontsize=7)
    cb = ax.figure.colorbar(im, ax=ax, shrink=0.75)
    if label:
        cb.set_label(label, fontsize=7)
    return im


def plot_cell_type_umap(expr: ad.AnnData, ctx: CellTypeContext, registry: FigureRegistry) -> None:
    """Cell identities on the existing embedding."""
    key = next((k for k in ("X_umap", "X_humap", "X_tsne") if k in expr.obsm), None)
    if key is None:
        logger.info("cell-type plots: no embedding in obsm; skipping the identity UMAP")
        return
    plt = _mpl()
    coords = np.asarray(expr.obsm[key])[:, :2]
    labels = ctx.labels.reindex(expr.obs_names).astype(str).to_numpy()
    names = [*ctx.categories, ctx.unannotated_label]
    names = [n for n in names if (labels == n).any()]
    colors = plt.cm.tab20(np.linspace(0, 1, max(len(names), 1)))
    fig, ax = plt.subplots(figsize=(6.5, 5.5))
    for i, name in enumerate(names):
        mask = labels == name
        color = "lightgrey" if name == ctx.unannotated_label else colors[i]
        ax.scatter(coords[mask, 0], coords[mask, 1], s=2, color=color, linewidths=0, rasterized=True, label=name)
        if name != ctx.unannotated_label and mask.sum() > 5:
            ax.text(np.median(coords[mask, 0]), np.median(coords[mask, 1]), name, fontsize=7, ha="center")
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_xlabel(key.replace("X_", "").upper() + " 1")
    ax.set_ylabel(key.replace("X_", "").upper() + " 2")
    ax.set_title(f"Cell identities ({ctx.source}: {ctx.source_detail})")
    ax.legend(markerscale=4, fontsize=6, ncol=2, loc="center left", bbox_to_anchor=(1.0, 0.5), frameon=False)
    registry.save(
        fig,
        "cell_type_umap",
        SECTION_CELL_TYPE,
        "Cell identities",
        f"Cells coloured by identity, from {ctx.source} ({ctx.source_detail}). "
        f"{ctx.n_annotated:,} of {len(ctx.labels):,} cells annotated ({100 * ctx.coverage:.1f}%).",
    )


def plot_marker_dotplot(
    expr: ad.AnnData, ctx: CellTypeContext, registry: FigureRegistry, markers: Optional[dict] = None
) -> None:
    """Marker expression per identity, when a marker reference is available."""
    if not markers:
        return
    import scanpy as sc

    present = {k: [g for g in v if g in expr.var_names] for k, v in markers.items()}
    present = {k: v for k, v in present.items() if v}
    if not present:
        return
    plt = _mpl()
    work = expr.copy()
    work.obs["_identity"] = pd.Categorical(ctx.labels.reindex(expr.obs_names).astype(str).values)
    try:
        sc.pl.dotplot(work, present, groupby="_identity", show=False, standard_scale="var")
        fig = plt.gcf()
        registry.save(
            fig,
            "cell_type_markers",
            SECTION_CELL_TYPE,
            "Marker expression by identity",
            "Mean expression (colour) and fraction of expressing cells (dot size) for the "
            "configured marker reference, scaled per gene.",
        )
    except Exception as exc:  # pragma: no cover - plotting is best-effort
        logger.warning("cell-type plots: marker dot plot failed (%s)", exc)
    finally:
        del work


def plot_representation(results: CellTypeResults, registry: FigureRegistry, cfg: Config) -> None:
    """Perturbation x cell-type representation."""
    rep = results.representation
    if rep is None or rep.empty:
        return
    plt = _mpl()
    data = rep.set_index("target_gene")
    data = data.loc[data.sum(axis=1).sort_values(ascending=False).index]
    frac = data.div(data.sum(axis=1).replace(0, np.nan), axis=0)
    fig, axes = plt.subplots(1, 2, figsize=(13, max(4.0, 0.22 * len(data))))
    _heatmap(axes[0], np.log10(data + 1), "magma", label="log10(cells + 1)")
    axes[0].set_title("Cells per target per cell type")
    _heatmap(axes[1], frac, "viridis", label="fraction of the target's cells")
    axes[1].set_title("Cell-type composition per target (row-normalised)")
    fig.tight_layout()
    registry.save(
        fig,
        "cell_type_representation",
        SECTION_CELL_TYPE,
        "Perturbation representation across cell types",
        "Left: cells available for each target in each identity. Right: the same counts "
        "normalised per target. Sparse rows limit which contrasts can be tested.",
    )


def plot_target_expression(results: CellTypeResults, registry: FigureRegistry, cfg: Config) -> None:
    """Target's own transcript per cell type."""
    table = results.target_expression
    if table is None or table.empty:
        return
    plt = _mpl()
    piv = table.pivot_table(index="target_gene", columns="cell_type", values="log2fc")
    fig, ax = plt.subplots(figsize=(max(6.0, 0.5 * piv.shape[1] + 4), max(4.0, 0.25 * len(piv))))
    _heatmap(ax, piv, "RdBu_r", center_zero=True, label="log2 FC vs control")
    ax.set_title("Own-transcript change per cell type")
    fig.tight_layout()
    registry.save(
        fig,
        "cell_type_target_expression",
        SECTION_CELL_TYPE,
        "Target transcript by cell type",
        "Log2 fold change of each target's own transcript, perturbed vs control, within each identity. "
        "For a CRISPR knockout this is descriptive only: a frameshift need not reduce the transcript, "
        f"so no perturbation is judged effective or ineffective from this figure. {_SCOPE_NOTE}",
    )


def plot_effect_sizes(results: CellTypeResults, registry: FigureRegistry, cfg: Config) -> None:
    """Per-contrast effect magnitude and significant-gene counts."""
    summary = results.summary
    if summary is None or summary.empty:
        return
    plt = _mpl()
    mag = summary.pivot_table(index="target_gene", columns="cell_type", values="effect_magnitude")
    sig = summary.pivot_table(index="target_gene", columns="cell_type", values="n_genes_fdr_sig")
    fig, axes = plt.subplots(1, 2, figsize=(13, max(4.0, 0.25 * len(mag))))
    _heatmap(axes[0], mag, "viridis", label="effect magnitude (L2 of log2FC)")
    axes[0].set_title("Context-specific effect size")
    _heatmap(axes[1], sig, "magma", label=f"genes at FDR < {cfg.cell_type.fdr_alpha}")
    axes[1].set_title("Significant genes per contrast")
    fig.tight_layout()
    registry.save(
        fig,
        "cell_type_effect_sizes",
        SECTION_CELL_TYPE,
        "Cell-type-specific perturbation effect sizes",
        "Left: magnitude of the expression response in each identity. Right: how many genes reached "
        f"FDR < {cfg.cell_type.fdr_alpha}. Blank cells were not testable. {_SCOPE_NOTE}",
    )


def plot_context_specificity(specificity: pd.DataFrame, registry: FigureRegistry, cfg: Config) -> None:
    """Which perturbations act in one identity rather than all of them."""
    if specificity is None or specificity.empty:
        return
    plt = _mpl()
    data = specificity.head(cfg.cell_type.top_n_report * 2)
    fig, ax = plt.subplots(figsize=(7.5, max(3.0, 0.28 * len(data))))
    ax.barh(range(len(data)), data["context_specificity"], color="tab:purple")
    ax.set_yticks(range(len(data)))
    ax.set_yticklabels(data["target_gene"], fontsize=7)
    ax.invert_yaxis()
    ax.set_xlabel("context specificity (1 = effect confined to one identity, 0 = spread evenly)")
    ax.set_title("Is the response shared across identities or confined to one?")
    for i, row in enumerate(data.itertuples()):
        ax.text(
            float(row.context_specificity) + 0.01,
            i,
            f"max: {row.max_effect_cell_type}",
            va="center",
            fontsize=6,
        )
    fig.tight_layout()
    registry.save(
        fig,
        "cell_type_context_specificity",
        SECTION_CELL_TYPE,
        "Context specificity of each perturbation",
        "Normalised spread of a target's effect magnitude across the identities in which it was "
        f"testable. Descriptive ranking, not a test. {_SCOPE_NOTE}",
    )


def plot_differential_volcano(results: CellTypeResults, registry: FigureRegistry, cfg: Config) -> None:
    """Volcano of the strongest contrasts, one panel each."""
    diff = results.differential
    summary = results.summary
    if diff is None or diff.empty or summary.empty:
        return
    plt = _mpl()
    top = summary.sort_values("n_genes_fdr_sig", ascending=False).head(min(6, len(summary)))
    if top.empty:
        return
    ncol = min(3, len(top))
    nrow = int(np.ceil(len(top) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(4.2 * ncol, 3.4 * nrow), squeeze=False)
    for ax, (_, row) in zip(axes.flat, top.iterrows()):
        sel = diff[(diff["target_gene"] == row["target_gene"]) & (diff["cell_type"] == row["cell_type"])]
        if sel.empty:
            ax.set_axis_off()
            continue
        y = -np.log10(np.clip(sel["pvalue"].to_numpy(dtype=float), 1e-300, None))
        ax.scatter(sel["log2fc"], y, s=6, c="tab:red", linewidths=0)
        ax.axvline(0, lw=0.6, c="k")
        ax.set_xlabel("log2 FC")
        ax.set_ylabel("-log10 p")
        ax.set_title(f"{row['target_gene']} in {row['cell_type']}\n{int(row['n_genes_fdr_sig'])} genes FDR-sig", fontsize=8)
    for ax in axes.flat[len(top) :]:
        ax.set_axis_off()
    fig.tight_layout()
    registry.save(
        fig,
        "cell_type_differential",
        SECTION_CELL_TYPE,
        "Within-cell-type differential expression",
        f"Genes passing FDR < {cfg.cell_type.fdr_alpha} in the contrasts with the most hits. {_SCOPE_NOTE}",
    )


def plot_guide_concordance(results: CellTypeResults, registry: FigureRegistry) -> None:
    """Agreement between independent guides, when they exist."""
    table = results.guide_concordance
    if table is None or table.empty:
        return
    plt = _mpl()
    fig, ax = plt.subplots(figsize=(7, max(3.0, 0.25 * len(table))))
    colors = ["tab:green" if x else "tab:red" for x in table["all_same_sign"]]
    ax.errorbar(
        table["mean_log2fc"],
        range(len(table)),
        xerr=table["sd_log2fc"].fillna(0),
        fmt="o",
        ms=4,
        ecolor="grey",
        elinewidth=1,
        linestyle="none",
    )
    ax.scatter(table["mean_log2fc"], range(len(table)), c=colors, s=18, zorder=3)
    ax.set_yticks(range(len(table)))
    ax.set_yticklabels([f"{r.target_gene} / {r.cell_type}" for r in table.itertuples()], fontsize=6)
    ax.axvline(0, lw=0.6, c="k")
    ax.invert_yaxis()
    ax.set_xlabel("mean log2 FC of the target transcript across its guides")
    ax.set_title("Guide concordance within each identity")
    fig.tight_layout()
    registry.save(
        fig,
        "cell_type_guide_concordance",
        SECTION_CELL_TYPE,
        "Guide concordance",
        "Mean and spread of the per-guide effect for targets with several independently observed "
        "guides. Green: all guides agree in sign. Datasets with one guide per target are absent here.",
    )


def plot_coverage(results: CellTypeResults, registry: FigureRegistry) -> None:
    """Annotation coverage and how many contrasts each identity supports."""
    cov = results.coverage
    if cov is None or cov.empty:
        return
    plt = _mpl()
    fig, ax = plt.subplots(figsize=(8, 3.6))
    data = cov[cov["is_annotated"]] if "is_annotated" in cov.columns else cov
    x = range(len(data))
    ax.bar(x, data["n_cells"], color="steelblue", label="all cells")
    if "n_control_cells" in data.columns:
        ax.bar(x, data["n_control_cells"], color="tab:orange", label="control cells")
    ax.set_xticks(list(x))
    ax.set_xticklabels(data["cell_type"], rotation=90, fontsize=7)
    ax.set_yscale("log")
    ax.set_ylabel("cells")
    ax.set_title("Cells and controls per identity")
    ax.legend(fontsize=7, frameon=False)
    fig.tight_layout()
    registry.save(
        fig,
        "cell_type_coverage",
        SECTION_CELL_TYPE,
        "Annotation coverage",
        "Cells per identity and the control cells available in each. Identities without enough "
        "control cells cannot carry a within-cell-type contrast.",
    )


def make_all(
    expr: ad.AnnData,
    ctx: CellTypeContext,
    results: CellTypeResults,
    specificity: pd.DataFrame,
    registry: FigureRegistry,
    cfg: Config,
    markers: Optional[dict] = None,
) -> None:
    """Draw every cell-type figure that its data supports."""
    plot_cell_type_umap(expr, ctx, registry)
    plot_marker_dotplot(expr, ctx, registry, markers)
    plot_coverage(results, registry)
    plot_representation(results, registry, cfg)
    plot_target_expression(results, registry, cfg)
    plot_effect_sizes(results, registry, cfg)
    plot_context_specificity(specificity, registry, cfg)
    plot_differential_volcano(results, registry, cfg)
    plot_guide_concordance(results, registry)
