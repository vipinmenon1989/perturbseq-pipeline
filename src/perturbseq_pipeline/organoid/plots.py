"""Figures for the organoid stage.

No figure is drawn for an analysis the design does not support; the feasibility
table carries those instead, so the report never shows a plot implying a result
that could not be computed.
"""

from __future__ import annotations

import logging

import numpy as np
import pandas as pd

from ..config import Config
from ..plots import FigureRegistry

logger = logging.getLogger(__name__)

SECTION_ORGANOID = "organoid"


def _mpl():
    import matplotlib

    matplotlib.use("Agg", force=False)
    import matplotlib.pyplot as plt

    return plt


def plot_pool_composition(stage, cfg: Config, registry: FigureRegistry) -> None:
    table = stage.results.composition if stage.results else None
    if table is None or table.empty:
        return
    plt = _mpl()
    wide = table.pivot_table(index="experimental_unit", columns="cell_type", values="fraction", fill_value=0.0)
    fig, ax = plt.subplots(figsize=(max(7.0, 0.45 * len(wide) + 3), 4.4))
    bottom = np.zeros(len(wide))
    colors = plt.cm.tab20(np.linspace(0, 1, wide.shape[1]))
    for i, col in enumerate(wide.columns):
        ax.bar(range(len(wide)), wide[col], bottom=bottom, color=colors[i], label=str(col), width=0.85)
        bottom += wide[col].to_numpy()
    ax.set_xticks(range(len(wide)))
    ax.set_xticklabels(wide.index, rotation=90, fontsize=6)
    ax.set_ylabel("fraction of cells")
    ax.set_title("Cell-type composition per experimental unit")
    ax.legend(ncol=2, fontsize=5.5, bbox_to_anchor=(1.0, 1.0), loc="upper left", frameon=False)
    fig.tight_layout()
    registry.save(
        fig,
        "organoid_pool_composition",
        SECTION_ORGANOID,
        "Composition per experimental unit",
        "Each bar is one unit. Spread between bars is the experiment's own unit-to-unit variability, "
        "which sets the floor on what a composition effect must exceed to be detectable.",
    )


def plot_differential_abundance(stage, cfg: Config, registry: FigureRegistry) -> None:
    table = stage.results.abundance if stage.results else None
    if table is None or table.empty:
        return
    plt = _mpl()
    sel = table[table["testable"]]
    if sel.empty:
        return
    piv = sel.pivot_table(index="target_gene", columns="cell_type", values="clr_difference")
    sig = sel.pivot_table(index="target_gene", columns="cell_type", values="fdr_per_unit")
    fig, ax = plt.subplots(figsize=(max(6.5, 0.5 * piv.shape[1] + 4), max(4.0, 0.3 * len(piv))))
    lim = float(np.nanmax(np.abs(piv.to_numpy()))) if np.isfinite(piv.to_numpy()).any() else 1.0
    im = ax.imshow(piv.to_numpy(dtype=float), cmap="RdBu_r", vmin=-lim, vmax=lim, aspect="auto")
    if sig is not None:
        mask = (sig.reindex_like(piv) < cfg.organoid.fdr_alpha).to_numpy()
        yy, xx = np.where(np.nan_to_num(mask, nan=False))
        ax.scatter(xx, yy, marker="*", s=22, c="k")
    ax.set_xticks(range(piv.shape[1]))
    ax.set_xticklabels(piv.columns, rotation=90, fontsize=7)
    ax.set_yticks(range(len(piv)))
    ax.set_yticklabels(piv.index, fontsize=6)
    cb = fig.colorbar(im, ax=ax, shrink=0.75)
    cb.set_label("CLR difference (perturbed − control)", fontsize=7)
    ax.set_title("Differential cellular abundance")
    fig.tight_layout()
    registry.save(
        fig,
        "organoid_differential_abundance",
        SECTION_ORGANOID,
        "Differential cellular abundance",
        "Centred-log-ratio difference in cell-type representation, averaged over experimental units. "
        f"Stars mark FDR < {cfg.organoid.fdr_alpha} in the per-unit (replicate-aware) test. Proportions "
        "are compositional: a positive cell can be produced by depletion elsewhere in the same row.",
    )


def plot_abundance_forest(stage, cfg: Config, registry: FigureRegistry) -> None:
    table = stage.results.abundance if stage.results else None
    if table is None or table.empty:
        return
    sel = table[table["testable"]].dropna(subset=["clr_difference"]).nsmallest(
        min(cfg.organoid.top_n_report * 2, int(table["testable"].sum())), "pvalue_per_unit"
    )
    if sel.empty:
        return
    plt = _mpl()
    fig, ax = plt.subplots(figsize=(7.5, max(3.0, 0.3 * len(sel))))
    y = np.arange(len(sel))
    ax.errorbar(
        sel["clr_difference"],
        y,
        xerr=[
            (sel["clr_difference"] - sel["clr_ci_low"]).abs(),
            (sel["clr_ci_high"] - sel["clr_difference"]).abs(),
        ],
        fmt="none",
        ecolor="grey",
        elinewidth=1,
        capsize=2,
    )
    colors = np.where(sel["fdr_per_unit"] < cfg.organoid.fdr_alpha, "tab:red", "lightsteelblue")
    ax.scatter(sel["clr_difference"], y, c=colors, s=24, zorder=3)
    ax.axvline(0, lw=0.7, c="k")
    ax.set_yticks(y)
    ax.set_yticklabels(sel["target_gene"].astype(str) + " / " + sel["cell_type"].astype(str), fontsize=6)
    ax.invert_yaxis()
    ax.set_xlabel("CLR difference across units (95% CI)")
    ax.set_title("Replicate-aware abundance effects")
    fig.tight_layout()
    registry.save(
        fig,
        "organoid_abundance_forest",
        SECTION_ORGANOID,
        "Replicate-aware abundance effects",
        "Composition effects with their uncertainty across experimental units. The interval, not the "
        "point, is the result; intervals spanning zero are not evidence of an effect.",
    )


def plot_phenotype_split(stage, cfg: Config, registry: FigureRegistry) -> None:
    table = stage.results.phenotype_split if stage.results else None
    if table is None or table.empty or table["transcriptional_magnitude"].isna().all():
        return
    plt = _mpl()
    fig, ax = plt.subplots(figsize=(6.0, 5.4))
    ax.scatter(table["transcriptional_magnitude"], table["compositional_magnitude"], s=30, c="tab:blue")
    for row in table.itertuples():
        if np.isfinite(getattr(row, "transcriptional_magnitude", np.nan)):
            ax.annotate(str(row.target_gene), (row.transcriptional_magnitude, row.compositional_magnitude), fontsize=6)
    ax.axvline(float(np.nanmedian(table["transcriptional_magnitude"])), ls="--", lw=0.7, c="grey")
    ax.axhline(float(np.nanmedian(table["compositional_magnitude"])), ls="--", lw=0.7, c="grey")
    ax.set_xlabel("transcriptional magnitude (within-cell-type effect)")
    ax.set_ylabel("compositional magnitude (CLR norm)")
    ax.set_title("Compositional versus transcriptional phenotype")
    fig.tight_layout()
    registry.save(
        fig,
        "organoid_phenotype_split",
        SECTION_ORGANOID,
        "Compositional versus transcriptional phenotype",
        "Two genuinely different phenotypes on two axes. A perturbation can change which cells exist, "
        "what they express, both, or neither; dashed lines are this dataset's medians, so the "
        "classification is relative and descriptive rather than a test.",
    )


def plot_quality(stage, cfg: Config, registry: FigureRegistry) -> None:
    table = stage.quality
    if table is None or table.empty:
        return
    metric = next((c for c in ("total_counts", "n_genes_by_counts", "pct_counts_mt") if c in table.columns), None)
    if metric is None:
        return
    plt = _mpl()
    piv = table.pivot_table(index="experimental_unit", columns="cell_type", values=metric)
    fig, ax = plt.subplots(figsize=(max(6.0, 0.45 * piv.shape[1] + 4), max(3.5, 0.3 * len(piv))))
    im = ax.imshow(piv.to_numpy(dtype=float), cmap="viridis", aspect="auto")
    ax.set_xticks(range(piv.shape[1]))
    ax.set_xticklabels(piv.columns, rotation=90, fontsize=7)
    ax.set_yticks(range(len(piv)))
    ax.set_yticklabels(piv.index, fontsize=6)
    cb = fig.colorbar(im, ax=ax, shrink=0.75)
    cb.set_label(f"median {metric}", fontsize=7)
    ax.set_title(f"Quality by unit and cell type ({metric})")
    fig.tight_layout()
    registry.save(
        fig,
        "organoid_quality",
        SECTION_ORGANOID,
        "Organoid quality by unit and cell type",
        "Median quality metric per unit and identity. Organoid quality varies far more between units "
        "than between cells, so depth differences here are a covariate for every downstream comparison.",
    )


def make_all(stage, cfg: Config, registry: FigureRegistry) -> None:
    plot_pool_composition(stage, cfg, registry)
    plot_differential_abundance(stage, cfg, registry)
    plot_abundance_forest(stage, cfg, registry)
    plot_phenotype_split(stage, cfg, registry)
    plot_quality(stage, cfg, registry)
