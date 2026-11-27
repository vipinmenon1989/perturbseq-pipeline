"""Figures for the replicate-aware stage.

The point of these is to show *uncertainty*, so effects appear with their
intervals and with the per-unit evidence behind them, never as a bare bar.
"""

from __future__ import annotations

import logging
from typing import Optional

import numpy as np
import pandas as pd

from ..config import Config
from ..plots import FigureRegistry

logger = logging.getLogger(__name__)

SECTION_REPLICATE = "replicate"


def _mpl():
    import matplotlib

    matplotlib.use("Agg", force=False)
    import matplotlib.pyplot as plt

    return plt


def plot_forest(stage, cfg: Config, registry: FigureRegistry) -> None:
    """Strongest replicate-level effects with their confidence intervals."""
    results = stage.results
    if results is None or results.empty:
        return
    plt = _mpl()
    top = results.nsmallest(min(cfg.replicate.top_n_report * 2, len(results)), "pvalue").copy()
    top["label"] = top["target_gene"].astype(str) + " / " + top["cell_type"].astype(str) + " / " + top["gene"].astype(str)
    fig, ax = plt.subplots(figsize=(7.5, max(3.0, 0.3 * len(top))))
    y = np.arange(len(top))
    lo = top["log2fc"] - top["ci_low"]
    hi = top["ci_high"] - top["log2fc"]
    sig = (top["fdr"] < cfg.replicate.fdr_alpha).to_numpy()
    ax.errorbar(
        top["log2fc"],
        y,
        xerr=[lo.abs(), hi.abs()],
        fmt="none",
        ecolor="grey",
        elinewidth=1,
        capsize=2,
    )
    ax.scatter(top["log2fc"], y, c=np.where(sig, "tab:red", "lightsteelblue"), s=22, zorder=3)
    ax.axvline(0, lw=0.7, c="k")
    ax.set_yticks(y)
    ax.set_yticklabels(top["label"], fontsize=6)
    ax.invert_yaxis()
    ax.set_xlabel("replicate-level log2 fold change (95% CI across units)")
    ax.set_title(f"Replicate-level effects ({stage.pseudobulk.design} design)")
    fig.tight_layout()
    registry.save(
        fig,
        "replicate_forest",
        SECTION_REPLICATE,
        "Replicate-level effect sizes",
        "Effect size with its confidence interval across independent experimental units. "
        f"Red: FDR < {cfg.replicate.fdr_alpha}. The interval, not the point, is the result.",
    )


def plot_concordance(stage, cfg: Config, registry: FigureRegistry) -> None:
    """How well units agree about each perturbation."""
    table = stage.concordance
    if table is None or table.empty:
        return
    plt = _mpl()
    fig, axes = plt.subplots(1, 2, figsize=(11, 4), gridspec_kw={"width_ratios": [1.6, 1]})
    data = table.sort_values("median_pairwise_r")
    axes[0].hlines(range(len(data)), data["min_pairwise_r"], data["max_pairwise_r"], color="lightgrey", lw=2)
    axes[0].scatter(data["median_pairwise_r"], range(len(data)), s=20, c="tab:blue", zorder=3)
    axes[0].axvline(0, lw=0.7, c="k")
    axes[0].set_yticks(range(len(data)))
    axes[0].set_yticklabels(data["target_gene"].astype(str) + " / " + data["cell_type"].astype(str), fontsize=6)
    axes[0].set_xlabel("pairwise correlation of per-unit effect profiles")
    axes[0].set_title("Replicate concordance")
    axes[1].hist(table["median_pairwise_r"], bins=20, color="tab:blue")
    axes[1].axvline(float(table["median_pairwise_r"].median()), c="tab:red", ls="--", lw=1)
    axes[1].set_xlabel("median pairwise r")
    axes[1].set_ylabel("contrasts")
    axes[1].set_title("Distribution")
    fig.tight_layout()
    registry.save(
        fig,
        "replicate_concordance",
        SECTION_REPLICATE,
        "Replicate concordance",
        "Agreement between independent units about each perturbation's effect profile. Values near zero "
        "mean the units are not interchangeable, so a negative replicate-level result reflects low power "
        "rather than absence of effect.",
    )


def plot_leave_one_out(stage, cfg: Config, registry: FigureRegistry) -> None:
    """Does any single unit carry the result?"""
    table = stage.leave_one_out
    if table is None or table.empty:
        return
    plt = _mpl()
    fig, ax = plt.subplots(figsize=(7.5, 4.2))
    labels = (table["target_gene"].astype(str) + "/" + table["cell_type"].astype(str) + "/" + table["gene"].astype(str))
    for i, (label, grp) in enumerate(table.groupby(labels, sort=False)):
        ax.scatter(grp["log2fc_without_unit"], np.full(len(grp), i), s=16, c="tab:blue", alpha=0.75)
        ax.scatter([grp["log2fc_all_units"].iloc[0]], [i], marker="|", s=160, c="tab:red", zorder=3)
    ax.axvline(0, lw=0.7, c="k")
    ax.set_xlabel("log2 FC with one unit removed (red bar: all units)")
    ax.set_ylabel("contrast")
    ax.set_yticks([])
    ax.set_title("Leave-one-unit-out sensitivity")
    fig.tight_layout()
    registry.save(
        fig,
        "replicate_leave_one_out",
        SECTION_REPLICATE,
        "Leave-one-unit-out sensitivity",
        "Each blue point is the effect re-estimated with one unit removed; the red bar is the estimate "
        "from all units. A result that swings when one unit is dropped depends on that unit.",
    )


def plot_cell_vs_replicate(stage, cfg: Config, registry: FigureRegistry) -> None:
    """Cell-level versus replicate-level significance, per contrast."""
    table = stage.comparison
    if table is None or table.empty:
        return
    plt = _mpl()
    fig, ax = plt.subplots(figsize=(5.8, 5.2))
    ax.scatter(
        table["n_genes_sig_cell_level"],
        table["n_genes_sig_replicate_level"],
        s=28,
        c=np.where(table["replicate_supported"], "tab:green", "tab:red"),
        alpha=0.85,
    )
    top = max(float(table["n_genes_sig_cell_level"].max()), 1.0)
    ax.plot([0, top], [0, top], ls="--", lw=0.8, c="grey")
    for row in table.head(12).itertuples():
        ax.annotate(
            f"{row.target_gene}/{row.cell_type}",
            (row.n_genes_sig_cell_level, row.n_genes_sig_replicate_level),
            fontsize=6,
        )
    ax.set_xlabel("genes significant, cell-level (exploratory)")
    ax.set_ylabel("genes significant, replicate-level")
    ax.set_title("Cell-level vs replicate-level")
    fig.tight_layout()
    registry.save(
        fig,
        "replicate_vs_cell_level",
        SECTION_REPLICATE,
        "Cell-level versus replicate-level significance",
        "Each point is one (target, cell type) contrast. Points far below the diagonal are driven by "
        "pseudo-replication: significant across cells, not reproducible across independent units. "
        "Green: at least one gene survives replicate-level testing.",
    )


def plot_feasibility(stage, cfg: Config, registry: FigureRegistry) -> None:
    """Which contrasts have enough units to be testable at all."""
    table = stage.feasibility
    if table is None or table.empty:
        return
    plt = _mpl()
    col = "n_units_paired_with_control" if stage.pseudobulk.design == "paired" else "n_units_usable"
    piv = table.pivot_table(index="target_gene", columns="cell_type", values=col, aggfunc="max")
    fig, ax = plt.subplots(figsize=(max(6.0, 0.45 * piv.shape[1] + 4), max(3.5, 0.25 * len(piv))))
    im = ax.imshow(piv.to_numpy(dtype=float), cmap="YlGnBu", aspect="auto")
    ax.set_xticks(range(piv.shape[1]))
    ax.set_xticklabels(piv.columns, rotation=90, fontsize=7)
    ax.set_yticks(range(len(piv)))
    ax.set_yticklabels(piv.index, fontsize=6)
    cb = fig.colorbar(im, ax=ax, shrink=0.75)
    cb.set_label("independent units available", fontsize=7)
    ax.set_title(f"Statistical feasibility (min_replicates = {cfg.replicate.min_replicates})")
    fig.tight_layout()
    registry.save(
        fig,
        "replicate_feasibility",
        SECTION_REPLICATE,
        "Statistical feasibility matrix",
        "Independent experimental units behind each contrast. Cells below the configured minimum are "
        "not tested, and appear in tables/replicate_feasibility.csv with the reason.",
    )


def plot_confounding(stage, cfg: Config, registry: FigureRegistry) -> None:
    """Association between perturbation identity and the design factors."""
    table = stage.confounding
    if table is None or table.empty:
        return
    plt = _mpl()
    fig, ax = plt.subplots(figsize=(6.0, 3.2))
    x = np.arange(len(table))
    ax.bar(x - 0.2, table["cramers_v"], width=0.4, label="observed", color="tab:red")
    ax.bar(x + 0.2, table["permuted_mean_v"], width=0.4, label="permuted labels", color="lightgrey")
    ax.set_xticks(x)
    ax.set_xticklabels(table["factor"], rotation=20, fontsize=8)
    ax.set_ylabel("Cramér's V")
    ax.set_title("Is perturbation representation confounded with the design?")
    ax.legend(fontsize=7, frameon=False)
    fig.tight_layout()
    registry.save(
        fig,
        "replicate_confounding",
        SECTION_REPLICATE,
        "Confounding diagnostics",
        "Association between target identity and each design factor, against a label-permutation "
        "reference. A bar far above its grey counterpart means comparisons that ignore that factor "
        "will partly measure it.",
    )


def make_all(stage, cfg: Config, registry: FigureRegistry) -> None:
    """Draw every replicate-aware figure its data supports."""
    plot_feasibility(stage, cfg, registry)
    plot_confounding(stage, cfg, registry)
    plot_forest(stage, cfg, registry)
    plot_concordance(stage, cfg, registry)
    plot_leave_one_out(stage, cfg, registry)
    plot_cell_vs_replicate(stage, cfg, registry)
