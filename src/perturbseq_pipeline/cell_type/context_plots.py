"""Figures for the context-specific scoring stage."""

from __future__ import annotations

import logging

import numpy as np
import pandas as pd

from ..config import Config
from ..plots import FigureRegistry

logger = logging.getLogger(__name__)

SECTION_CONTEXT = "context_scores"


def _mpl():
    import matplotlib

    matplotlib.use("Agg", force=False)
    import matplotlib.pyplot as plt

    return plt


def _heat(ax, data: pd.DataFrame, cmap: str, label: str, center_zero: bool = False):
    values = data.to_numpy(dtype=float)
    if center_zero:
        lim = float(np.nanmax(np.abs(values))) if np.isfinite(values).any() else 1.0
        im = ax.imshow(values, cmap=cmap, aspect="auto", vmin=-lim, vmax=lim)
    else:
        im = ax.imshow(values, cmap=cmap, aspect="auto")
    ax.set_xticks(range(data.shape[1]))
    ax.set_xticklabels(data.columns, rotation=90, fontsize=7)
    ax.set_yticks(range(data.shape[0]))
    ax.set_yticklabels(data.index, fontsize=6)
    cb = ax.figure.colorbar(im, ax=ax, shrink=0.75)
    cb.set_label(label, fontsize=7)


def plot_distance_heatmaps(results, cfg: Config, registry: FigureRegistry) -> None:
    table = results.distance
    if table is None or table.empty:
        return
    plt = _mpl()
    edist = table.pivot_table(index="target_gene", columns="cell_type", values="energy_distance")
    has_mmd = "mmd" in table.columns and table["mmd"].notna().any()
    ncol = 2 if has_mmd else 1
    fig, axes = plt.subplots(1, ncol, figsize=(6.5 * ncol, max(4.0, 0.25 * len(edist))), squeeze=False)
    _heat(axes[0][0], edist, "viridis", "energy distance")
    axes[0][0].set_title("Energy distance per cell type")
    if has_mmd:
        mmd = table.pivot_table(index="target_gene", columns="cell_type", values="mmd")
        _heat(axes[0][1], mmd, "magma", "MMD")
        axes[0][1].set_title("MMD per cell type")
    fig.tight_layout()
    rep = str(table["representation"].iloc[0])
    registry.save(
        fig,
        "context_distance",
        SECTION_CONTEXT,
        "Context-specific perturbation distance",
        f"Energy distance and MMD between perturbed and control cells within each identity, computed in "
        f"the shared {rep} space so the values are comparable across contexts. Blank cells lacked enough "
        "perturbed or control cells.",
    )


def plot_cross_context(results, cfg: Config, registry: FigureRegistry) -> None:
    table = results.cross_context
    if table is None or table.empty:
        return
    plt = _mpl()
    data = table.head(cfg.context_scores.top_n_report * 2)
    fig, axes = plt.subplots(1, 2, figsize=(12, max(3.5, 0.3 * len(data))))
    y = np.arange(len(data))
    axes[0].hlines(y, data["min_energy_distance"], data["max_energy_distance"], color="lightgrey", lw=2)
    axes[0].scatter(data["mean_energy_distance"], y, s=22, c="tab:blue", zorder=3, label="mean")
    axes[0].scatter(data["max_energy_distance"], y, s=18, c="tab:red", marker="|", zorder=3, label="strongest context")
    axes[0].set_yticks(y)
    axes[0].set_yticklabels(data["target_gene"], fontsize=6)
    axes[0].invert_yaxis()
    axes[0].set_xlabel("energy distance (shared space)")
    axes[0].set_title("Range of effect across identities")
    axes[0].legend(fontsize=6, frameon=False)
    axes[1].barh(y, data["coefficient_of_variation"], color="tab:purple")
    axes[1].set_yticks(y)
    axes[1].set_yticklabels([])
    axes[1].invert_yaxis()
    axes[1].set_xlabel("coefficient of variation across identities")
    axes[1].set_title("Global vs context-restricted response")
    for i, row in enumerate(data.itertuples()):
        axes[1].text(float(row.coefficient_of_variation) + 0.005, i, str(row.strongest_context), va="center", fontsize=5.5)
    fig.tight_layout()
    registry.save(
        fig,
        "context_cross_comparison",
        SECTION_CONTEXT,
        "Global versus context-specific response",
        "Left: each perturbation's effect across the identities where it was testable. Right: how unevenly "
        "that effect is distributed — a high value means the response is concentrated in the labelled "
        "identity rather than shared.",
    )


def plot_ps_scores(results, cfg: Config, registry: FigureRegistry) -> None:
    table = results.ps
    if table is None or table.empty:
        return
    value_col = next((c for c in ("ps_score", "mean_ps", "ps") if c in table.columns), None)
    if value_col is None:
        return
    plt = _mpl()
    piv = table.pivot_table(index="target_gene", columns="cell_type", values=value_col)
    fig, axes = plt.subplots(1, 2, figsize=(12, max(4.0, 0.25 * len(piv))))
    _heat(axes[0], piv, "viridis", value_col)
    axes[0].set_title("PS score per identity (raw)")
    _heat(axes[1], piv.rank(ascending=False), "coolwarm", "rank within identity")
    axes[1].set_title("PS rank per identity (comparable)")
    fig.tight_layout()
    registry.save(
        fig,
        "context_ps_score",
        SECTION_CONTEXT,
        "Cell-type-specific PS score",
        "Left: raw PS per identity. These come from different reference populations and are NOT on a "
        "common scale. Right: the rank within each identity, which is comparable across contexts.",
    )


def plot_calibration(results, cfg: Config, registry: FigureRegistry) -> None:
    table = results.calibration
    if table is None or table.empty:
        return
    plt = _mpl()
    fig, ax = plt.subplots(figsize=(7.5, 3.4))
    x = np.arange(len(table))
    colors = ["tab:blue" if ok else "tab:red" for ok in table["reference_adequate"]]
    ax.bar(x, table["n_control_cells"], color=colors)
    ax.axhline(cfg.context_scores.min_control_cells, ls="--", lw=0.8, c="k")
    ax.set_xticks(x)
    ax.set_xticklabels(table["cell_type"], rotation=90, fontsize=7)
    ax.set_yscale("log")
    ax.set_ylabel("control cells in the identity")
    ax.set_title("Reference population per context")
    fig.tight_layout()
    registry.save(
        fig,
        "context_calibration",
        SECTION_CONTEXT,
        "Score calibration diagnostics",
        "Control cells backing each identity's scores. Red bars fall below the configured minimum and "
        "were not scored. Contexts with very different reference sizes produce scores that should be "
        "compared by rank rather than by value.",
    )


def plot_similarity(results, cfg: Config, registry: FigureRegistry) -> None:
    table = results.similarity
    if table is None or table.empty:
        return
    plt = _mpl()
    cell_types = sorted(table["cell_type"].unique())[:4]
    if not cell_types:
        return
    fig, axes = plt.subplots(1, len(cell_types), figsize=(4.6 * len(cell_types), 4.4), squeeze=False)
    for ax, cell_type in zip(axes[0], cell_types):
        grp = table[table["cell_type"] == cell_type]
        names = sorted(set(grp["target_a"]) | set(grp["target_b"]))
        index = {n: i for i, n in enumerate(names)}
        mat = np.zeros((len(names), len(names)))
        for row in grp.itertuples():
            i, j = index[row.target_a], index[row.target_b]
            mat[i, j] = mat[j, i] = row.centroid_distance
        im = ax.imshow(mat, cmap="viridis_r")
        ax.set_xticks(range(len(names)))
        ax.set_xticklabels(names, rotation=90, fontsize=5)
        ax.set_yticks(range(len(names)))
        ax.set_yticklabels(names, fontsize=5)
        ax.set_title(cell_type, fontsize=9)
        fig.colorbar(im, ax=ax, shrink=0.7)
    fig.tight_layout()
    registry.save(
        fig,
        "context_similarity",
        SECTION_CONTEXT,
        "Perturbation similarity within each context",
        "Distance between perturbation centroids in the shared space, per identity. Perturbations that "
        "cluster together in one identity need not cluster together in another.",
    )


def make_all(results, cfg: Config, registry: FigureRegistry) -> None:
    plot_calibration(results, cfg, registry)
    plot_distance_heatmaps(results, cfg, registry)
    plot_cross_context(results, cfg, registry)
    plot_ps_scores(results, cfg, registry)
    plot_similarity(results, cfg, registry)
