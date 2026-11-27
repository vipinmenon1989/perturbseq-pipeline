"""Figures for the integrated atlas.

Every figure shows missingness explicitly — a dimension that was not measured is
drawn as a gap, never as a zero.
"""

from __future__ import annotations

import logging

import numpy as np
import pandas as pd

from ..config import Config
from ..plots import FigureRegistry

logger = logging.getLogger(__name__)

SECTION_ATLAS = "atlas"

#: Dimensions shown on the multidimensional heatmap, in reading order.
_DIMENSIONS = [
    ("transcriptional_magnitude", "transcriptional"),
    ("n_de_genes_replicate_level", "reproducible DE"),
    ("energy_distance", "phenotypic distance"),
    ("ps_score", "PS score"),
    ("lochness", "lochNESS"),
    ("clr_difference", "composition"),
    ("pseudotime_shift", "developmental"),
    ("max_abs_program_response", "regulatory"),
]


def _mpl():
    import matplotlib

    matplotlib.use("Agg", force=False)
    import matplotlib.pyplot as plt

    return plt


def _zscore(values: np.ndarray) -> np.ndarray:
    finite = np.isfinite(values)
    if finite.sum() < 2:
        return np.full_like(values, np.nan, dtype=float)
    mu, sd = np.nanmean(values[finite]), np.nanstd(values[finite])
    if not np.isfinite(sd) or sd == 0:
        return np.zeros_like(values, dtype=float)
    out = (values - mu) / sd
    out[~finite] = np.nan
    return out


def plot_phenotype_heatmap(results, cfg: Config, registry: FigureRegistry) -> None:
    """Every dimension, per target, on a comparable scale."""
    table = results.by_target
    if table is None or table.empty:
        return
    plt = _mpl()
    cols, labels = [], []
    for key, label in _DIMENSIONS:
        col = f"mean_{key}"
        if col in table.columns and table[col].notna().any():
            cols.append(col)
            labels.append(label)
    if not cols:
        return
    data = table.set_index("target_gene")[cols]
    z = np.column_stack([_zscore(data[c].to_numpy(dtype=float)) for c in cols])
    fig, ax = plt.subplots(figsize=(max(5.5, 1.1 * len(cols) + 3), max(4.0, 0.3 * len(data))))
    masked = np.ma.masked_invalid(z)
    cmap = plt.cm.RdBu_r.copy()
    cmap.set_bad("lightgrey")
    lim = float(np.nanmax(np.abs(z))) if np.isfinite(z).any() else 1.0
    im = ax.imshow(masked, cmap=cmap, vmin=-lim, vmax=lim, aspect="auto")
    ax.set_xticks(range(len(labels)))
    ax.set_xticklabels(labels, rotation=45, ha="right", fontsize=7)
    ax.set_yticks(range(len(data)))
    ax.set_yticklabels(data.index, fontsize=6)
    cb = fig.colorbar(im, ax=ax, shrink=0.75)
    cb.set_label("z-score within dimension", fontsize=7)
    ax.set_title("Integrated perturbation phenotype")
    fig.tight_layout()
    registry.save(
        fig,
        "atlas_phenotype_heatmap",
        SECTION_ATLAS,
        "Multidimensional perturbation phenotype",
        "Each dimension is z-scored within itself so the columns are readable side by side; they are "
        "NOT combined into a single score, because they measure different things. Grey cells were not "
        "measured — not measured as zero.",
    )


def plot_dimension_coverage(results, cfg: Config, registry: FigureRegistry) -> None:
    """How complete each dimension is across the atlas."""
    table = results.by_cell_type
    dims = results.dimensions
    if table is None or table.empty or dims is None or dims.empty:
        return
    plt = _mpl()
    status_cols = [c for c in table.columns if c.endswith("_status")]
    if not status_cols:
        return
    rows = []
    for col in status_cols:
        counts = table[col].value_counts()
        rows.append({"dimension": col.replace("_status", ""), **counts.to_dict()})
    frame = pd.DataFrame(rows).fillna(0).set_index("dimension")
    order = [c for c in ("measured", "not testable", "stage disabled", "not reported by the stage") if c in frame.columns]
    frame = frame[order]
    fig, ax = plt.subplots(figsize=(8.0, max(3.0, 0.35 * len(frame))))
    bottom = np.zeros(len(frame))
    colors = {"measured": "tab:green", "not testable": "tab:orange", "stage disabled": "lightgrey",
              "not reported by the stage": "tab:red"}
    for col in order:
        ax.barh(range(len(frame)), frame[col], left=bottom, color=colors.get(col, "grey"), label=col)
        bottom += frame[col].to_numpy()
    ax.set_yticks(range(len(frame)))
    ax.set_yticklabels(frame.index, fontsize=7)
    ax.invert_yaxis()
    ax.set_xlabel("(target, cell type) rows")
    ax.set_title("What was measured, and what was not")
    ax.legend(fontsize=6, frameon=False, ncol=2)
    fig.tight_layout()
    registry.save(
        fig,
        "atlas_dimension_coverage",
        SECTION_ATLAS,
        "Atlas coverage and missingness",
        "Per dimension, how many atlas rows were actually measured versus not testable, disabled or "
        "not reported. 'Not testable' is a statement about the design, not a null result.",
    )


def plot_phenotype_scatter(results, cfg: Config, registry: FigureRegistry) -> None:
    """Transcriptional versus compositional, the two headline axes."""
    table = results.by_target
    if table is None or table.empty:
        return
    x_col = "mean_transcriptional_magnitude"
    y_col = "mean_clr_difference" if "mean_clr_difference" in table.columns else "compositional_magnitude"
    if x_col not in table.columns or y_col not in table.columns:
        return
    if not (table[x_col].notna().any() and table[y_col].notna().any()):
        return
    plt = _mpl()
    fig, ax = plt.subplots(figsize=(6.0, 5.4))
    ax.scatter(table[x_col], table[y_col], s=30, c="tab:blue")
    for row in table.itertuples():
        x, y = getattr(row, x_col, np.nan), getattr(row, y_col, np.nan)
        if np.isfinite(x) and np.isfinite(y):
            ax.annotate(str(row.target_gene), (x, y), fontsize=6)
    ax.axhline(0, lw=0.6, c="grey", ls="--")
    ax.set_xlabel("transcriptional magnitude")
    ax.set_ylabel("compositional change")
    ax.set_title("Transcriptional versus compositional phenotype")
    fig.tight_layout()
    registry.save(
        fig,
        "atlas_phenotype_scatter",
        SECTION_ATLAS,
        "Two headline phenotype axes",
        "Perturbations placed on the two axes that are most often conflated: changing what cells "
        "express, versus changing which cells exist.",
    )


def plot_target_clustering(results, cfg: Config, registry: FigureRegistry) -> None:
    """Cluster perturbations by their full phenotype profile."""
    table = results.features
    if table is None or table.empty:
        return
    numeric = table.select_dtypes(include=[np.number])
    numeric = numeric[[c for c in numeric.columns if not c.endswith("_is_missing")]]
    if numeric.shape[1] < 2:
        return
    profile = (
        pd.concat([table[["target_gene"]], numeric], axis=1)
        .groupby("target_gene", observed=True)
        .mean(numeric_only=True)
    )
    profile = profile.dropna(axis=1, how="all")
    if profile.shape[0] < 3 or profile.shape[1] < 2:
        return
    plt = _mpl()
    z = np.column_stack([_zscore(profile[c].to_numpy(dtype=float)) for c in profile.columns])
    z = np.nan_to_num(z, nan=0.0)
    try:
        from scipy.cluster.hierarchy import dendrogram, linkage

        link = linkage(z, method="average", metric="euclidean")
    except Exception:  # pragma: no cover
        return
    fig, ax = plt.subplots(figsize=(max(6.0, 0.3 * len(profile) + 3), 4.2))
    dendrogram(link, labels=[str(x) for x in profile.index], ax=ax, leaf_font_size=6)
    ax.set_ylabel("distance in phenotype space")
    ax.set_title("Perturbations clustered by their full phenotype profile")
    fig.tight_layout()
    registry.save(
        fig,
        "atlas_target_clustering",
        SECTION_ATLAS,
        "Phenotype clustering",
        "Perturbations grouped by their profile across every measured dimension, each z-scored "
        "within itself. Missing dimensions are treated as the dimension mean for clustering only; "
        "the tables keep them as NaN.",
    )


def make_all(results, cfg: Config, registry: FigureRegistry) -> None:
    plot_phenotype_heatmap(results, cfg, registry)
    plot_dimension_coverage(results, cfg, registry)
    plot_phenotype_scatter(results, cfg, registry)
    plot_target_clustering(results, cfg, registry)
