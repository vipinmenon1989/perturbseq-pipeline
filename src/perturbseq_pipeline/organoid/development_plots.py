"""Figures for the trajectory and regulatory-program stages.

Pseudotime is plotted as a distribution along an ordering, never as a position
on a UMAP: reading developmental order off embedding geometry is exactly the
inference these figures must not invite.
"""

from __future__ import annotations

import logging

import numpy as np
import pandas as pd

from ..config import Config
from ..plots import FigureRegistry

logger = logging.getLogger(__name__)

SECTION_DEVELOPMENT = "development"


def _mpl():
    import matplotlib

    matplotlib.use("Agg", force=False)
    import matplotlib.pyplot as plt

    return plt


def plot_pseudotime_distributions(stage, cfg: Config, registry: FigureRegistry) -> None:
    traj = stage.trajectory
    if traj is None or traj.shifts.empty or traj.occupancy.empty:
        return
    plt = _mpl()
    occ = traj.occupancy
    trajectories = sorted(occ["trajectory"].unique())
    fig, axes = plt.subplots(1, len(trajectories), figsize=(5.6 * len(trajectories), 4.2), squeeze=False)
    for ax, name in zip(axes[0], trajectories):
        sub = occ[occ["trajectory"] == name]
        piv = sub.pivot_table(index="target_gene", columns="pseudotime_bin", values="fraction")
        # Control row first so the comparison is visible.
        order = [i for i in piv.index if "non-targeting" in str(i)] + [
            i for i in piv.index if "non-targeting" not in str(i)
        ]
        piv = piv.loc[order]
        im = ax.imshow(piv.to_numpy(dtype=float), aspect="auto", cmap="magma")
        ax.set_xlabel("pseudotime bin (early → late)")
        ax.set_yticks(range(len(piv)))
        ax.set_yticklabels(piv.index, fontsize=6)
        ax.set_title(f"{name}", fontsize=9)
        fig.colorbar(im, ax=ax, shrink=0.75, label="fraction of the target's cells")
    fig.tight_layout()
    registry.save(
        fig,
        "trajectory_occupancy",
        SECTION_DEVELOPMENT,
        "Pseudotime occupancy per perturbation",
        "Where each perturbation's cells sit along the developmental ordering, as a fraction of that "
        "perturbation's cells per bin. Bins are defined once per trajectory so every row is comparable. "
        "Trajectories are shown separately because pseudotime fitted on one is not on the scale of another.",
    )


def plot_pseudotime_shifts(stage, cfg: Config, registry: FigureRegistry) -> None:
    traj = stage.trajectory
    if traj is None or traj.shifts.empty:
        return
    plt = _mpl()
    data = traj.shifts.nsmallest(min(cfg.trajectory.top_n_report * 2, len(traj.shifts)), "pvalue_cell_level")
    has_units = "median_shift_per_unit" in data.columns and data["median_shift_per_unit"].notna().any()
    fig, ax = plt.subplots(figsize=(7.5, max(3.0, 0.3 * len(data))))
    y = np.arange(len(data))
    if has_units:
        ax.errorbar(
            data["median_shift_per_unit"],
            y,
            xerr=[
                (data["median_shift_per_unit"] - data["ci_low"]).abs().fillna(0),
                (data["ci_high"] - data["median_shift_per_unit"]).abs().fillna(0),
            ],
            fmt="none",
            ecolor="grey",
            elinewidth=1,
            capsize=2,
        )
        ax.scatter(data["median_shift_per_unit"], y, s=24, c="tab:blue", zorder=3, label="per unit (95% CI)")
    ax.scatter(data["median_shift"], y, s=18, c="tab:orange", marker="|", zorder=3, label="cell level")
    ax.axvline(0, lw=0.7, c="k")
    ax.set_yticks(y)
    ax.set_yticklabels(data["target_gene"].astype(str) + " / " + data["trajectory"].astype(str), fontsize=6)
    ax.invert_yaxis()
    ax.set_xlabel("shift in median pseudotime vs control")
    ax.set_title("Perturbation-associated developmental shifts")
    ax.legend(fontsize=6, frameon=False)
    fig.tight_layout()
    registry.save(
        fig,
        "trajectory_shifts",
        SECTION_DEVELOPMENT,
        "Developmental shifts",
        "Change in median pseudotime relative to control. Where experimental units exist, the "
        "replicate-aware estimate is shown with its interval beside the cell-level point; a positive "
        "shift means cells sit later along the ordering, not that development was accelerated.",
    )


def plot_maturation_programs(stage, cfg: Config, registry: FigureRegistry) -> None:
    traj = stage.trajectory
    if traj is None or traj.maturation_programs.empty:
        return
    plt = _mpl()
    data = traj.maturation_programs
    trajectories = sorted(data["trajectory"].unique())
    fig, axes = plt.subplots(1, len(trajectories), figsize=(5.2 * len(trajectories), 4.0), squeeze=False)
    for ax, name in zip(axes[0], trajectories):
        sub = data[data["trajectory"] == name].nsmallest(20, "pvalue")
        colors = ["tab:red" if r > 0 else "tab:blue" for r in sub["spearman_rho"]]
        ax.barh(range(len(sub)), sub["spearman_rho"], color=colors)
        ax.set_yticks(range(len(sub)))
        ax.set_yticklabels(sub["gene"], fontsize=6)
        ax.invert_yaxis()
        ax.axvline(0, lw=0.7, c="k")
        ax.set_xlabel("Spearman rho with pseudotime")
        ax.set_title(name, fontsize=9)
    fig.tight_layout()
    registry.save(
        fig,
        "trajectory_maturation",
        SECTION_DEVELOPMENT,
        "Maturation-associated expression",
        "Genes most strongly ordered along pseudotime in the reference (control) population, so the "
        "programme describes normal development rather than the perturbation responses under test.",
    )


def plot_program_activity(stage, cfg: Config, registry: FigureRegistry) -> None:
    reg = stage.regulatory
    if reg is None or reg.activity.empty:
        return
    plt = _mpl()
    piv = reg.activity.pivot_table(index="target_gene", columns="program", values="activity_difference")
    fig, ax = plt.subplots(figsize=(max(6.5, 0.4 * piv.shape[1] + 4), max(3.5, 0.3 * len(piv))))
    lim = float(np.nanmax(np.abs(piv.to_numpy()))) if np.isfinite(piv.to_numpy()).any() else 1.0
    im = ax.imshow(piv.to_numpy(dtype=float), cmap="RdBu_r", vmin=-lim, vmax=lim, aspect="auto")
    ax.set_xticks(range(piv.shape[1]))
    ax.set_xticklabels(piv.columns, rotation=90, fontsize=6)
    ax.set_yticks(range(len(piv)))
    ax.set_yticklabels(piv.index, fontsize=6)
    cb = fig.colorbar(im, ax=ax, shrink=0.75)
    cb.set_label("program activity change vs control", fontsize=7)
    ax.set_title("Regulatory program response per identity")
    fig.tight_layout()
    registry.save(
        fig,
        "regulatory_program_activity",
        SECTION_DEVELOPMENT,
        "Regulatory program response",
        "Change in each co-regulated program's mean expression after perturbation. Programs are named "
        "by the identity they were defined in, so a column belongs to one cellular context.",
    )


def plot_program_conservation(stage, cfg: Config, registry: FigureRegistry) -> None:
    reg = stage.regulatory
    if reg is None or reg.conservation.empty:
        return
    plt = _mpl()
    data = reg.conservation
    fig, ax = plt.subplots(figsize=(7.0, max(3.0, 0.25 * len(data))))
    colors = ["tab:green" if c.startswith("conserved") else "tab:orange" for c in data["classification"]]
    ax.barh(range(len(data)), data["jaccard"], color=colors)
    ax.axvline(cfg.regulatory.conserved_jaccard, ls="--", lw=0.8, c="k")
    ax.set_yticks(range(len(data)))
    ax.set_yticklabels(data["program"], fontsize=6)
    ax.invert_yaxis()
    ax.set_xlabel("best Jaccard overlap with a program in another identity")
    ax.set_title("Conserved versus identity-specific programs")
    fig.tight_layout()
    registry.save(
        fig,
        "regulatory_conservation",
        SECTION_DEVELOPMENT,
        "Program conservation across identities",
        "How strongly each program recurs in another cellular identity. Green: conserved above the "
        "configured threshold; orange: specific to the identity it was defined in.",
    )


def make_all(stage, cfg: Config, registry: FigureRegistry) -> None:
    plot_pseudotime_distributions(stage, cfg, registry)
    plot_pseudotime_shifts(stage, cfg, registry)
    plot_maturation_programs(stage, cfg, registry)
    plot_program_activity(stage, cfg, registry)
    plot_program_conservation(stage, cfg, registry)
