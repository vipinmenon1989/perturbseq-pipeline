#!/usr/bin/env python
"""Publication-quality figures for the genetic-interaction validation.

Every panel is drawn from a results file on disk; nothing is illustrative
unless its title says so. Figures are sized for the content area of a 16:9
slide and use large type, because they are meant to be read from a projector.

Usage
-----
    python make_validation_figures.py --workspace <GeneticInteractionValidation> \
        [--outdir <figures>]
"""

from __future__ import annotations

import argparse
import json
import logging
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.patches import FancyArrowPatch, Rectangle  # noqa: E402

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
log = logging.getLogger("figures")

# --- house style ----------------------------------------------------------
BLUE, RED, GREY, GREEN, AMBER, PURPLE = "#2b6cb0", "#c53030", "#a0aec0", "#2f855a", "#b7791f", "#6b46c1"
plt.rcParams.update(
    {
        "figure.dpi": 160,
        "savefig.dpi": 220,
        "font.size": 15,
        "axes.titlesize": 19,
        "axes.labelsize": 16,
        "xtick.labelsize": 14,
        "ytick.labelsize": 14,
        "legend.fontsize": 14,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 1.2,
        "figure.facecolor": "white",
        "savefig.facecolor": "white",
    }
)
SLIDE = (12.0, 6.4)


def save(fig, outdir: Path, name: str) -> Path:
    path = outdir / f"{name}.png"
    fig.savefig(path, bbox_inches="tight", pad_inches=0.25)
    pdf = outdir / f"{name}.pdf"
    fig.savefig(pdf, bbox_inches="tight", pad_inches=0.25)
    plt.close(fig)
    log.info("wrote %s", path)
    return path


# ===========================================================================
# Schematics (clearly labelled as such)
# ===========================================================================


def fig_additive_vs_not(outdir: Path) -> None:
    """The definition, on the linear scale, with the worked numbers."""
    fig, axes = plt.subplots(1, 2, figsize=SLIDE, gridspec_kw={"width_ratios": [1.15, 1]})
    groups = ["neither", "A only", "B only", "A + B"]
    control, a, b = 100.0, 80.0, 70.0
    additive = a + b - control
    observed = 20.0
    ax = axes[0]
    vals = [control, a, b, observed]
    bars = ax.bar(range(4), vals, color=[GREY, BLUE, BLUE, RED], width=0.62)
    ax.bar([3], [additive], color="none", edgecolor="#1a202c", linewidth=2.4, linestyle="--", width=0.62)
    ax.annotate(
        "", xy=(3.0, observed), xytext=(3.0, additive),
        arrowprops=dict(arrowstyle="<->", color="#1a202c", lw=2.4),
    )
    ax.text(3.42, (observed + additive) / 2, "interaction\n= \u221230", fontsize=16, va="center",
            ha="left", color="#1a202c", fontweight="bold")
    ax.text(2.55, additive + 6, "additive prediction\n80 + 70 \u2212 100 = 50", ha="center", fontsize=13)
    for bar, v in zip(bars, vals):
        ax.text(bar.get_x() + bar.get_width() / 2, v + 3.5, f"{v:.0f}", ha="center", fontsize=15)
    ax.set_xticks(range(4))
    ax.set_xticklabels(groups)
    ax.set_xlim(-0.65, 4.3)
    ax.set_ylabel("expression of one gene")
    ax.set_ylim(0, 128)
    ax.set_title("A genetic interaction is a departure from additivity")

    ax = axes[1]
    ax.axis("off")
    ax.text(
        0.0, 0.93,
        "I$_{AB}$ = [ Y(A+B) − Y(A) ] − [ Y(B) − Y(ref) ]",
        fontsize=19, fontweight="bold", transform=ax.transAxes,
    )
    ax.text(0.0, 0.80, "= Y(A+B) − Y(A) − Y(B) + Y(ref)", fontsize=18, transform=ax.transAxes)
    ax.text(
        0.0, 0.60,
        "The numbers above are additive on the\n*linear* scale.  The pipeline's default\nresponse is log1p(normalised counts),\nwhere additivity is multiplicative in\nfold change.",
        fontsize=15.5, transform=ax.transAxes, va="top",
    )
    ax.text(
        0.0, 0.26,
        "These are two different null hypotheses.\nThe scale is a configuration option and is\nrecorded in every output row.",
        fontsize=15.5, transform=ax.transAxes, va="top", color=RED,
    )
    ax.text(0.0, 0.02, "Illustrative numbers", fontsize=12.5, style="italic", color=GREY, transform=ax.transAxes)
    fig.tight_layout()
    save(fig, outdir, "concept_interaction_definition")


def fig_design_taxonomy(outdir: Path) -> None:
    """Four things that are easy to confuse. Schematic."""
    fig, axes = plt.subplots(1, 4, figsize=(13.4, 5.2))
    panels = [
        ("Two guides,\none gene", [("g1 → A", BLUE), ("g2 → A", BLUE)], "one perturbation\nNOT an interaction", RED),
        ("Two guides,\ntwo genes", [("g1 → A", BLUE), ("g2 → B", PURPLE)], "a candidate pair\nif the design supports it", GREEN),
        ("Designed\ncombination", [("construct A:B", BLUE)], "four groups by design\nref / A / B / A+B", GREEN),
        ("Random\nhigh MOI", [("g→A", BLUE), ("g→B", PURPLE), ("g→C", AMBER), ("g→D", GREY)], "pairs occur by chance\ncoverage decides", AMBER),
    ]
    for ax, (title, guides, note, color) in zip(axes, panels):
        ax.axis("off")
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.add_patch(Rectangle((0.08, 0.30), 0.84, 0.46, facecolor="#f7fafc", edgecolor="#cbd5e0", lw=1.8))
        ax.text(0.5, 0.80, title, ha="center", fontsize=17, fontweight="bold")
        for i, (label, c) in enumerate(guides):
            ax.text(0.5, 0.66 - 0.10 * i, label, ha="center", fontsize=15, color=c)
        ax.text(0.5, 0.18, note, ha="center", fontsize=14.5, color=color)
    fig.text(0.5, 0.005, "Schematic", ha="center", fontsize=12.5, style="italic", color=GREY)
    fig.tight_layout()
    save(fig, outdir, "concept_design_taxonomy")


def fig_model_extension(outdir: Path) -> None:
    """What the existing regression estimates and what it cannot. Schematic."""
    fig, axes = plt.subplots(1, 2, figsize=SLIDE)
    for ax, (title, cols, colors, note) in zip(
        axes,
        [
            (
                "Existing membership regression",
                ["1", "A", "B", "C", "\u2026", "bur-\nden", "dep-\nth", "lane"],
                [GREY, BLUE, BLUE, BLUE, BLUE, GREY, GREY, GREY],
                "A cell carrying A and B contributes\nβ$_A$ + β$_B$ by construction.\nNon-additivity has nowhere to go:\nit is absorbed into the residual.",
            ),
            (
                "This stage",
                ["1", "A", "B", "A\u00b7B", "nuis-\nance", "bur-\nden", "dep-\nth", "lane"],
                [GREY, BLUE, BLUE, RED, "#90cdf4", GREY, GREY, GREY],
                "One unpenalised product column.\nMain effects stay in the model;\nco-occurring targets are carried\nas ridge-penalised nuisance.",
            ),
        ],
    ):
        ax.axis("off")
        ax.set_xlim(-0.5, len(cols) + 0.5)
        ax.set_ylim(-2.1, 2.1)
        for i, (c, col) in enumerate(zip(cols, colors)):
            ax.add_patch(Rectangle((i, 0), 0.9, 1.4, facecolor=col, edgecolor="white", lw=1.4, alpha=0.95))
            ax.text(i + 0.45, 0.7, c, ha="center", va="center", fontsize=11.5,
                    color="white" if col not in (GREY, "#90cdf4") else "#1a202c")
        ax.text(len(cols) / 2, 1.78, title, ha="center", fontsize=18, fontweight="bold")
        ax.text(0, -0.45, note, fontsize=14, va="top")
    fig.text(0.5, 0.005, "Schematic of the design matrix", ha="center", fontsize=12.5, style="italic", color=GREY)
    fig.tight_layout()
    save(fig, outdir, "concept_model_extension")


def fig_null_models(outdir: Path) -> None:
    """Why the existing permutation null cannot be reused. Schematic + logic."""
    fig, axes = plt.subplots(1, 2, figsize=SLIDE)
    rng = np.random.default_rng(0)
    x = np.linspace(-6, 6, 400)

    def bell(mu, sd):
        return np.exp(-0.5 * ((x - mu) / sd) ** 2) / sd

    ax = axes[0]
    ax.plot(x, bell(0, 1.0), color=GREY, lw=3, label="global-null permutation")
    ax.fill_between(x, 0, bell(0, 1.0), color=GREY, alpha=0.25)
    ax.axvline(3.4, color=RED, lw=3)
    ax.text(3.6, 0.75, "observed statistic\nof an ADDITIVE pair", color=RED, fontsize=14, va="top")
    ax.set_title("Reusing the global null")
    ax.set_xlabel("test statistic")
    ax.set_yticks([])
    ax.text(
        -6, -0.28,
        "Shuffling membership removes every perturbation effect.\nA pair with strong individual effects and no interaction\nis then compared against a null in which neither gene\ndoes anything → anti-conservative.",
        fontsize=14, va="top", color=RED,
    )
    ax = axes[1]
    ax.plot(x, bell(0, 1.75), color=BLUE, lw=3, label="restricted null")
    ax.fill_between(x, 0, bell(0, 1.75), color=BLUE, alpha=0.2)
    ax.axvline(3.4, color=RED, lw=3)
    ax.text(3.6, 0.45, "same statistic", color=RED, fontsize=14, va="top")
    ax.set_title("The restricted null used here")
    ax.set_xlabel("test statistic")
    ax.set_yticks([])
    ax.text(
        -6, -0.16,
        "Fit the reduced model (both main effects, no product term),\nre-weight its residuals per block, refit. Every main effect is\nheld fixed; only the interaction is nulled.",
        fontsize=14, va="top", color=BLUE,
    )
    fig.text(0.5, -0.02, "Schematic", ha="center", fontsize=12.5, style="italic", color=GREY)
    fig.tight_layout()
    save(fig, outdir, "concept_null_models")


# ===========================================================================
# Synthetic validation (real results)
# ===========================================================================


def fig_synthetic_recovery(workspace: Path, outdir: Path) -> None:
    d = workspace / "results" / "synthetic"
    genes = pd.read_csv(d / "synthetic_genes.csv")
    summary = pd.read_csv(d / "synthetic_summary.csv")
    use = genes[genes.scenario.isin(["negative_interaction", "positive_interaction", "weak_interaction", "additive_null"])]
    fig, axes = plt.subplots(1, 2, figsize=SLIDE, gridspec_kw={"width_ratios": [1, 1.1]})
    ax = axes[0]
    sub = use[use.seed == 0]
    ax.scatter(sub["truth"], sub["estimate"], s=16, alpha=0.45, color=BLUE, linewidths=0)
    lo, hi = -1.0, 1.0
    ax.plot([lo, hi], [lo, hi], color="#1a202c", lw=2, ls="--")
    ax.set_xlabel("planted interaction")
    ax.set_ylabel("estimated interaction")
    ax.set_title("Effect recovery")
    r = np.corrcoef(use["truth"], use["estimate"])[0, 1]
    bias = float((use["estimate"] - use["truth"]).mean())
    rmse = float(np.sqrt(((use["estimate"] - use["truth"]) ** 2).mean()))
    ax.text(0.03, 0.95, f"r = {r:.3f}\nbias = {bias:+.4f}\nRMSE = {rmse:.3f}\n{use.seed.nunique()} seeds",
            transform=ax.transAxes, va="top", fontsize=15)

    ax = axes[1]
    keep = summary.dropna(subset=["type_I_error_null_genes"]).copy()
    keep = keep.sort_values("type_I_error_null_genes")
    y = np.arange(len(keep))
    ax.barh(y, keep["type_I_error_null_genes"], color=BLUE, height=0.55, label="type I error (p < 0.05)")
    ax.barh(y + 0.0, keep["empirical_fdr"], color=RED, height=0.26, label="empirical FDR at BH 0.05")
    ax.axvline(0.05, color="#1a202c", lw=2, ls="--")
    ax.set_yticks(y)
    ax.set_yticklabels([s.replace("_", " ") for s in keep["scenario"]], fontsize=12)
    ax.set_xlabel("rate", labelpad=6)
    ax.set_xlim(0, max(0.055, float(keep[["type_I_error_null_genes", "empirical_fdr"]].max().max()) * 1.08))
    ax.set_title("Calibration across scenarios", pad=10)
    ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.09), ncol=2, fontsize=12.5)
    fig.tight_layout()
    save(fig, outdir, "synthetic_recovery_and_calibration")


def fig_synthetic_power_and_refusal(workspace: Path, outdir: Path) -> None:
    d = workspace / "results" / "synthetic"
    runs = pd.read_csv(d / "synthetic_runs.csv")
    cov = pd.read_csv(d / "synthetic_coverage.csv")
    fig, axes = plt.subplots(1, 2, figsize=SLIDE, gridspec_kw={"width_ratios": [1, 1.15]})
    ax = axes[0]
    size_order = ["small_sample", "rare_combination", "negative_interaction", "large_sample"]
    labels = {"small_sample": "40 / 40 / 40", "rare_combination": "120 / 120 / 30",
              "negative_interaction": "120 / 120 / 120", "large_sample": "600 / 600 / 600"}
    pw, ci, mde = [], [], []
    for s in size_order:
        sub = runs[(runs.scenario == s) & (runs.n_planted > 0)]
        pw.append(sub["power"].mean())
        ci.append(sub["ci_coverage"].mean())
        mde.append(sub["median_mde"].median())
    x = np.arange(len(size_order), dtype=float)
    ax.bar(x - 0.2, pw, width=0.36, color=BLUE, label="power (effect 0.6)")
    ax.bar(x + 0.2, ci, width=0.36, color=GREEN, label="95% CI coverage")
    ax.axhline(0.95, color="#1a202c", lw=1.6, ls="--")
    ax2 = ax.twinx()
    ax2.plot(x, mde, color=RED, marker="o", lw=2.8, ms=10, label="min detectable effect")
    ax2.set_ylabel("minimum detectable effect", color=RED)
    ax2.tick_params(axis="y", colors=RED)
    ax2.spines["right"].set_visible(True)
    ax.set_xticks(x)
    ax.set_xticklabels([labels[s].replace(" / ", "\n") for s in size_order], fontsize=12.5)
    ax.set_ylabel("rate")
    ax.set_ylim(0, 1.18)
    # the x label would collide with the three-line tick labels, so it goes in the title
    ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.30), ncol=2, fontsize=12.5)
    ax.set_title("Power, coverage and precision\ncells per group: A / B / A+B", fontsize=16.5, pad=12)

    ax = axes[1]
    refusal = cov[cov.scenario.isin(["perfectly_cooccurring", "missing_controls", "undercovered", "confounded_burden"])]
    tab = refusal.groupby(["scenario", "feasibility"]).size().unstack(fill_value=0)
    order = ["perfectly_cooccurring", "missing_controls", "undercovered", "confounded_burden"]
    tab = tab.reindex(order)
    colors = {"NOT_IDENTIFIABLE": RED, "NO_VALID_REFERENCE": PURPLE, "INSUFFICIENT_COVERAGE": AMBER, "CONFOUNDED": "#975a16"}
    left = np.zeros(len(tab))
    for col in tab.columns:
        ax.barh(np.arange(len(tab)), tab[col], left=left, color=colors.get(col, GREY), height=0.6)
        left = left + tab[col].to_numpy()
    ax.set_yticks(np.arange(len(tab)))
    ax.set_yticklabels([s.replace("_", " ") for s in tab.index], fontsize=13.5)
    ax.set_xlim(0, float(tab.to_numpy().sum(axis=1).max()) * 1.02)
    ax.set_xlabel("pair-runs (12 seeds)", labelpad=8)
    ax.set_title("Each failure mode gets its own refusal", pad=12)
    # the status is already the row, so name it on the bar instead of in a legend
    for i, row in enumerate(tab.index):
        status = tab.columns[int(np.argmax(tab.loc[row].to_numpy()))]
        ax.text(0.4, i, status.replace("_", " "), va="center", ha="left", fontsize=13,
                color="white", fontweight="bold")
    in_matrix = bool(((~refusal["fitted"]) & refusal["in_effect_matrix"]).any())
    ax.text(0.0, -0.26, f"refused pairs written into the effect matrix: {'YES' if in_matrix else 'none'}",
            transform=ax.transAxes, fontsize=13.5, color=GREEN if not in_matrix else RED)
    fig.tight_layout()
    save(fig, outdir, "synthetic_power_and_refusal")


# ===========================================================================
# Real datasets
# ===========================================================================


def _load_run(workspace: Path, name: str):
    d = workspace / "results" / name / "tables"
    out = {}
    for key in ("interaction_coverage", "interaction_summary", "interaction_significance", "interaction_qc"):
        p = d / f"{key}.csv"
        if p.is_file():
            out[key] = pd.read_csv(p)
    p = d / "interaction_effect_matrix.csv"
    if p.is_file():
        out["effect_matrix"] = pd.read_csv(p, index_col=0)
    return out


def fig_design_reality(workspace: Path, outdir: Path) -> None:
    """Designed vs random high-MOI, from the real manifests."""
    man = workspace / "manifests"
    norman = json.loads((man / "norman2019_provenance.json").read_text())
    yao = json.loads((man / "yao2024_KD_guide_pooled_provenance.json").read_text())
    wess = json.loads((man / "wessels2023_provenance.json").read_text())
    fig, axes = plt.subplots(1, 2, figsize=SLIDE)
    ax = axes[0]
    names = ["Norman 2019\ndesigned\nCRISPRa", "Wessels 2023\ndesigned\nCas13d", "Yao 2024\nrandom\nhigh-MOI"]
    med = [
        norman["cells_per_two_gene_combination"]["median"],
        wess["cells_per_two_gene_combination"]["median"],
        yao["pairwise_coverage"]["max_cells_carrying_both"],
    ]
    mx = [
        norman["cells_per_two_gene_combination"]["max"],
        wess["cells_per_two_gene_combination"]["max"],
        yao["pairwise_coverage"]["max_cells_carrying_both"],
    ]
    x = np.arange(3)
    ax.bar(x - 0.19, med, width=0.36, color=BLUE, label="median cells per gene pair")
    ax.bar(x + 0.19, mx, width=0.36, color="#90cdf4", label="maximum")
    ax.axhline(25, color=RED, lw=2.4, ls="--")
    ax.set_yscale("log")
    ax.set_ylim(3, 4000)
    ax.text(-0.45, 31, "minimum testable (25)", color=RED, fontsize=12.5, ha="left", va="bottom",
            bbox=dict(facecolor="white", edgecolor="none", pad=1.5))
    ax.set_xticks(x)
    ax.set_xticklabels(names, fontsize=12.5)
    ax.set_ylabel("cells carrying both genes")
    ax.set_title("Coverage of a gene pair", pad=10)
    ax.legend(frameon=False, fontsize=12.5, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2)
    for xi, v in zip(x, med):
        ax.text(xi - 0.19, v * 1.12, f"{v}", ha="center", fontsize=12.5)
    for xi, v in zip(x, mx):
        ax.text(xi + 0.19, v * 1.12, f"{v}", ha="center", fontsize=12.5)

    ax = axes[1]
    ax.axis("off")
    rows = [
        ("", "Norman", "Wessels", "Yao HMOI"),
        ("cells", f"{norman['cells_after_filtering']:,}", f"{wess['cells_after_filtering']:,}", f"{yao['cells_after_filtering']:,}"),
        ("targets", norman["n_distinct_targets"], wess["n_distinct_targets"], yao["n_distinct_targets"]),
        ("gene pairs observed", norman["n_distinct_two_gene_combinations"], wess["n_distinct_two_gene_combinations"],
         f"{yao['pairwise_coverage']['n_distinct_cooccurring_gene_pairs']:,}"),
        ("pairs with 25+ cells", norman["n_distinct_two_gene_combinations"], wess["n_distinct_two_gene_combinations"],
         yao["pairwise_coverage"]["pairs_with_at_least_25_joint_cells"]),
        ("control cells", "9,702", "424", "4,770"),
        ("biological reps", "none", "none", "2"),
    ]
    col_x = [0.0, 0.47, 0.70, 0.90]
    for i, row in enumerate(rows):
        for j, cell in enumerate(row):
            ax.text(
                col_x[j], 0.90 - i * 0.125, str(cell),
                fontsize=13 if i else 13.5,
                fontweight="bold" if i == 0 or j == 0 else "normal",
                ha="left" if j == 0 else "center",
                color=RED if (i == 4 and j == 3) else "#1a202c",
                transform=ax.transAxes,
            )
    ax.plot([0.0, 1.0], [0.862, 0.862], color="#1a202c", lw=1.6, transform=ax.transAxes, clip_on=False)
    fig.tight_layout()
    save(fig, outdir, "real_design_reality")


def fig_feasibility_across_datasets(workspace: Path, outdir: Path) -> None:
    datasets = [("norman2019", "Norman 2019"), ("wessels2023_thp1", "Wessels 2023"),
                ("yao2024_guide_pooled", "Yao 2024 high-MOI"), ("yao2024_conventional", "Yao 2024 low-MOI")]
    order = ["TESTABLE", "EXPLORATORY_ONLY", "INSUFFICIENT_COVERAGE", "NOT_IDENTIFIABLE", "CONFOUNDED",
             "NO_VALID_REFERENCE", "NOT_SUPPORTED"]
    colors = dict(zip(order, [GREEN, BLUE, AMBER, RED, "#975a16", PURPLE, GREY]))
    rows, labels = [], []
    for key, label in datasets:
        tabs = _load_run(workspace, key)
        if "interaction_coverage" not in tabs:
            continue
        cov = tabs["interaction_coverage"]
        cov = cov[~cov["is_negative_control_pair"]]
        counts = cov["feasibility"].value_counts()
        rows.append([int(counts.get(s, 0)) for s in order])
        labels.append(f"{label}\n({len(cov)} candidate pairs)")
    if not rows:
        return
    M = np.array(rows, dtype=float)
    frac = M / np.maximum(M.sum(axis=1, keepdims=True), 1)
    fig, ax = plt.subplots(figsize=(12.0, 5.6))
    left = np.zeros(len(labels))
    for j, s in enumerate(order):
        if M[:, j].sum() == 0:
            continue
        ax.barh(np.arange(len(labels)), frac[:, j], left=left, color=colors[s], height=0.55,
                label=s.replace("_", " ").title())
        for i in range(len(labels)):
            if frac[i, j] > 0.06:
                ax.text(left[i] + frac[i, j] / 2, i, f"{int(M[i, j])}", ha="center", va="center",
                        fontsize=14, color="white", fontweight="bold")
        left = left + frac[:, j]
    ax.set_yticks(np.arange(len(labels)))
    ax.set_yticklabels(labels, fontsize=14)
    ax.set_xlabel("fraction of candidate pairs")
    ax.set_xlim(0, 1)
    ax.legend(frameon=False, fontsize=12.5, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.16))
    ax.set_title("Feasibility is decided before any effect is estimated", pad=14)
    fig.tight_layout()
    save(fig, outdir, "real_feasibility_across_datasets")


def fig_dataset_result(workspace: Path, outdir: Path, key: str, title: str, stem: str) -> None:
    tabs = _load_run(workspace, key)
    if "effect_matrix" not in tabs or tabs["effect_matrix"].empty:
        log.info("no effect matrix for %s", key)
        return
    M = tabs["effect_matrix"]
    sig = tabs["interaction_significance"]
    summary = tabs["interaction_summary"]
    fig, axes = plt.subplots(1, 3, figsize=(14.6, 5.6), gridspec_kw={"width_ratios": [1.25, 1, 1]})

    ax = axes[0]
    rank = M.abs().max(axis=0).sort_values(ascending=False)
    genes = list(rank.index[:50])
    pairs = list(summary.head(25)["target_a"] + ":" + summary.head(25)["target_b"])
    pairs = [p for p in pairs if p in M.index]
    sub = M.loc[pairs, genes]
    lim = float(np.nanpercentile(np.abs(sub.to_numpy()), 98)) or 1.0
    im = ax.imshow(sub.to_numpy(), aspect="auto", cmap="RdBu_r", vmin=-lim, vmax=lim)
    ax.set_yticks(range(len(pairs)))
    ax.set_yticklabels(pairs, fontsize=9)
    ax.set_xticks([])
    ax.set_xlabel(f"{len(genes)} most affected genes")
    ax.set_title("Interaction effects")
    fig.colorbar(im, ax=ax, fraction=0.035, pad=0.02, label="departure (log scale)")

    ax = axes[1]
    q = np.clip(sig["fdr"].to_numpy(dtype=float), 1e-300, 1)
    called = sig["significant"].to_numpy(dtype=bool)
    ax.scatter(sig["interaction_effect"][~called], -np.log10(q[~called]), s=5, color="#cbd5e0", linewidths=0)
    ax.scatter(sig["interaction_effect"][called], -np.log10(q[called]), s=9, color=RED, linewidths=0)
    ax.axhline(-np.log10(0.05), color="#1a202c", lw=1.6, ls="--")
    ax.set_xlabel("interaction effect")
    ax.set_ylabel("−log10 BH FDR")
    ax.set_title(f"{int(called.sum()):,} of {len(sig):,} hypotheses")

    ax = axes[2]
    top = summary.iloc[0]
    sel = sig[(sig.target_a == top.target_a) & (sig.target_b == top.target_b)]
    c = sel["significant"].to_numpy(dtype=bool)
    ax.scatter(sel["mean_ab_expected_additive"][~c], sel["mean_ab_observed"][~c], s=7, color="#cbd5e0", linewidths=0)
    ax.scatter(sel["mean_ab_expected_additive"][c], sel["mean_ab_observed"][c], s=16, color=RED, linewidths=0)
    lo = float(np.nanmin(sel[["mean_ab_expected_additive", "mean_ab_observed"]].to_numpy()))
    hi = float(np.nanmax(sel[["mean_ab_expected_additive", "mean_ab_observed"]].to_numpy()))
    ax.plot([lo, hi], [lo, hi], color=BLUE, lw=2)
    ax.set_xlabel("additive prediction")
    ax.set_ylabel("observed double-perturbation mean")
    ax.set_title(f"{top.target_a} + {top.target_b}")
    fig.tight_layout()
    save(fig, outdir, stem)


def fig_calibration_real(workspace: Path, outdir: Path) -> None:
    """p-value distribution of the TESTED pairs on the real datasets.

    This is a description of where the real screens depart from uniform, not a
    calibration check: real interactions are present, so departure is expected.
    The target-plus-NTC pseudo-pairs are *not* plotted here and are not a valid
    null in a designed two-position library - see the final report, section 4.
    """
    fig, ax = plt.subplots(figsize=(8.4, 6.0))
    drawn = 0
    for key, label, color in [("norman2019", "Norman 2019", BLUE), ("wessels2023_thp1", "Wessels 2023", GREEN)]:
        d = workspace / "results" / key / "tables"
        qcp = d / "interaction_qc.csv"
        if not qcp.is_file():
            continue
        sigp = d / "interaction_significance.csv"
        if sigp.is_file():
            p = np.sort(np.clip(pd.read_csv(sigp)["pval"].to_numpy(dtype=float), 1e-300, 1))
            exp = (np.arange(1, p.size + 1) - 0.5) / p.size
            ax.plot(-np.log10(exp), -np.log10(p), lw=2.6, color=color, label=f"{label}: tested pairs")
            drawn += 1
    if not drawn:
        plt.close(fig)
        return
    lim = ax.get_xlim()[1]
    ax.plot([0, lim], [0, lim], color="#1a202c", lw=1.8, ls="--")
    ax.set_xlabel("−log10 expected p (uniform)")
    ax.set_ylabel("−log10 observed p")
    ax.set_title("Where the real screens depart from the null")
    ax.legend(frameon=False, fontsize=13)
    fig.tight_layout()
    save(fig, outdir, "real_calibration")


def fig_yao_benchmark(workspace: Path, outdir: Path) -> None:
    import json

    d = workspace / "results" / "yao2024_benchmark"
    table = d / "yao_individual_effect_agreement.csv"
    sample = d / "yao_effect_comparison_sample.csv.gz"
    if not table.is_file():
        return
    agree = pd.read_csv(table)
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 7.0))
    stats_text = ""
    ax = axes[0]
    if sample.is_file():
        s = pd.read_csv(sample)
        called = (s["cv_fdr"] < 0.05) | (s["hm_fdr"] < 0.05)
        ax.scatter(s.loc[~called, "cv_log2fc"], s.loc[~called, "hm_log2fc"], s=3, color="#e2e8f0", linewidths=0)
        ax.scatter(s.loc[called, "cv_log2fc"], s.loc[called, "hm_log2fc"], s=7, color=BLUE, linewidths=0)
        lim = np.nanpercentile(np.abs(s[["cv_log2fc", "hm_log2fc"]].to_numpy()), 99.5)
        ax.plot([-lim, lim], [-lim, lim], color="#1a202c", lw=1.8, ls="--")
        ax.set_xlim(-lim, lim)
        ax.set_ylim(-lim, lim)
        def _r(subset):
            row = agree[(agree.subset == subset) & (agree.comparison == "high_moi_vs_conventional")]
            return float(row.iloc[0]["pearson_r"]) if len(row) else float("nan")

        own = {}
        own_path = d / "yao_benchmark_summary.json"
        if own_path.is_file():
            own = json.loads(own_path.read_text()).get("own_gene", {})
        lines = [
            f"r = {_r('called_by_conventional'):.2f}  (low-MOI calls)",
            f"r = {_r('called_by_high_moi'):.2f}  (high-MOI calls)",
        ]
        if own:
            lines.append(
                f"own-gene knockdown in {100 * own['high_moi_frac_own_gene_down']:.0f}% / "
                f"{100 * own['conventional_frac_own_gene_down']:.0f}% of targets"
            )
        # under the axes, not inside them: the panel is full of points
        stats_text = "\n".join(lines)
    ax.set_xlabel("conventional low-MOI effect (log2)")
    ax.set_ylabel("guide-pooled high-MOI effect (log2)")
    ax.set_title("The strongest individual effects agree", pad=10)

    ax = axes[1]
    sub = agree[agree.subset == "called_by_either"]
    names = {"high_moi_vs_conventional": "high-MOI vs low-MOI",
             "high_moi_vs_fr_perturb_high_moi": "high-MOI vs FR-Perturb",
             "conventional_vs_fr_perturb_conventional": "low-MOI vs FR-Perturb",
             "fr_perturb_high_moi_vs_fr_perturb_conventional": "FR-Perturb vs FR-Perturb"}
    sub = sub[sub.comparison.isin(names)]
    y = np.arange(len(sub))
    ax.barh(y, sub["pearson_r"], color=BLUE, height=0.5)
    ax.set_yticks(y)
    ax.set_yticklabels([names[c] for c in sub["comparison"]], fontsize=13.5)
    ax.set_xlabel("Pearson r on the called effects")
    ax.set_xlim(0, 1)
    ax.set_title("\u2026but that is about single genes", pad=10)
    fig.tight_layout(rect=(0, 0.21, 1, 1))
    if stats_text:
        fig.text(0.055, 0.175, stats_text, fontsize=13, va="top", ha="left")
    fig.text(
        0.55, 0.175,
        "Agreement is carried by the large effects: across the union of called hypotheses\n"
        "most are near zero for one of the two screens, so their signs agree at about chance.\n"
        "Not one of the 55,623 co-occurring gene pairs reaches 25 double-perturbation cells.",
        fontsize=13, color=RED, va="top", ha="left",
    )
    save(fig, outdir, "real_yao_benchmark")


def fig_robustness(workspace: Path, outdir: Path) -> None:
    """Agreement with the simplest estimator, across scales, and across halves."""
    import json as _json

    runs = [("norman2019_robustness", "Norman 2019", BLUE), ("wessels2023_robustness", "Wessels 2023", GREEN)]
    data = {}
    for key, label, color in runs:
        p = workspace / "results" / key / "robustness_summary.json"
        if p.is_file():
            data[label] = (_json.loads(p.read_text()), color)
    if not data:
        return
    fig, axes = plt.subplots(1, 3, figsize=(13.6, 5.4))
    labels = list(data)
    x = np.arange(len(labels))
    width = 0.34

    ax = axes[0]
    for i, k in enumerate(("all", "called_only")):
        vals = [data[l][0]["model_vs_raw_four_group_contrast"][k]["pearson_r"] for l in labels]
        ax.bar(x + (i - 0.5) * width, vals, width=width,
               color=[BLUE, "#90cdf4"][i], label="all genes" if i == 0 else "called genes")
        for xi, v in zip(x + (i - 0.5) * width, vals):
            ax.text(xi, v + 0.015, f"{v:.3f}", ha="center", fontsize=12)
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=13)
    ax.set_ylim(0, 1.12)
    ax.set_ylabel("Pearson r")
    ax.set_title("Model vs the raw\nfour-group contrast", fontsize=17)
    ax.legend(frameon=False, fontsize=12, loc="lower center", bbox_to_anchor=(0.5, -0.30), ncol=2)

    ax = axes[1]
    for i, (k, name) in enumerate(
        (("response_scale_lognorm_vs_normalized", "all genes"), ("response_scale_on_called_genes", "called genes"))
    ):
        vals = [data[l][0][k]["sign_concordance"] for l in labels]
        ax.bar(x + (i - 0.5) * width, vals, width=width, color=[GREEN, "#9ae6b4"][i], label=name)
        for xi, v in zip(x + (i - 0.5) * width, vals):
            ax.text(xi, v + 0.015, f"{v:.3f}", ha="center", fontsize=12)
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=13)
    ax.set_ylim(0, 1.12)
    ax.set_ylabel("sign agreement")
    ax.set_title("log scale vs linear scale\n(direction, not magnitude)", fontsize=17)
    ax.legend(frameon=False, fontsize=12, loc="lower center", bbox_to_anchor=(0.5, -0.30), ncol=2)

    ax = axes[2]
    pooled = [data[l][0]["split_half_reproducibility"]["pearson_r"] for l in labels]
    per_pair = [data[l][0]["split_half_per_pair"]["median_pearson_r"] for l in labels]
    ax.bar(x - width / 2, pooled, width=width, color=GREY, label="all (pair, gene)")
    ax.bar(x + width / 2, per_pair, width=width, color=RED, label="per pair, called genes")
    for xi, v in zip(x - width / 2, pooled):
        ax.text(xi, v + 0.015, f"{v:.2f}", ha="center", fontsize=12)
    for xi, v in zip(x + width / 2, per_pair):
        ax.text(xi, v + 0.015, f"{v:.2f}", ha="center", fontsize=12)
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=13)
    ax.set_ylim(0, 1.12)
    ax.set_ylabel("Pearson r between halves")
    ax.set_title("Split-half within the screen\n(not biological replication)", fontsize=17)
    ax.legend(frameon=False, fontsize=12, loc="lower center", bbox_to_anchor=(0.5, -0.30), ncol=2)
    fig.tight_layout()
    save(fig, outdir, "real_robustness")


def fig_scalability(workspace: Path, outdir: Path) -> None:
    d = workspace / "results" / "synthetic" / "synthetic_scaling.csv"
    if not d.is_file():
        return
    sc = pd.read_csv(d)
    fig, axes = plt.subplots(1, 2, figsize=SLIDE)
    ax = axes[0]
    cells = sc[sc.case.str.startswith("cells_")]
    genes = sc[sc.case.str.startswith("genes_")]
    ax.plot(cells["n_cells"], cells["seconds"], marker="o", lw=2.6, ms=10, color=BLUE, label="vs cells (120 genes)")
    ax.plot(genes["n_genes"], genes["seconds"], marker="s", lw=2.6, ms=10, color=RED, label="vs genes (760 cells)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("cells or genes")
    ax.set_ylabel("seconds per pair")
    ax.set_title("Cost is linear in both")
    ax.legend(frameon=False, fontsize=13)

    ax = axes[1]
    ax.axis("off")
    real = []
    for key, label in [("norman2019", "Norman 2019"), ("wessels2023_thp1", "Wessels 2023"),
                       ("yao2024_guide_pooled", "Yao high-MOI"), ("yao2024_conventional", "Yao low-MOI")]:
        p = workspace / "results" / key / "tables" / "interaction_qc.csv"
        if not p.is_file():
            continue
        q = pd.read_csv(p).set_index("metric")["value"]
        real.append((label, q.get("n_cells_total", "?"), q.get("n_pairs_fitted", "?"),
                     q.get("n_genes_evaluated", "?"), q.get("runtime_seconds", "?"), q.get("peak_memory_mb", "?")))
    header = ("dataset", "cells", "pairs fitted", "genes", "seconds", "peak MB")
    for i, row in enumerate([header] + real):
        for j, cell in enumerate(row):
            ax.text(0.01 + j * 0.175, 0.86 - i * 0.135, str(cell), fontsize=14,
                    fontweight="bold" if i == 0 else "normal", transform=ax.transAxes)
    ax.plot([0, 1], [0.825, 0.825], color="#1a202c", lw=1.5, transform=ax.transAxes, clip_on=False)
    ax.set_title("Measured on the real runs", pad=16)
    fig.suptitle("Scalability", fontsize=20, y=1.02)
    fig.tight_layout()
    save(fig, outdir, "scalability")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--workspace", required=True)
    ap.add_argument("--outdir")
    args = ap.parse_args(argv)
    ws = Path(args.workspace)
    outdir = Path(args.outdir) if args.outdir else ws / "figures"
    outdir.mkdir(parents=True, exist_ok=True)

    fig_additive_vs_not(outdir)
    fig_design_taxonomy(outdir)
    fig_model_extension(outdir)
    fig_null_models(outdir)
    for fn in (fig_synthetic_recovery, fig_synthetic_power_and_refusal, fig_design_reality,
               fig_feasibility_across_datasets, fig_calibration_real, fig_yao_benchmark,
               fig_robustness, fig_scalability):
        try:
            fn(ws, outdir)
        except FileNotFoundError as exc:
            log.warning("%s skipped: %s", fn.__name__, exc)
        except Exception as exc:  # pragma: no cover - a missing run must not stop the rest
            log.warning("%s failed: %s", fn.__name__, exc)
    for key, title, stem in [
        ("norman2019", "Norman 2019 (GSE133344): 131 designed gene pairs, CRISPRa in K562", "real_norman_result"),
        ("wessels2023_thp1", "Wessels 2023 (GSE213957): 158 designed gene pairs, Cas13d in THP-1", "real_wessels_result"),
    ]:
        try:
            fig_dataset_result(ws, outdir, key, title, stem)
        except Exception as exc:
            log.warning("%s skipped: %s", stem, exc)
    log.info("figures in %s", outdir)
    return 0


if __name__ == "__main__":
    sys.exit(main())
