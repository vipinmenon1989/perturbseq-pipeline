"""Replicate-aware pseudobulk analysis.

The cell-level tests in :mod:`.perturbation` answer "is this difference visible
in the cells?". This module answers the different, harder question: **"is it
reproducible across independent experimental units?"**

Aggregation
-----------
Raw counts are summed per (target, cell type, experimental unit). Summing raw
integer counts is the only aggregation that keeps a pseudobulk profile on the
negative-binomial scale the downstream models assume; normalized or log values
are never summed. Counts are accumulated in ``float64`` — a float32 sum of a
large count matrix is not exact above ~1.7e7, which is exactly the range a
pseudobulk total reaches.

Designs
-------
``paired``
    The unit contains both the perturbed cells and the control cells, so each
    unit contributes one matched difference. This is the design mosaic
    experiments support, and it removes the between-unit variance that
    otherwise dominates.
``blocked``
    Perturbation is assigned at the unit level (uniformly perturbed organoids,
    clone-level assignment): units are compared between groups, with a blocking
    factor for batch when one is identifiable.

The design is chosen from the data, not assumed, and recorded in the output.

What this module refuses to do
------------------------------
* It does not treat subdivisions of one biological sample as replicates.
* It does not run inferential tests below ``min_replicates``.
* It does not run at all without raw counts; it reports why instead.
* It does not assign a multi-perturbation cell to one exclusive target group.
"""

from __future__ import annotations

import logging
import warnings
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse as sp
from scipy import stats

from ..config import Config
from ..guides import CLASS_NTC, CLASS_TARGETING, OBS_CLASS, OBS_TARGET
from ..perturbation import benjamini_hochberg
from .metadata import CellTypeContext, ExperimentalUnits

logger = logging.getLogger(__name__)

SCOPE_REPLICATE = "replicate_level"
DESIGN_PAIRED = "paired"
DESIGN_BLOCKED = "blocked"

#: Reasons the stage can decline to run, reported rather than worked around.
REASON_NO_COUNTS = "no raw counts available: pseudobulk needs integer counts, not normalized values"
REASON_NO_UNITS = "no experimental-unit column: cells cannot be grouped into independent replicates"
REASON_ONE_UNIT = "only one experimental unit: there is nothing to replicate across"


@dataclass
class PseudobulkResult:
    """Pseudobulk matrix plus the design it supports."""

    #: (samples x genes) summed raw counts; index is a MultiIndex-like frame.
    counts: pd.DataFrame = field(default_factory=pd.DataFrame)
    #: One row per pseudobulk sample: unit, target, cell type, n_cells, depth.
    samples: pd.DataFrame = field(default_factory=pd.DataFrame)
    design: str = ""
    notes: List[str] = field(default_factory=list)

    @property
    def ok(self) -> bool:
        return not self.counts.empty


def _counts_matrix(expr: ad.AnnData):
    """Raw counts, or None when the object only carries normalized values."""
    if "counts" in expr.layers:
        return expr.layers["counts"]
    X = expr.X
    if sp.issparse(X):
        data = X.data
    else:
        data = np.asarray(X).ravel()
    if data.size == 0:
        return X
    sample = data[: min(len(data), 100_000)]
    if np.allclose(sample, np.round(sample)) and sample.min() >= 0:
        return X
    return None


def build_pseudobulk(
    expr: ad.AnnData,
    cfg: Config,
    ctx: Optional[CellTypeContext],
    units: ExperimentalUnits,
    *,
    by_cell_type: bool = True,
) -> PseudobulkResult:
    """Sum raw counts per (target, cell type, unit).

    Returns an empty result with a reason in ``notes`` when the data cannot
    support pseudobulk at all.
    """
    result = PseudobulkResult()
    matrix = _counts_matrix(expr)
    if matrix is None:
        result.notes.append(REASON_NO_COUNTS)
        logger.warning("Pseudobulk: %s", REASON_NO_COUNTS)
        return result
    if not units.column:
        result.notes.append(REASON_NO_UNITS)
        logger.warning("Pseudobulk: %s", REASON_NO_UNITS)
        return result
    if units.n_units < 2:
        result.notes.append(REASON_ONE_UNIT)
        logger.warning("Pseudobulk: %s", REASON_ONE_UNIT)
        return result

    unit_values = units.units.reindex(expr.obs_names).astype(str).to_numpy()
    target_values = expr.obs[OBS_TARGET].astype(str).to_numpy()
    klass = expr.obs[OBS_CLASS].astype(str).to_numpy()
    if by_cell_type and ctx is not None:
        type_values = ctx.labels.reindex(expr.obs_names).astype(str).to_numpy()
    else:
        type_values = np.full(expr.n_obs, "all_cells")

    keys = pd.DataFrame(
        {
            "experimental_unit": unit_values,
            "cell_type": type_values,
            "target_gene": target_values,
            "perturbation_class": klass,
        }
    )
    # Only targeting and non-targeting cells form pseudobulk samples; ambiguous
    # and unassigned cells are never silently folded into a group.
    keep = np.isin(klass, [CLASS_TARGETING, CLASS_NTC])
    n_dropped = int((~keep).sum())
    keys = keys[keep]
    sub = matrix[keep]

    grouped = keys.groupby(["experimental_unit", "cell_type", "target_gene"], observed=True)
    index_rows = []
    profiles = []
    positions = np.flatnonzero(keep)
    for (unit, cell_type, target), idx in grouped.indices.items():
        rows = sub[idx]
        # float64 accumulation: a float32 sum is not exact at pseudobulk depth.
        if sp.issparse(rows):
            total = np.asarray(rows.sum(axis=0, dtype=np.float64)).ravel()
        else:
            total = np.asarray(rows, dtype=np.float64).sum(axis=0)
        profiles.append(total)
        index_rows.append(
            {
                "sample_id": f"{unit}|{cell_type}|{target}",
                "experimental_unit": unit,
                "cell_type": cell_type,
                "target_gene": target,
                "perturbation_class": CLASS_NTC if target == cfg.guides.ntc_label else CLASS_TARGETING,
                "n_cells": int(len(idx)),
                "total_counts": float(total.sum()),
            }
        )
    if not profiles:
        result.notes.append("no pseudobulk samples could be formed")
        return result

    samples = pd.DataFrame(index_rows)
    counts = pd.DataFrame(np.vstack(profiles), index=samples["sample_id"], columns=expr.var_names.astype(str))
    if units.blocks is not None:
        block_by_unit = units.blocks.reindex(expr.obs_names).groupby(units.units.reindex(expr.obs_names)).first()
        samples["block"] = samples["experimental_unit"].map(block_by_unit.astype(str))
    result.counts = counts
    result.samples = samples
    if n_dropped:
        result.notes.append(
            f"{n_dropped:,} cells were not aggregated because they are neither targeting nor "
            "non-targeting (ambiguous or unassigned); they are never folded into a perturbation group."
        )
    logger.info(
        "Pseudobulk: %d samples from %d units x %d cell types x %d targets",
        len(samples),
        samples["experimental_unit"].nunique(),
        samples["cell_type"].nunique(),
        samples["target_gene"].nunique(),
    )
    return result


def choose_design(pb: PseudobulkResult, cfg: Config) -> Tuple[str, List[str]]:
    """Paired when units contain both arms, blocked when they do not."""
    notes: List[str] = []
    if pb.samples.empty:
        return "", notes
    ntc = cfg.guides.ntc_label

    def _has_both(labels: pd.Series) -> bool:
        values = set(labels)
        # A matched contrast needs *both* arms inside the same unit. A unit that
        # holds only controls (or only one perturbation, as in a uniformly
        # perturbed organoid) cannot contribute a within-unit difference.
        return ntc in values and bool(values - {ntc})

    per_unit = pb.samples.groupby("experimental_unit")["target_gene"].apply(_has_both)
    n_with_control = int(per_unit.sum())
    if n_with_control >= cfg.replicate.min_replicates:
        notes.append(
            f"{n_with_control} of {len(per_unit)} experimental units contain both perturbed and control "
            "cells, so a matched within-unit contrast is used."
        )
        return DESIGN_PAIRED, notes
    notes.append(
        f"only {n_with_control} units contain control cells, so units are compared between groups with "
        "a blocking factor where one is identifiable. Between-unit variance is not removed by pairing."
    )
    return DESIGN_BLOCKED, notes


def _cpm_log(counts: pd.DataFrame) -> pd.DataFrame:
    depth = counts.sum(axis=1).replace(0, np.nan)
    return np.log2(counts.div(depth, axis=0) * 1e6 + 1.0)


def _nb_glm_test(y: np.ndarray, group: np.ndarray, block: Optional[np.ndarray], offset: np.ndarray) -> Tuple[float, float]:
    """Negative-binomial GLM: ~ group (+ block), log library size as offset."""
    import statsmodels.api as sm

    X = pd.DataFrame({"group": group.astype(float)})
    if block is not None and len(np.unique(block)) > 1:
        dummies = pd.get_dummies(pd.Series(block, name="block"), drop_first=True, dtype=float)
        X = pd.concat([X.reset_index(drop=True), dummies.reset_index(drop=True)], axis=1)
    X = sm.add_constant(X, has_constant="add")
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            # Estimate the dispersion from a Poisson fit, then refit as NB.
            poisson = sm.GLM(y, X, family=sm.families.Poisson(), offset=offset).fit()
            mu = np.clip(poisson.mu, 1e-8, None)
            resid = ((y - mu) ** 2 - mu) / mu**2
            alpha = float(max(np.mean(resid), 1e-6))
            model = sm.GLM(y, X, family=sm.families.NegativeBinomial(alpha=alpha), offset=offset).fit()
        return float(model.params["group"]), float(model.pvalues["group"])
    except Exception:  # pragma: no cover - singular fits fall back to the paired test
        return np.nan, np.nan


def _paired_test(diff: np.ndarray, method: str) -> Tuple[float, float]:
    diff = diff[np.isfinite(diff)]
    if len(diff) < 2 or np.allclose(diff, 0):
        return float(np.mean(diff)) if len(diff) else np.nan, np.nan
    if method == "wilcoxon" and len(diff) >= 6:
        try:
            stat, p = stats.wilcoxon(diff)
        except ValueError:
            return float(np.mean(diff)), np.nan
    else:
        stat, p = stats.ttest_1samp(diff, 0.0)
    return float(np.mean(diff)), float(p)


def _confidence_interval(values: np.ndarray, alpha: float = 0.05) -> Tuple[float, float]:
    values = values[np.isfinite(values)]
    if len(values) < 2:
        return np.nan, np.nan
    mean = float(np.mean(values))
    sem = float(stats.sem(values))
    if not np.isfinite(sem) or sem == 0:
        return mean, mean
    half = sem * stats.t.ppf(1 - alpha / 2, len(values) - 1)
    return mean - half, mean + half


def test_replicate_level(
    pb: PseudobulkResult,
    cfg: Config,
    *,
    genes: Optional[Sequence[str]] = None,
) -> pd.DataFrame:
    """Replicate-aware differential expression per (target, cell type).

    One row per (target, cell type, gene) with a replicate-level effect size, a
    confidence interval and the number of units supporting it.
    """
    rcfg = cfg.replicate
    if not pb.ok:
        return pd.DataFrame()
    ntc = cfg.guides.ntc_label
    counts = pb.counts
    samples = pb.samples.set_index("sample_id")
    logcpm = _cpm_log(counts)
    gene_list = [g for g in (genes if genes is not None else counts.columns) if g in counts.columns]
    rows: List[dict] = []

    for cell_type, grp in samples.groupby("cell_type", observed=True):
        control_samples = grp[grp["target_gene"] == ntc]
        for target, tgrp in grp.groupby("target_gene", observed=True):
            if target == ntc:
                continue
            tgrp = tgrp[tgrp["n_cells"] >= rcfg.min_cells_per_sample]
            if pb.design == DESIGN_PAIRED:
                shared = sorted(set(tgrp["experimental_unit"]) & set(control_samples["experimental_unit"]))
                shared = [
                    u
                    for u in shared
                    if control_samples.loc[control_samples["experimental_unit"] == u, "n_cells"].max()
                    >= rcfg.min_cells_per_sample
                ]
                if len(shared) < rcfg.min_replicates:
                    continue
                t_ids = [tgrp.index[tgrp["experimental_unit"] == u][0] for u in shared]
                c_ids = [control_samples.index[control_samples["experimental_unit"] == u][0] for u in shared]
                diffs = logcpm.loc[t_ids, gene_list].to_numpy() - logcpm.loc[c_ids, gene_list].to_numpy()
                n_units = len(shared)
                for j, gene in enumerate(gene_list):
                    effect, pval = _paired_test(diffs[:, j], rcfg.method)
                    lo, hi = _confidence_interval(diffs[:, j], rcfg.ci_alpha)
                    rows.append(
                        {
                            "target_gene": target,
                            "cell_type": cell_type,
                            "gene": gene,
                            "n_units": n_units,
                            "design": DESIGN_PAIRED,
                            "method": rcfg.method,
                            "log2fc": effect,
                            "ci_low": lo,
                            "ci_high": hi,
                            "pvalue": pval,
                            "statistical_scope": SCOPE_REPLICATE,
                        }
                    )
            else:
                t_ids = list(tgrp.index)
                c_ids = list(control_samples.index)
                if len(t_ids) < rcfg.min_replicates or len(c_ids) < rcfg.min_replicates:
                    continue
                group = np.r_[np.ones(len(t_ids)), np.zeros(len(c_ids))]
                ids = t_ids + c_ids
                block = samples.loc[ids, "block"].to_numpy() if "block" in samples.columns else None
                offset = np.log(np.clip(counts.loc[ids].sum(axis=1).to_numpy(), 1, None))
                sub_counts = counts.loc[ids, gene_list].to_numpy()
                sub_log = logcpm.loc[ids, gene_list].to_numpy()
                for j, gene in enumerate(gene_list):
                    if rcfg.method == "nb_glm":
                        coef, pval = _nb_glm_test(sub_counts[:, j], group, block, offset)
                        effect = coef / np.log(2) if np.isfinite(coef) else np.nan
                    else:
                        a = sub_log[group == 1, j]
                        b = sub_log[group == 0, j]
                        effect = float(np.mean(a) - np.mean(b))
                        pval = float(stats.ttest_ind(a, b, equal_var=False).pvalue)
                    lo, hi = _confidence_interval(sub_log[group == 1, j] - np.mean(sub_log[group == 0, j]), rcfg.ci_alpha)
                    rows.append(
                        {
                            "target_gene": target,
                            "cell_type": cell_type,
                            "gene": gene,
                            "n_units": len(t_ids),
                            "design": DESIGN_BLOCKED,
                            "method": rcfg.method,
                            "log2fc": effect,
                            "ci_low": lo,
                            "ci_high": hi,
                            "pvalue": pval,
                            "statistical_scope": SCOPE_REPLICATE,
                        }
                    )
    out = pd.DataFrame(rows)
    if out.empty:
        return out
    # Correction is applied once over every test, not per contrast.
    out["fdr"] = benjamini_hochberg(out["pvalue"].fillna(1.0).to_numpy())
    return out.sort_values(["target_gene", "cell_type", "pvalue"]).reset_index(drop=True)


def leave_one_unit_out(
    pb: PseudobulkResult,
    cfg: Config,
    results: pd.DataFrame,
    *,
    top_n: int = 25,
) -> pd.DataFrame:
    """Re-estimate the strongest effects with each unit removed in turn.

    An effect that only exists because of one unit is visible here as a large
    swing when that unit is dropped.
    """
    if results.empty or not pb.ok or pb.design != DESIGN_PAIRED:
        return pd.DataFrame()
    rcfg = cfg.replicate
    ntc = cfg.guides.ntc_label
    samples = pb.samples.set_index("sample_id")
    logcpm = _cpm_log(pb.counts)
    best = results.nsmallest(top_n, "pvalue")
    rows = []
    for _, row in best.iterrows():
        grp = samples[samples["cell_type"] == row["cell_type"]]
        tgrp = grp[grp["target_gene"] == row["target_gene"]]
        cgrp = grp[grp["target_gene"] == ntc]
        shared = sorted(set(tgrp["experimental_unit"]) & set(cgrp["experimental_unit"]))
        if len(shared) < rcfg.min_replicates + 1:
            continue
        per_unit = {}
        for unit in shared:
            t_id = tgrp.index[tgrp["experimental_unit"] == unit][0]
            c_id = cgrp.index[cgrp["experimental_unit"] == unit][0]
            per_unit[unit] = float(logcpm.at[t_id, row["gene"]] - logcpm.at[c_id, row["gene"]])
        full = float(np.mean(list(per_unit.values())))
        for unit in shared:
            kept = [v for u, v in per_unit.items() if u != unit]
            effect, pval = _paired_test(np.array(kept), rcfg.method)
            rows.append(
                {
                    "target_gene": row["target_gene"],
                    "cell_type": row["cell_type"],
                    "gene": row["gene"],
                    "unit_removed": unit,
                    "log2fc_all_units": full,
                    "log2fc_without_unit": effect,
                    "delta": effect - full,
                    "pvalue_without_unit": pval,
                    "sign_changed": bool(np.sign(effect) != np.sign(full)),
                    "statistical_scope": SCOPE_REPLICATE,
                }
            )
    return pd.DataFrame(rows)


def replicate_concordance(pb: PseudobulkResult, cfg: Config) -> pd.DataFrame:
    """How well do units agree about each target's effect?

    Per unit, the per-gene difference between the target and the control of the
    same unit; then the correlation between units. Near-zero correlations mean
    the units are not interchangeable, which is a property of the experiment.
    """
    if not pb.ok or pb.design != DESIGN_PAIRED:
        return pd.DataFrame()
    ntc = cfg.guides.ntc_label
    samples = pb.samples.set_index("sample_id")
    logcpm = _cpm_log(pb.counts)
    rows = []
    for (cell_type, target), grp in samples[samples["target_gene"] != ntc].groupby(
        ["cell_type", "target_gene"], observed=True
    ):
        cgrp = samples[(samples["cell_type"] == cell_type) & (samples["target_gene"] == ntc)]
        shared = sorted(set(grp["experimental_unit"]) & set(cgrp["experimental_unit"]))
        if len(shared) < 3:
            continue
        profiles = {}
        for unit in shared:
            t_id = grp.index[grp["experimental_unit"] == unit][0]
            c_id = cgrp.index[cgrp["experimental_unit"] == unit][0]
            profiles[unit] = logcpm.loc[t_id] - logcpm.loc[c_id]
        frame = pd.DataFrame(profiles)
        corr = frame.corr(method="pearson").to_numpy()
        iu = np.triu_indices_from(corr, 1)
        values = corr[iu]
        rows.append(
            {
                "target_gene": target,
                "cell_type": cell_type,
                "n_units": len(shared),
                "median_pairwise_r": float(np.nanmedian(values)),
                "min_pairwise_r": float(np.nanmin(values)),
                "max_pairwise_r": float(np.nanmax(values)),
                "statistical_scope": SCOPE_REPLICATE,
            }
        )
    out = pd.DataFrame(rows)
    return out.sort_values("median_pairwise_r", ascending=False).reset_index(drop=True) if not out.empty else out


def feasibility_matrix(pb: PseudobulkResult, cfg: Config) -> pd.DataFrame:
    """Per (target, cell type): how many units support it, and is it testable?"""
    if pb.samples.empty:
        return pd.DataFrame()
    rcfg = cfg.replicate
    ntc = cfg.guides.ntc_label
    samples = pb.samples
    rows = []
    for (cell_type, target), grp in samples.groupby(["cell_type", "target_gene"], observed=True):
        if target == ntc:
            continue
        usable = grp[grp["n_cells"] >= rcfg.min_cells_per_sample]
        cgrp = samples[
            (samples["cell_type"] == cell_type)
            & (samples["target_gene"] == ntc)
            & (samples["n_cells"] >= rcfg.min_cells_per_sample)
        ]
        shared = sorted(set(usable["experimental_unit"]) & set(cgrp["experimental_unit"]))
        n = len(shared) if pb.design == DESIGN_PAIRED else len(usable)
        rows.append(
            {
                "target_gene": target,
                "cell_type": cell_type,
                "n_units_total": int(grp["experimental_unit"].nunique()),
                "n_units_usable": int(len(usable)),
                "n_units_paired_with_control": len(shared),
                "n_cells_total": int(grp["n_cells"].sum()),
                "median_cells_per_unit": float(grp["n_cells"].median()),
                "design": pb.design,
                "testable": bool(n >= rcfg.min_replicates),
                "reason_if_not": (
                    ""
                    if n >= rcfg.min_replicates
                    else f"{n} usable unit(s), need {rcfg.min_replicates} (min_cells_per_sample={rcfg.min_cells_per_sample})"
                ),
            }
        )
    out = pd.DataFrame(rows)
    return out.sort_values(["testable", "n_units_paired_with_control"], ascending=[False, False]).reset_index(drop=True)


def confounding_diagnostics(expr: ad.AnnData, units: ExperimentalUnits, ctx: Optional[CellTypeContext]) -> pd.DataFrame:
    """Is perturbation representation confounded with unit, block or cell type?

    Cramér's V against a label-permutation reference, so that the inevitable
    non-zero association of a finite table is visible for comparison.
    """
    rows = []
    targets = expr.obs[OBS_TARGET].astype(str)
    klass = expr.obs[OBS_CLASS].astype(str)
    keep = (klass == CLASS_TARGETING).to_numpy()
    if keep.sum() < 10:
        return pd.DataFrame()
    factors: Dict[str, pd.Series] = {}
    if units.column:
        factors["experimental_unit"] = units.units.reindex(expr.obs_names)
    if units.blocks is not None:
        factors[units.block_column or "block"] = units.blocks.reindex(expr.obs_names)
    if ctx is not None:
        factors["cell_type"] = ctx.labels.reindex(expr.obs_names)
    rng = np.random.default_rng(0)
    for name, values in factors.items():
        table = pd.crosstab(targets[keep], values[keep].astype(str))
        if table.shape[0] < 2 or table.shape[1] < 2:
            continue
        chi2, p, dof, _ = stats.chi2_contingency(table)
        n = table.to_numpy().sum()
        v = float(np.sqrt(chi2 / (n * (min(table.shape) - 1))))
        permuted = []
        labels = targets[keep].to_numpy()
        for _ in range(20):
            perm = pd.crosstab(rng.permutation(labels), values[keep].astype(str))
            c2, _, _, _ = stats.chi2_contingency(perm)
            permuted.append(np.sqrt(c2 / (perm.to_numpy().sum() * (min(perm.shape) - 1))))
        rows.append(
            {
                "factor": name,
                "cramers_v": round(v, 4),
                "permuted_mean_v": round(float(np.mean(permuted)), 4),
                "permuted_sd_v": round(float(np.std(permuted)), 4),
                "ratio_to_permuted": round(v / max(float(np.mean(permuted)), 1e-9), 2),
                "chi2": round(float(chi2), 1),
                "dof": int(dof),
                "p_value": float(p),
                "n_cells": int(n),
                "interpretation": (
                    "strongly confounded" if v > 5 * float(np.mean(permuted)) else "weak or no association"
                ),
            }
        )
    return pd.DataFrame(rows)


def compare_cell_and_replicate_level(
    cell_level: pd.DataFrame,
    replicate_level: pd.DataFrame,
    cfg: Config,
    feasibility: Optional[pd.DataFrame] = None,
) -> pd.DataFrame:
    """Side-by-side counts of what each level of analysis calls significant.

    The gap between the two is the size of the pseudo-replication effect, and it
    is reported rather than resolved in favour of the larger number.
    """
    if cell_level.empty and replicate_level.empty:
        return pd.DataFrame()
    alpha = cfg.replicate.fdr_alpha
    rows = []
    keys = set()
    for frame in (cell_level, replicate_level):
        if not frame.empty:
            keys |= set(map(tuple, frame[["target_gene", "cell_type"]].drop_duplicates().to_numpy()))
    for target, cell_type in sorted(keys):
        cl = cell_level[
            (cell_level.get("target_gene") == target) & (cell_level.get("cell_type") == cell_type)
        ] if not cell_level.empty else pd.DataFrame()
        rl = replicate_level[
            (replicate_level["target_gene"] == target) & (replicate_level["cell_type"] == cell_type)
        ] if not replicate_level.empty else pd.DataFrame()
        rows.append(
            {
                "target_gene": target,
                "cell_type": cell_type,
                "n_genes_sig_cell_level": int((cl["fdr"] < alpha).sum()) if "fdr" in cl else 0,
                "n_genes_sig_replicate_level": int((rl["fdr"] < alpha).sum()) if "fdr" in rl else 0,
                "n_units": int(rl["n_units"].max()) if not rl.empty else 0,
                "design": str(rl["design"].iloc[0]) if not rl.empty else "",
            }
        )
    out = pd.DataFrame(rows)
    if out.empty:
        return out
    # A contrast that was never testable must not be read as "no effect". The
    # verdict column separates the three states explicitly.
    testable = {}
    reasons = {}
    if feasibility is not None and not feasibility.empty:
        for row in feasibility.itertuples():
            testable[(row.target_gene, row.cell_type)] = bool(row.testable)
            reasons[(row.target_gene, row.cell_type)] = str(row.reason_if_not)
    keys = list(zip(out["target_gene"], out["cell_type"]))
    out["replicate_testable"] = [testable.get(k, bool(n > 0)) for k, n in zip(keys, out["n_units"])]
    out["reason_not_testable"] = [reasons.get(k, "") for k in keys]
    out["replicate_supported"] = out["n_genes_sig_replicate_level"] > 0
    out["verdict"] = np.where(
        ~out["replicate_testable"],
        "not testable (insufficient replication)",
        np.where(
            out["replicate_supported"],
            "reproducible across units",
            "tested, not reproducible at this power",
        ),
    )
    return out.sort_values("n_genes_sig_cell_level", ascending=False).reset_index(drop=True)
