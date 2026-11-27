"""Cellular composition and differential abundance.

The question: does the perturbation change *which cells exist*, rather than what
they express? In a developing organoid those are different phenotypes, and a
perturbation can produce either or both.

Compositional care
------------------
Cell-type proportions sum to one. Three consequences are built into this module
rather than left to the reader:

* a rise in one population can be produced entirely by depletion of another, so
  every result reports the whole composition vector, not one proportion;
* tests are run on a **centred-log-ratio** transform of the per-unit
  compositions, which is the standard treatment for data on a simplex, with the
  raw proportions reported alongside;
* nothing here claims a change in proliferation, death or differentiation. A
  proportion is a relative quantity; the absolute number of cells per organoid
  is not measured by scRNA-seq of a dissociated pool.

Reuse
-----
The stratified Cochran–Mantel–Haenszel test is the pipeline's existing
``enrichment._cmh_test``, used unchanged. This module adds the per-unit
(replicate-aware) view that the existing cluster-enrichment stage does not
provide, and the separation of compositional from transcriptional phenotype.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

import anndata as ad
import numpy as np
import pandas as pd
from scipy import stats
from scipy.spatial.distance import pdist, squareform

from ..config import Config
from ..enrichment import _cmh_test
from ..guides import CLASS_NTC, CLASS_TARGETING, OBS_CLASS, OBS_TARGET
from ..perturbation import benjamini_hochberg
from .design import OrganoidDesign

logger = logging.getLogger(__name__)

SCOPE_COMPOSITION = "composition_replicate_level"


@dataclass
class CompositionResults:
    """Composition, differential abundance and the phenotype split."""

    #: Per unit x cell type counts and fractions.
    composition: pd.DataFrame = field(default_factory=pd.DataFrame)
    #: Per (target, cell type): stratified test plus per-unit effect.
    abundance: pd.DataFrame = field(default_factory=pd.DataFrame)
    #: Per-unit per-target composition vectors (long).
    per_unit: pd.DataFrame = field(default_factory=pd.DataFrame)
    #: Target x target compositional distance.
    distance: pd.DataFrame = field(default_factory=pd.DataFrame)
    #: Compositional vs transcriptional phenotype per target.
    phenotype_split: pd.DataFrame = field(default_factory=pd.DataFrame)
    notes: List[str] = field(default_factory=list)

    @property
    def ran(self) -> bool:
        return not self.abundance.empty


def _clr(fractions: np.ndarray, pseudo: float = 1e-6) -> np.ndarray:
    """Centred log-ratio of a composition vector (rows sum to one)."""
    x = np.clip(np.asarray(fractions, dtype=float), pseudo, None)
    x = x / x.sum(axis=-1, keepdims=True)
    log_x = np.log(x)
    return log_x - log_x.mean(axis=-1, keepdims=True)


def pool_composition(
    adata: ad.AnnData, design: OrganoidDesign, cell_type_labels: pd.Series
) -> pd.DataFrame:
    """Cell-type counts and fractions per experimental unit."""
    if not design.pool_column:
        return pd.DataFrame()
    units = adata.obs[design.pool_column].astype(str)
    labels = cell_type_labels.reindex(adata.obs_names).astype(str)
    counts = pd.crosstab(units, labels)
    fractions = counts.div(counts.sum(axis=1).replace(0, np.nan), axis=0)
    out = counts.stack().rename("n_cells").reset_index()
    out.columns = ["experimental_unit", "cell_type", "n_cells"]
    out["fraction"] = fractions.stack().to_numpy()
    if design.batch_column:
        batch_by_unit = adata.obs.groupby(design.pool_column, observed=True)[design.batch_column].first().astype(str)
        out["batch"] = out["experimental_unit"].map(batch_by_unit)
    return out


def _per_unit_compositions(
    adata: ad.AnnData,
    design: OrganoidDesign,
    cell_type_labels: pd.Series,
    cfg: Config,
) -> pd.DataFrame:
    """Composition vector per (unit, target), including the control arm."""
    unit_values = adata.obs[design.pool_column].astype(str).to_numpy()
    labels = cell_type_labels.reindex(adata.obs_names).astype(str).to_numpy()
    targets = adata.obs[OBS_TARGET].astype(str).to_numpy()
    klass = adata.obs[OBS_CLASS].astype(str).to_numpy()
    keep = np.isin(klass, [CLASS_TARGETING, CLASS_NTC])
    frame = pd.DataFrame(
        {
            "experimental_unit": unit_values[keep],
            "target_gene": targets[keep],
            "cell_type": labels[keep],
        }
    )
    counts = frame.groupby(["experimental_unit", "target_gene", "cell_type"], observed=True).size().rename("n_cells")
    wide = counts.unstack("cell_type", fill_value=0)
    totals = wide.sum(axis=1)
    wide = wide[totals >= cfg.organoid.min_cells_per_unit]
    if wide.empty:
        return pd.DataFrame()
    fractions = wide.div(wide.sum(axis=1), axis=0)
    long = fractions.stack().rename("fraction").reset_index()
    long["n_cells_in_group"] = long.set_index(["experimental_unit", "target_gene"]).index.map(wide.sum(axis=1))
    return long


def differential_abundance(
    adata: ad.AnnData,
    design: OrganoidDesign,
    cell_type_labels: pd.Series,
    cfg: Config,
) -> Tuple[pd.DataFrame, pd.DataFrame, List[str]]:
    """Does a perturbation change cell-type representation?

    Two views are produced for each (target, cell type):

    * the **stratified** test — the pipeline's existing CMH, with the
      experimental unit as the stratum, which is the test the design calls for;
    * the **per-unit** effect — the mean difference in CLR-transformed
      composition across units, with a confidence interval, which is what makes
      the result replicate-aware.

    They are reported side by side; neither is presented as the other.
    """
    ocfg = cfg.organoid
    notes: List[str] = []
    if not design.pool_column:
        return pd.DataFrame(), pd.DataFrame(), ["no experimental-unit column: differential abundance not computed"]

    per_unit = _per_unit_compositions(adata, design, cell_type_labels, cfg)
    if per_unit.empty:
        return pd.DataFrame(), pd.DataFrame(), ["no (unit, target) group reached organoid.min_cells_per_unit"]

    ntc = cfg.guides.ntc_label
    cell_types = sorted(per_unit["cell_type"].unique())
    unit_values = adata.obs[design.pool_column].astype(str).to_numpy()
    labels = cell_type_labels.reindex(adata.obs_names).astype(str).to_numpy()
    targets = adata.obs[OBS_TARGET].astype(str).to_numpy()
    klass = adata.obs[OBS_CLASS].astype(str).to_numpy()

    # CLR is computed on the full composition vector of each (unit, target).
    wide = per_unit.pivot_table(
        index=["experimental_unit", "target_gene"], columns="cell_type", values="fraction", fill_value=0.0
    )
    clr = pd.DataFrame(_clr(wide.to_numpy()), index=wide.index, columns=wide.columns)

    rows = []
    for target in sorted(set(targets[klass == CLASS_TARGETING])):
        # Units where both this target and the control have enough cells.
        t_units = {u for (u, t) in wide.index if t == target}
        c_units = {u for (u, t) in wide.index if t == ntc}
        shared = sorted(t_units & c_units)
        for cell_type in cell_types:
            # Stratified CMH over units, reusing the existing implementation.
            tables = []
            for unit in shared:
                in_unit = unit_values == unit
                pert = in_unit & (targets == target)
                ctrl = in_unit & (targets == ntc) & (klass == CLASS_NTC)
                is_type = labels == cell_type
                table = np.array(
                    [
                        [int((pert & is_type).sum()), int((pert & ~is_type).sum())],
                        [int((ctrl & is_type).sum()), int((ctrl & ~is_type).sum())],
                    ],
                    dtype=float,
                )
                if table.sum() > 0:
                    tables.append(table)
            pooled_or, cmh_p = _cmh_test(tables) if tables else (np.nan, np.nan)

            # Per-unit paired difference on the CLR scale.
            diffs = []
            fracs_p, fracs_c = [], []
            for unit in shared:
                try:
                    a = float(clr.loc[(unit, target), cell_type])
                    b = float(clr.loc[(unit, ntc), cell_type])
                    diffs.append(a - b)
                    fracs_p.append(float(wide.loc[(unit, target), cell_type]))
                    fracs_c.append(float(wide.loc[(unit, ntc), cell_type]))
                except KeyError:
                    continue
            n_units = len(diffs)
            if n_units >= ocfg.min_units:
                arr = np.asarray(diffs)
                mean = float(arr.mean())
                sem = float(stats.sem(arr)) if n_units > 1 else np.nan
                if np.isfinite(sem) and sem > 0:
                    half = sem * stats.t.ppf(1 - ocfg.ci_alpha / 2, n_units - 1)
                    lo, hi = mean - half, mean + half
                else:
                    lo = hi = mean
                p_unit = float(stats.ttest_1samp(arr, 0.0).pvalue) if n_units > 1 else np.nan
            else:
                mean = lo = hi = p_unit = np.nan

            rows.append(
                {
                    "target_gene": target,
                    "cell_type": cell_type,
                    "n_units_paired": n_units,
                    "mean_fraction_perturbed": float(np.mean(fracs_p)) if fracs_p else np.nan,
                    "mean_fraction_control": float(np.mean(fracs_c)) if fracs_c else np.nan,
                    "mean_fraction_difference": (
                        float(np.mean(fracs_p) - np.mean(fracs_c)) if fracs_p and fracs_c else np.nan
                    ),
                    "clr_difference": mean,
                    "clr_ci_low": lo,
                    "clr_ci_high": hi,
                    "pvalue_per_unit": p_unit,
                    "cmh_odds_ratio": pooled_or,
                    "pvalue_cmh_stratified": cmh_p,
                    "n_strata": len(tables),
                    "testable": n_units >= ocfg.min_units,
                    "statistical_scope": SCOPE_COMPOSITION,
                }
            )

    out = pd.DataFrame(rows)
    if out.empty:
        return out, per_unit, notes
    testable = out["testable"]
    out["fdr_per_unit"] = np.nan
    out["fdr_cmh"] = np.nan
    if testable.any():
        out.loc[testable, "fdr_per_unit"] = benjamini_hochberg(
            out.loc[testable, "pvalue_per_unit"].fillna(1.0).to_numpy()
        )
    valid_cmh = out["pvalue_cmh_stratified"].notna()
    if valid_cmh.any():
        out.loc[valid_cmh, "fdr_cmh"] = benjamini_hochberg(
            out.loc[valid_cmh, "pvalue_cmh_stratified"].fillna(1.0).to_numpy()
        )

    notes.append(
        "Cell-type proportions are compositional: they sum to one, so an increase in one population "
        "can be produced entirely by depletion of another. Tests use a centred-log-ratio transform of "
        "the full composition vector; raw fractions are reported alongside for interpretation."
    )
    notes.append(
        "A change in proportion is NOT evidence of changed proliferation, death or differentiation. "
        "Absolute cell numbers per organoid are not measured by scRNA-seq of a dissociated pool."
    )
    notes.append(
        f"Two views are reported: a {out['n_strata'].max()}-stratum CMH test (the pipeline's existing "
        "implementation, stratified by experimental unit) and a per-unit paired difference with a "
        "confidence interval. The stratified test treats cells as units within strata; the per-unit "
        "view treats the unit as the replicate."
    )
    n_untestable = int((~testable).sum())
    if n_untestable:
        notes.append(
            f"{n_untestable} of {len(out)} (target, cell type) combinations have fewer than "
            f"{ocfg.min_units} paired units and were not tested at replicate level."
        )
    return out.sort_values("pvalue_per_unit").reset_index(drop=True), per_unit, notes


def compositional_distance(per_unit: pd.DataFrame, cfg: Config) -> pd.DataFrame:
    """Aitchison distance between perturbations' mean compositions."""
    if per_unit.empty:
        return pd.DataFrame()
    wide = per_unit.pivot_table(index="target_gene", columns="cell_type", values="fraction", aggfunc="mean")
    if len(wide) < 2:
        return pd.DataFrame()
    clr = _clr(wide.to_numpy())
    mat = squareform(pdist(clr, metric="euclidean"))
    names = [str(x) for x in wide.index]
    # Build the long form directly: stacking a square frame whose index and
    # columns share a name collides on reset_index.
    rows = [
        {"target_a": a, "target_b": b, "aitchison_distance": float(mat[i, j])}
        for i, a in enumerate(names)
        for j, b in enumerate(names)
        if a < b
    ]
    return pd.DataFrame(rows, columns=["target_a", "target_b", "aitchison_distance"])


def separate_composition_and_expression(
    abundance: pd.DataFrame,
    expression_summary: Optional[pd.DataFrame],
    cfg: Config,
) -> pd.DataFrame:
    """Is the phenotype compositional, transcriptional, both, or neither?

    Compositional magnitude is the norm of the CLR difference across cell types;
    transcriptional magnitude is the within-cell-type effect size the cell-type
    stage already computed. Reporting them on separate axes keeps two genuinely
    different phenotypes from being collapsed into one number.
    """
    if abundance.empty:
        return pd.DataFrame()
    comp = (
        abundance[abundance["testable"]]
        .groupby("target_gene")["clr_difference"]
        .apply(lambda s: float(np.sqrt(np.nansum(np.square(s)))))
        .rename("compositional_magnitude")
    )
    rows = comp.reset_index()
    if expression_summary is not None and not expression_summary.empty and "effect_magnitude" in expression_summary:
        expr = (
            expression_summary.groupby("target_gene")["effect_magnitude"]
            .mean()
            .rename("transcriptional_magnitude")
            .reset_index()
        )
        rows = rows.merge(expr, on="target_gene", how="outer")
    else:
        rows["transcriptional_magnitude"] = np.nan

    def _classify(row) -> str:
        c, t = row["compositional_magnitude"], row["transcriptional_magnitude"]
        if not np.isfinite(c) and not np.isfinite(t):
            return "not measurable"
        # Strictly above the median: a value sitting exactly at it is not
        # evidence of a strong phenotype, and with few targets the median is
        # often equal to one of the values.
        c_hi = np.isfinite(c) and c > np.nanmedian(rows["compositional_magnitude"])
        t_hi = np.isfinite(t) and t > np.nanmedian(rows["transcriptional_magnitude"])
        if c_hi and t_hi:
            return "compositional and transcriptional"
        if c_hi:
            return "mainly compositional"
        if t_hi:
            return "mainly transcriptional"
        return "weak on both axes"

    rows["phenotype_class"] = rows.apply(_classify, axis=1)
    rows["note"] = (
        "Classification is relative to the median of this dataset and is descriptive; it is not a test."
    )
    return rows.sort_values("compositional_magnitude", ascending=False).reset_index(drop=True)


def cell_type_quality_summary(
    adata: ad.AnnData, design: OrganoidDesign, cell_type_labels: pd.Series, cfg: Config
) -> pd.DataFrame:
    """Per-unit, per-cell-type QC: depth, mitochondrial fraction, stress scores.

    Organoid quality varies between units far more than between cells, so this
    is reported per unit rather than pooled.
    """
    obs = adata.obs
    metrics = [c for c in ("total_counts", "n_genes_by_counts", "pct_counts_mt", "pct_counts_ribo") if c in obs.columns]
    for name in cfg.organoid.qc_signature_columns:
        if name in obs.columns:
            metrics.append(name)
    if not metrics or not design.pool_column:
        return pd.DataFrame()
    frame = obs[metrics].copy()
    frame["experimental_unit"] = obs[design.pool_column].astype(str).to_numpy()
    frame["cell_type"] = cell_type_labels.reindex(obs.index).astype(str).to_numpy()
    grouped = frame.groupby(["experimental_unit", "cell_type"], observed=True)[metrics].median().reset_index()
    grouped["n_cells"] = (
        frame.groupby(["experimental_unit", "cell_type"], observed=True).size().reset_index(drop=True)
    )
    return grouped
