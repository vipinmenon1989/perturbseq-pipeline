"""Driver for the replicate-aware stage.

Separate from the cell-type driver so the two levels of analysis stay distinct:
this one only ever runs when the experiment has independent units, and when it
cannot run it says so rather than falling back to a cell-level test.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field
from typing import Dict, List, Optional

import anndata as ad
import numpy as np
import pandas as pd

from ..config import Config
from ..plots import FigureRegistry
from . import replicate_plots
from .metadata import CellTypeContext, ExperimentalUnits, resolve_replicate_units
from .pseudobulk import (
    DESIGN_PAIRED,
    build_pseudobulk,
    choose_design,
    compare_cell_and_replicate_level,
    confounding_diagnostics,
    feasibility_matrix,
    leave_one_unit_out,
    replicate_concordance,
    test_replicate_level,
)

logger = logging.getLogger(__name__)


@dataclass
class ReplicateStage:
    """What the replicate-aware stage produced."""

    pseudobulk: object = None
    results: pd.DataFrame = field(default_factory=pd.DataFrame)
    feasibility: pd.DataFrame = field(default_factory=pd.DataFrame)
    concordance: pd.DataFrame = field(default_factory=pd.DataFrame)
    leave_one_out: pd.DataFrame = field(default_factory=pd.DataFrame)
    comparison: pd.DataFrame = field(default_factory=pd.DataFrame)
    confounding: pd.DataFrame = field(default_factory=pd.DataFrame)
    units: Optional[ExperimentalUnits] = None
    tables: Dict[str, pd.DataFrame] = field(default_factory=dict)
    notes: List[str] = field(default_factory=list)
    status: str = "completed"
    status_note: str = ""

    @property
    def ran(self) -> bool:
        return not self.results.empty


def _genes_for_testing(expr: ad.AnnData, cfg: Config, cell_level: Optional[pd.DataFrame]) -> List[str]:
    """Which genes the replicate-level tests cover."""
    rcfg = cfg.replicate
    if rcfg.genes == "cell_type_hits" and cell_level is not None and not cell_level.empty:
        genes = [g for g in cell_level["gene"].astype(str).unique() if g in set(expr.var_names.astype(str))]
        if genes:
            return genes[: rcfg.max_genes]
        logger.info("replicate: no cell-level hits to re-test; falling back to highly variable genes")
    if rcfg.genes == "all":
        return list(expr.var_names.astype(str))[: rcfg.max_genes]
    if "highly_variable" in expr.var.columns:
        hv = expr.var_names[expr.var["highly_variable"].to_numpy()].astype(str)
        if len(hv):
            return list(hv)[: rcfg.max_genes]
    return list(expr.var_names.astype(str))[: rcfg.max_genes]


def run_replicate_stage(
    expr: ad.AnnData,
    cfg: Config,
    registry: Optional[FigureRegistry] = None,
    *,
    ctx: Optional[CellTypeContext] = None,
    units: Optional[ExperimentalUnits] = None,
    cell_level: Optional[pd.DataFrame] = None,
    unit_fallback_columns=(),
) -> ReplicateStage:
    """Aggregate to pseudobulk, test across units, and report what was possible.

    A declared ``replicate.unit_column`` always decides the unit. ``units`` and
    ``unit_fallback_columns`` are explicit choices of the caller for the case
    that the configuration declares none.
    """
    stage = ReplicateStage()
    rcfg = cfg.replicate

    if units is None or rcfg.unit_column:
        units = resolve_replicate_units(expr, cfg, fallback_columns=unit_fallback_columns)
    stage.units = units
    stage.notes.extend(units.notes)

    stage.confounding = confounding_diagnostics(expr, units, ctx)
    if not stage.confounding.empty:
        stage.tables["replicate_confounding"] = stage.confounding
        for row in stage.confounding.itertuples():
            if row.interpretation == "strongly confounded":
                stage.notes.append(
                    f"Perturbation representation is strongly associated with {row.factor} "
                    f"(Cramer's V {row.cramers_v} vs {row.permuted_mean_v} permuted). Effects that ignore "
                    f"{row.factor} will partly measure it."
                )

    pb = build_pseudobulk(expr, cfg, ctx, units, by_cell_type=ctx is not None)
    stage.pseudobulk = pb
    stage.notes.extend(pb.notes)
    if not pb.ok:
        stage.status = "skipped"
        stage.status_note = units.refusal or (pb.notes[-1] if pb.notes else "pseudobulk could not be built")
        return stage

    pb.design, design_notes = choose_design(pb, cfg)
    stage.notes.extend(design_notes)
    stage.tables["replicate_pseudobulk_samples"] = pb.samples

    stage.feasibility = feasibility_matrix(pb, cfg)
    if not stage.feasibility.empty:
        stage.tables["replicate_feasibility"] = stage.feasibility

    testable = stage.feasibility["testable"].sum() if not stage.feasibility.empty else 0
    if testable == 0:
        stage.status = "skipped"
        stage.status_note = (
            f"no (target, cell type) combination reaches replicate.min_replicates={rcfg.min_replicates} "
            f"usable units; see tables/replicate_feasibility.csv"
        )
        logger.warning("Replicate stage: %s", stage.status_note)
        return stage

    genes = _genes_for_testing(expr, cfg, cell_level)
    stage.results = test_replicate_level(pb, cfg, genes=genes)
    if stage.results.empty:
        stage.status = "skipped"
        stage.status_note = "no contrast had enough units after applying min_cells_per_sample"
        return stage
    stage.tables["replicate_differential"] = stage.results

    if rcfg.concordance:
        stage.concordance = replicate_concordance(pb, cfg)
        if not stage.concordance.empty:
            stage.tables["replicate_concordance"] = stage.concordance
            median = float(stage.concordance["median_pairwise_r"].median())
            if median < 0.2:
                stage.notes.append(
                    f"Units agree poorly about perturbation effects (median pairwise r = {median:.2f}). "
                    "They are not interchangeable replicates, so a negative replicate-level result here "
                    "means low power, not absence of effect."
                )

    if rcfg.leave_one_out:
        stage.leave_one_out = leave_one_unit_out(pb, cfg, stage.results, top_n=rcfg.leave_one_out_top_n)
        if not stage.leave_one_out.empty:
            stage.tables["replicate_leave_one_out"] = stage.leave_one_out
            fragile = int(stage.leave_one_out["sign_changed"].sum())
            if fragile:
                stage.notes.append(
                    f"{fragile} of {len(stage.leave_one_out)} leave-one-unit-out refits changed the sign of "
                    "the effect: those results depend on a single unit."
                )

    stage.comparison = compare_cell_and_replicate_level(
        cell_level if cell_level is not None else pd.DataFrame(),
        stage.results,
        cfg,
        feasibility=stage.feasibility,
    )
    if not stage.comparison.empty:
        stage.tables["replicate_vs_cell_level"] = stage.comparison
        n_cell = int((stage.comparison["n_genes_sig_cell_level"] > 0).sum())
        n_rep = int((stage.comparison["n_genes_sig_replicate_level"] > 0).sum())
        n_untestable = int((~stage.comparison["replicate_testable"]).sum())
        if n_cell and n_rep < n_cell:
            stage.notes.append(
                f"{n_cell} contrasts have cell-level hits but only {n_rep} are reproducible across units. "
                "The difference is the size of the pseudo-replication effect in this dataset."
            )
        if n_untestable:
            stage.notes.append(
                f"{n_untestable} of {len(stage.comparison)} contrasts could not be tested at replicate level "
                f"at all (fewer than {rcfg.min_replicates} usable units). For those the absence of a "
                "replicate-level result means insufficient replication, NOT absence of a biological effect."
            )

    if registry is not None:
        replicate_plots.make_all(stage, cfg, registry)

    n_sig = int((stage.results["fdr"] < rcfg.fdr_alpha).sum())
    stage.status_note = (
        f"{pb.design} design over {units.n_units} units; "
        f"{len(stage.results):,} gene tests, {n_sig} at FDR < {rcfg.fdr_alpha}"
    )
    logger.info("Replicate-aware analysis: %s", stage.status_note)
    return stage
