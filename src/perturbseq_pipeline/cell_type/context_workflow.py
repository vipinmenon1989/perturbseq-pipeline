"""Driver for the context-specific scoring stage."""

from __future__ import annotations

import logging
from dataclasses import dataclass, field
from typing import Dict, List, Optional

import anndata as ad
import pandas as pd

from ..config import Config
from ..plots import FigureRegistry
from . import context_plots
from .context_scores import (
    calibration_table,
    context_distance,
    context_lochness,
    context_ps_scores,
    context_ps_split_half,
    context_similarity,
    cross_context_comparison,
    phenotype_modules_per_context,
)
from .metadata import CellTypeContext, ExperimentalUnits

logger = logging.getLogger(__name__)


@dataclass
class ContextScoreStage:
    results: object = None
    tables: Dict[str, pd.DataFrame] = field(default_factory=dict)
    notes: List[str] = field(default_factory=list)
    status: str = "completed"
    status_note: str = ""

    @property
    def ran(self) -> bool:
        return self.results is not None and self.results.ran


def run_context_score_stage(
    expr: ad.AnnData,
    cfg: Config,
    registry: Optional[FigureRegistry] = None,
    *,
    ctx: Optional[CellTypeContext] = None,
    units: Optional[ExperimentalUnits] = None,
) -> ContextScoreStage:
    """Score every cellular identity, then compare across them."""
    from .context_scores import ContextScoreResults

    stage = ContextScoreStage()
    if ctx is None or not ctx.categories:
        stage.status = "skipped"
        stage.status_note = "no cell-type annotation: context-specific scoring needs identities"
        return stage

    results = ContextScoreResults()
    ccfg = cfg.context_scores

    results.calibration = calibration_table(expr, ctx, cfg)
    stage.tables["context_calibration"] = results.calibration
    inadequate = results.calibration[~results.calibration["reference_adequate"]]
    if not inadequate.empty:
        results.notes.append(
            f"{len(inadequate)} of {len(results.calibration)} identities have fewer than "
            f"{ccfg.min_control_cells} control cells and were not scored: "
            f"{', '.join(inadequate['cell_type'].astype(str)[:8])}."
        )

    if ccfg.distance:
        results.distance, notes = context_distance(expr, ctx, cfg, units)
        results.notes.extend(notes)
        if not results.distance.empty:
            stage.tables["context_distance"] = results.distance

    if ccfg.ps_score:
        results.ps, notes = context_ps_scores(expr, ctx, cfg)
        results.notes.extend(notes)
        if not results.ps.empty:
            stage.tables["context_ps_score"] = results.ps

        if ccfg.ps_split_half:
            results.ps_split_half, notes = context_ps_split_half(expr, ctx, cfg)
            results.notes.extend(notes)
            if not results.ps_split_half.empty:
                stage.tables["context_ps_split_half"] = results.ps_split_half
    elif ccfg.ps_split_half:
        results.notes.append(
            "context_scores.ps_split_half was requested but context_scores.ps_score is false: the "
            "split-half diagnostic describes the PS score and is skipped when no PS score is computed."
        )

    if ccfg.lochness:
        results.lochness, notes = context_lochness(expr, ctx, cfg)
        results.notes.extend(notes)
        if not results.lochness.empty:
            stage.tables["context_lochness"] = results.lochness

    if not results.distance.empty:
        results.cross_context = cross_context_comparison(results.distance, cfg)
        if not results.cross_context.empty:
            stage.tables["context_cross_comparison"] = results.cross_context
        results.similarity = context_similarity(results.distance, expr, ctx, cfg)
        if not results.similarity.empty:
            stage.tables["context_similarity"] = results.similarity
            if ccfg.phenotype_modules:
                results.phenotype_modules = phenotype_modules_per_context(results.similarity, cfg)
                if not results.phenotype_modules.empty:
                    stage.tables["context_phenotype_modules"] = results.phenotype_modules

    stage.results = results
    stage.notes.extend(results.notes)

    if not stage.ran:
        stage.status = "skipped"
        stage.status_note = (
            "no identity met the minimum cell and control requirements "
            f"(min_cells={ccfg.min_cells}, min_control_cells={ccfg.min_control_cells})"
        )
        return stage

    if registry is not None:
        context_plots.make_all(results, cfg, registry)

    n_ctx = results.distance["cell_type"].nunique() if not results.distance.empty else 0
    stage.status_note = (
        f"{len(results.distance)} (target, cell type) distance tests across {n_ctx} identities"
        + (f"; {len(results.ps)} PS rows" if not results.ps.empty else "")
        + (f"; {len(results.lochness)} lochNESS rows" if not results.lochness.empty else "")
        + (
            f"; {len(results.ps_split_half)} split-half PS rows"
            if not results.ps_split_half.empty
            else ""
        )
    )
    logger.info("Context-specific scoring: %s", stage.status_note)
    return stage
