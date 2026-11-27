"""Driver for the cell-type stage.

One entry point, :func:`run_cell_type_stage`, so the CLI stays thin and the
same code path is used from notebooks. It returns a result object plus the
tables and figures the report consumes; it never mutates an existing analysis.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field
from typing import Dict, List, Optional

import anndata as ad
import pandas as pd

from ..config import Config
from ..guides import CLASS_NTC, OBS_CLASS, OBS_GUIDE, OBS_TARGET
from ..plots import FigureRegistry
from . import plots as ct_plots
from .annotation import marker_reference_summary, read_marker_reference
from .metadata import (
    OBS_CELL_TYPE,
    CellTypeContext,
    ExperimentalUnits,
    annotation_coverage,
    resolve_cell_types,
    resolve_experimental_units,
)
from .perturbation import CellTypeResults, context_specificity, test_within_cell_type

logger = logging.getLogger(__name__)


@dataclass
class CellTypeStage:
    """What the cell-type stage produced."""

    context: Optional[CellTypeContext] = None
    units: Optional[ExperimentalUnits] = None
    results: Optional[CellTypeResults] = None
    specificity: pd.DataFrame = field(default_factory=pd.DataFrame)
    marker_summary: pd.DataFrame = field(default_factory=pd.DataFrame)
    tables: Dict[str, pd.DataFrame] = field(default_factory=dict)
    notes: List[str] = field(default_factory=list)
    status: str = "completed"
    status_note: str = ""

    @property
    def ran(self) -> bool:
        return self.results is not None and not self.results.summary.empty


def run_cell_type_stage(
    expr: ad.AnnData,
    cfg: Config,
    registry: Optional[FigureRegistry] = None,
    *,
    unit_fallback_columns=(),
) -> CellTypeStage:
    """Resolve identities, run the within-cell-type contrasts, draw the figures."""
    stage = CellTypeStage()
    ctx = resolve_cell_types(expr, cfg)
    stage.context = ctx
    stage.notes.extend(ctx.notes)

    units = resolve_experimental_units(expr, cfg, fallback_columns=unit_fallback_columns)
    stage.units = units
    stage.notes.extend(units.notes)

    markers = read_marker_reference(cfg.cell_type.annotation.markers)
    if markers:
        stage.marker_summary = marker_reference_summary(markers, expr.var_names)
        stage.tables["cell_type_marker_reference"] = stage.marker_summary

    if not ctx.categories:
        stage.status = "skipped"
        stage.status_note = "no annotated cells after resolving the identity source"
        logger.warning("Cell-type stage: %s", stage.status_note)
        return stage

    results = test_within_cell_type(expr, ctx, cfg, unit=units.units)
    results.coverage = annotation_coverage(expr, ctx, cfg)
    stage.results = results
    stage.notes.extend(results.notes)

    # Guide concordance is only meaningful with independently observed guides.
    if cfg.cell_type.guide_concordance and (results.guide_concordance is None or results.guide_concordance.empty):
        n_guides = (
            expr.obs[OBS_GUIDE].astype(str).groupby(expr.obs[OBS_TARGET].astype(str)).nunique()
            if OBS_GUIDE in expr.obs.columns
            else pd.Series(dtype=int)
        )
        if len(n_guides) and (n_guides <= 1).all():
            stage.notes.append(
                "Guide concordance was not computed: every target carries a single guide label, so there "
                "are no independent guides to compare. This is the expected state for designs whose guides "
                "are delivered as one cassette and cannot be resolved individually."
            )

    stage.specificity = context_specificity(results.summary)

    stage.tables.update(
        {
            "cell_type_summary": results.summary,
            "cell_type_differential": results.differential,
            "cell_type_representation": results.representation,
            "cell_type_coverage": results.coverage,
            "cell_type_skipped": results.skipped,
        }
    )
    if not results.representation_by_unit.empty:
        stage.tables["cell_type_representation_by_unit"] = results.representation_by_unit
    if not results.target_expression.empty:
        stage.tables["cell_type_target_expression"] = results.target_expression
    if not stage.specificity.empty:
        stage.tables["cell_type_context_specificity"] = stage.specificity
    if results.guide_concordance is not None and not results.guide_concordance.empty:
        stage.tables["cell_type_guide_concordance"] = results.guide_concordance

    if registry is not None:
        ct_plots.make_all(expr, ctx, results, stage.specificity, registry, cfg, markers=markers)

    n_types = results.summary["cell_type"].nunique() if not results.summary.empty else 0
    stage.status_note = (
        f"{len(results.summary)} contrasts across {n_types} identities "
        f"({ctx.n_annotated:,}/{len(ctx.labels):,} cells annotated); {len(results.skipped)} skipped"
    )
    if results.summary.empty:
        stage.status = "skipped"
        stage.status_note = (
            f"no testable contrast: every target x identity combination had fewer than "
            f"{cfg.cell_type.min_cells_per_group} perturbed or {cfg.cell_type.min_control_cells} control cells"
        )
    return stage
