"""Driver for the organoid stage."""

from __future__ import annotations

import logging
from dataclasses import dataclass, field
from typing import Dict, List, Optional

import anndata as ad
import pandas as pd

from ..config import Config
from ..plots import FigureRegistry
from . import plots as organoid_plots
from .composition import (
    CompositionResults,
    cell_type_quality_summary,
    compositional_distance,
    differential_abundance,
    pool_composition,
    separate_composition_and_expression,
)
from .design import NOT_SUPPORTED, OrganoidDesign, resolve_organoid_design

logger = logging.getLogger(__name__)


@dataclass
class OrganoidStage:
    design: Optional[OrganoidDesign] = None
    results: Optional[CompositionResults] = None
    quality: pd.DataFrame = field(default_factory=pd.DataFrame)
    tables: Dict[str, pd.DataFrame] = field(default_factory=dict)
    notes: List[str] = field(default_factory=list)
    status: str = "completed"
    status_note: str = ""

    @property
    def ran(self) -> bool:
        return self.results is not None and self.results.ran


def run_organoid_stage(
    expr: ad.AnnData,
    cfg: Config,
    registry: Optional[FigureRegistry] = None,
    *,
    cell_type_labels: Optional[pd.Series] = None,
    expression_summary: Optional[pd.DataFrame] = None,
) -> OrganoidStage:
    """Resolve the design, then run only what the design supports."""
    stage = OrganoidStage()
    design = resolve_organoid_design(expr, cfg)
    stage.design = design
    stage.notes.extend(design.notes)
    stage.tables["organoid_feasibility"] = design.table()

    # Unsupported analyses are named explicitly so the report can show them.
    unsupported = [v for v in design.verdicts if v.verdict == NOT_SUPPORTED]
    for verdict in unsupported:
        stage.notes.append(
            f"{verdict.analysis}: NOT SUPPORTED — {verdict.reason}"
            + (f" Missing: {verdict.missing}." if verdict.missing else "")
        )

    if cell_type_labels is None:
        stage.status = "skipped"
        stage.status_note = "organoid mode needs cell identities; run with --organoid (which implies --cell-type)"
        return stage
    if not design.pool_column:
        stage.status = "skipped"
        stage.status_note = (
            "no usable experimental-unit column: set organoid.design.pool_column (or organoid_column) "
            "to a complete obs column"
        )
        return stage

    results = CompositionResults()
    results.composition = pool_composition(expr, design, cell_type_labels)
    if not results.composition.empty:
        stage.tables["organoid_composition"] = results.composition

    if cfg.organoid.differential_abundance and design.supports("differential_abundance"):
        results.abundance, results.per_unit, notes = differential_abundance(expr, design, cell_type_labels, cfg)
        results.notes.extend(notes)
        if not results.abundance.empty:
            stage.tables["organoid_differential_abundance"] = results.abundance
        if not results.per_unit.empty:
            stage.tables["organoid_composition_per_unit"] = results.per_unit
    elif cfg.organoid.differential_abundance:
        verdict = design.verdict_for("differential_abundance")
        results.notes.append(
            f"Differential abundance not computed: {verdict.reason if verdict else 'design does not support it'}"
        )

    if cfg.organoid.compositional_distance and not results.per_unit.empty:
        results.distance = compositional_distance(results.per_unit, cfg)
        if not results.distance.empty:
            stage.tables["organoid_compositional_distance"] = results.distance

    if cfg.organoid.phenotype_split and not results.abundance.empty:
        results.phenotype_split = separate_composition_and_expression(results.abundance, expression_summary, cfg)
        if not results.phenotype_split.empty:
            stage.tables["organoid_phenotype_split"] = results.phenotype_split

    if cfg.organoid.quality_summary:
        stage.quality = cell_type_quality_summary(expr, design, cell_type_labels, cfg)
        if not stage.quality.empty:
            stage.tables["organoid_quality_by_unit"] = stage.quality

    stage.results = results
    stage.notes.extend(results.notes)

    if not stage.ran:
        stage.status = "skipped"
        stage.status_note = (
            "no differential-abundance result: "
            + (results.notes[-1] if results.notes else "no testable (target, cell type) combination")
        )
        return stage

    if registry is not None:
        organoid_plots.make_all(stage, cfg, registry)

    n_testable = int(results.abundance["testable"].sum())
    stage.status_note = (
        f"{design.kind} design over {design.n_pools} units; "
        f"{n_testable} of {len(results.abundance)} (target, cell type) combinations testable; "
        f"{len(unsupported)} analyses unsupported by this design"
    )
    logger.info("Organoid analysis: %s", stage.status_note)
    return stage
