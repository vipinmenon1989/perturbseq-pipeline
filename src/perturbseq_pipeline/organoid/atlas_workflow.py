"""Driver for the integrated atlas stage.

Gathers whatever the earlier stages produced and joins it. It never fails
because a stage is missing: an absent dimension is recorded as not contributing.
"""

from __future__ import annotations

import json
import logging
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional

import pandas as pd

from ..config import Config
from ..plots import FigureRegistry
from . import atlas_plots
from .atlas import AtlasResults, build_atlas

logger = logging.getLogger(__name__)


@dataclass
class AtlasStage:
    results: Optional[AtlasResults] = None
    tables: Dict[str, pd.DataFrame] = field(default_factory=dict)
    notes: List[str] = field(default_factory=list)
    status: str = "completed"
    status_note: str = ""

    @property
    def ran(self) -> bool:
        return self.results is not None and self.results.ran


def _table(stage, name: str) -> Optional[pd.DataFrame]:
    """Fetch a named table from a stage object, if it ran."""
    if stage is None:
        return None
    tables = getattr(stage, "tables", None)
    if not tables:
        return None
    frame = tables.get(name)
    return frame if frame is not None and not frame.empty else None


def _status(stage_obj, enabled: bool) -> str:
    """The status the pipeline gave a stage, as the atlas needs to read it."""
    if not enabled:
        return "disabled"
    if stage_obj is None:
        return "disabled"
    return str(getattr(stage_obj, "status", "completed") or "completed")


def run_atlas_stage(
    cfg: Config,
    registry: Optional[FigureRegistry] = None,
    *,
    cell_type_stage=None,
    replicate_stage=None,
    context_stage=None,
    organoid_stage=None,
    development_stage=None,
    perturbation_meta: Optional[pd.DataFrame] = None,
) -> AtlasStage:
    """Join every available dimension into the integrated atlas."""
    stage = AtlasStage()
    # The real status of each contributing stage, so a dimension that is absent
    # because its stage found nothing testable is not recorded as "disabled".
    stage_status = {
        "cell_type": _status(cell_type_stage, cfg.cell_type.enabled),
        "replicate": _status(replicate_stage, cfg.replicate.enabled),
        "context_scores": _status(context_stage, cfg.context_scores.enabled),
        "organoid": _status(organoid_stage, cfg.organoid.enabled),
        "trajectory": _status(development_stage, cfg.trajectory.enabled),
        "regulatory": _status(development_stage, cfg.regulatory.enabled),
    }
    results = build_atlas(
        cfg,
        stage_status=stage_status,
        cell_type_summary=_table(cell_type_stage, "cell_type_summary"),
        cell_type_target_expression=_table(cell_type_stage, "cell_type_target_expression"),
        replicate_results=_table(replicate_stage, "replicate_differential"),
        replicate_comparison=_table(replicate_stage, "replicate_vs_cell_level"),
        context_distance=_table(context_stage, "context_distance"),
        context_ps=_table(context_stage, "context_ps_score"),
        context_lochness=_table(context_stage, "context_lochness"),
        abundance=_table(organoid_stage, "organoid_differential_abundance"),
        phenotype_split=_table(organoid_stage, "organoid_phenotype_split"),
        composition_per_unit=_table(organoid_stage, "organoid_composition_per_unit"),
        trajectory_shifts=_table(development_stage, "trajectory_shifts"),
        program_activity=_table(development_stage, "regulatory_program_activity"),
        perturbation_meta=perturbation_meta,
    )
    stage.results = results
    stage.notes.extend(results.notes)

    if not results.ran:
        stage.status = "skipped"
        stage.status_note = results.notes[-1] if results.notes else "no stage produced a joinable table"
        return stage

    stage.tables["atlas_by_cell_type"] = results.by_cell_type
    stage.tables["atlas_by_target"] = results.by_target
    stage.tables["atlas_dimensions"] = results.dimensions
    if not results.features.empty:
        stage.tables["atlas_features_ml"] = results.features
    if not results.unit_support.empty:
        stage.tables["atlas_unit_support"] = results.unit_support

    if registry is not None:
        atlas_plots.make_all(results, cfg, registry)

    n_dims = int(results.dimensions["contributed"].sum())
    stage.status_note = (
        f"{len(results.by_cell_type)} (target, cell type) rows over {len(results.by_target)} targets; "
        f"{n_dims} of {len(results.dimensions)} dimensions contributed"
    )
    logger.info("Integrated atlas: %s", stage.status_note)
    return stage


def write_atlas_artifacts(stage: AtlasStage, outdir: Path, cfg: Config) -> Dict[str, str]:
    """Write the machine-readable artefacts next to the tables."""
    if not stage.ran:
        return {}
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    written: Dict[str, str] = {}
    results = stage.results

    schema = {
        "description": (
            "Integrated organoid perturbation atlas. One row per (target_gene, cell_type). "
            "Dimensions are deliberately NOT collapsed into a composite score."
        ),
        "missingness": (
            "NaN means not measured. Every numeric dimension has a companion <name>_status column "
            "with one of: measured, not testable, stage disabled, not reported by the stage. "
            "A measurement that was never made is never encoded as zero."
        ),
        "leakage": (
            "atlas_unit_support.csv lists the experimental units behind each target. Group by "
            "experimental_unit when splitting for model training; splitting by cell leaks, because "
            "cells of one unit are not independent."
        ),
        "dimensions": results.dimensions.to_dict(orient="records"),
        "n_rows": int(len(results.by_cell_type)),
        "n_targets": int(len(results.by_target)),
        "feature_columns": [c for c in results.features.columns if not c.endswith("_is_missing")],
    }
    path = outdir / "atlas_schema.json"
    path.write_text(json.dumps(schema, indent=2, default=str))
    written["Atlas schema"] = str(path)
    return written
