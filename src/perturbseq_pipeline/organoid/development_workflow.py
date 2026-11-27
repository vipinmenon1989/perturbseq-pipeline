"""Driver for the developmental-trajectory and regulatory-program stages."""

from __future__ import annotations

import logging
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple

import anndata as ad
import numpy as np
import pandas as pd

from ..config import Config
from ..plots import FigureRegistry
from . import development_plots
from .regulatory import (
    RegulatoryResults,
    discover_programs,
    ligand_receptor_coexpression,
    program_activity,
    program_conservation,
)
from .trajectory import (
    TrajectoryResults,
    compute_pseudotime,
    maturation_programs,
    pseudotime_occupancy,
    pseudotime_shifts,
)

logger = logging.getLogger(__name__)


@dataclass
class DevelopmentStage:
    trajectory: Optional[TrajectoryResults] = None
    regulatory: Optional[RegulatoryResults] = None
    tables: Dict[str, pd.DataFrame] = field(default_factory=dict)
    notes: List[str] = field(default_factory=list)
    trajectory_status: str = "disabled"
    trajectory_note: str = ""
    regulatory_status: str = "disabled"
    regulatory_note: str = ""

    @property
    def trajectory_ran(self) -> bool:
        return self.trajectory is not None and self.trajectory.ran

    @property
    def regulatory_ran(self) -> bool:
        return self.regulatory is not None and self.regulatory.ran


def _trajectory_labels(adata: ad.AnnData, cfg: Config) -> Optional[pd.Series]:
    col = cfg.trajectory.trajectory_column
    if not col:
        return None
    if col not in adata.obs.columns:
        logger.warning("trajectory.trajectory_column=%r is not an obs column; using one trajectory", col)
        return None
    return pd.Series(adata.obs[col].astype(str).values, index=adata.obs_names)


def run_trajectory_stage(
    expr: ad.AnnData,
    cfg: Config,
    registry: Optional[FigureRegistry] = None,
    *,
    cell_type_labels: Optional[pd.Series] = None,
    units: Optional[pd.Series] = None,
) -> Tuple[TrajectoryResults, str, str, Dict[str, pd.DataFrame]]:
    """Pseudotime per trajectory, then perturbation-associated shifts along it."""
    results = TrajectoryResults()
    tables: Dict[str, pd.DataFrame] = {}
    labels = (
        cell_type_labels
        if cell_type_labels is not None
        else pd.Series(["all"] * expr.n_obs, index=expr.obs_names)
    )
    traj_labels = _trajectory_labels(expr, cfg)

    # Pseudotime is obtained per trajectory so that separately fitted
    # trajectories are never placed on a shared scale.
    groups = sorted(traj_labels.unique()) if traj_labels is not None else ["all"]
    combined = pd.Series(np.nan, index=expr.obs_names)
    provenance_rows = []
    sources = set()
    for group in groups:
        mask = (
            (traj_labels == group).to_numpy()
            if traj_labels is not None
            else np.ones(expr.n_obs, dtype=bool)
        )
        values, source, notes = compute_pseudotime(expr, cfg, labels, trajectory_mask=mask, label=str(group))
        results.notes.extend(notes)
        if values is None:
            provenance_rows.append(
                {"trajectory": group, "source": "none", "n_cells": int(mask.sum()), "n_with_pseudotime": 0}
            )
            continue
        sources.add(source)
        covered = values.notna().to_numpy() & mask
        combined[covered] = values[covered]
        provenance_rows.append(
            {
                "trajectory": group,
                "source": source,
                "n_cells": int(mask.sum()),
                "n_with_pseudotime": int(covered.sum()),
            }
        )
    results.provenance = pd.DataFrame(provenance_rows)
    tables["trajectory_provenance"] = results.provenance
    results.pseudotime = combined
    results.source = "+".join(sorted(sources)) if sources else ""

    if not np.isfinite(combined.to_numpy(dtype=float)).any():
        return results, "skipped", (results.notes[-1] if results.notes else "no pseudotime available"), tables

    results.shifts = pseudotime_shifts(expr, cfg, combined, trajectory_labels=traj_labels, units=units)
    if not results.shifts.empty:
        tables["trajectory_shifts"] = results.shifts
    results.occupancy = pseudotime_occupancy(expr, cfg, combined, trajectory_labels=traj_labels)
    if not results.occupancy.empty:
        tables["trajectory_occupancy"] = results.occupancy
    if cfg.trajectory.maturation_programs:
        results.maturation_programs = maturation_programs(expr, cfg, combined, trajectory_labels=traj_labels)
        if not results.maturation_programs.empty:
            tables["trajectory_maturation_programs"] = results.maturation_programs

    results.notes.append(
        "Pseudotime is an ordering, not a lineage: it does not show which cell came from which. "
        "Lineage tracing requires heritable barcodes and is reported separately as unsupported "
        "when they are absent."
    )
    if results.shifts.empty:
        return results, "skipped", "no target had enough cells on a trajectory with controls", tables

    n_sig = int((results.shifts["fdr_cell_level"] < cfg.trajectory.fdr_alpha).sum())
    note = (
        f"pseudotime from {results.source or 'none'} over "
        f"{int(results.provenance['n_with_pseudotime'].sum()):,} cells; "
        f"{len(results.shifts)} target x trajectory shifts, {n_sig} at cell-level FDR"
    )
    if "fdr_per_unit" in results.shifts.columns:
        n_rep = int((results.shifts["fdr_per_unit"] < cfg.trajectory.fdr_alpha).sum())
        note += f", {n_rep} at replicate level"
    return results, "completed", note, tables


def run_regulatory_stage(
    expr: ad.AnnData,
    cfg: Config,
    registry: Optional[FigureRegistry] = None,
    *,
    cell_type_labels: Optional[pd.Series] = None,
    units: Optional[pd.Series] = None,
) -> Tuple[RegulatoryResults, str, str, Dict[str, pd.DataFrame]]:
    """Per-identity co-regulated programs, their response, and their conservation."""
    results = RegulatoryResults()
    tables: Dict[str, pd.DataFrame] = {}
    if cell_type_labels is None:
        return results, "skipped", "regulatory programs need cell identities", tables

    results.programs, notes = discover_programs(expr, cfg, cell_type_labels)
    results.notes.extend(notes)
    if results.programs.empty:
        return results, "skipped", notes[-1] if notes else "no programs could be defined", tables
    tables["regulatory_programs"] = results.programs

    results.activity = program_activity(expr, cfg, cell_type_labels, results.programs, units=units)
    if not results.activity.empty:
        tables["regulatory_program_activity"] = results.activity
    results.conservation = program_conservation(results.programs, cfg)
    if not results.conservation.empty:
        tables["regulatory_program_conservation"] = results.conservation
        n_cons = int((results.conservation["classification"] == "conserved across identities").sum())
        results.notes.append(
            f"{n_cons} of {len(results.conservation)} programs recur in another identity "
            f"(Jaccard >= {cfg.regulatory.conserved_jaccard}); the rest are specific to one."
        )

    if cfg.regulatory.communication:
        pairs = []
        for item in cfg.regulatory.ligand_receptor_pairs:
            if ":" in str(item):
                ligand, receptor = str(item).split(":", 1)
                pairs.append((ligand.strip(), receptor.strip()))
        results.communication, comm_notes = ligand_receptor_coexpression(expr, cfg, cell_type_labels, pairs)
        results.notes.extend(comm_notes)
        if not results.communication.empty:
            tables["regulatory_communication_exploratory"] = results.communication

    n_sig = (
        int((results.activity["fdr_cell_level"] < cfg.regulatory.fdr_alpha).sum())
        if not results.activity.empty
        else 0
    )
    note = (
        f"{len(results.programs)} programs across {results.programs['cell_type'].nunique()} identities; "
        f"{len(results.activity)} target x program tests, {n_sig} at cell-level FDR"
    )
    return results, "completed", note, tables


def run_development_stage(
    expr: ad.AnnData,
    cfg: Config,
    registry: Optional[FigureRegistry] = None,
    *,
    cell_type_labels: Optional[pd.Series] = None,
    units: Optional[pd.Series] = None,
) -> DevelopmentStage:
    """Run whichever of the two stages is enabled."""
    stage = DevelopmentStage()
    if cfg.trajectory.enabled:
        results, status, note, tables = run_trajectory_stage(
            expr, cfg, registry, cell_type_labels=cell_type_labels, units=units
        )
        stage.trajectory = results
        stage.trajectory_status = status
        stage.trajectory_note = note
        stage.tables.update(tables)
        stage.notes.extend(results.notes)
    if cfg.regulatory.enabled:
        results, status, note, tables = run_regulatory_stage(
            expr, cfg, registry, cell_type_labels=cell_type_labels, units=units
        )
        stage.regulatory = results
        stage.regulatory_status = status
        stage.regulatory_note = note
        stage.tables.update(tables)
        stage.notes.extend(results.notes)
    if registry is not None and (stage.trajectory_ran or stage.regulatory_ran):
        development_plots.make_all(stage, cfg, registry)
    return stage
