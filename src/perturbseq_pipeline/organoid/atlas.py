"""Integrated organoid perturbation atlas.

Every preceding stage answers one question about a perturbation. This module
joins those answers into one table per (target) and one per (target, cell type),
so a perturbation can be read across all of its measured dimensions at once.

Two design rules
----------------

**Dimensions stay separate.** There is no single composite "perturbation score".
Transcriptional magnitude, compositional change, developmental shift and
phenotypic distance are genuinely different quantities; collapsing them into one
number would hide which of them actually moved. If a normalised summary is ever
added it must come with its own calibration and validation.

**Missingness is explicit.** A value that could not be computed is `NaN` with a
companion ``*_status`` column saying why — "not testable", "stage disabled",
"below threshold". An absent measurement is never written as zero, because zero
means "measured, no effect" and the difference matters for anything downstream,
especially model training.

Machine-readable output
-----------------------
The feature matrix is numeric, one row per (target, cell type), with the
experimental-unit composition retained alongside it so a downstream split can be
made leakage-free (grouping by unit rather than by cell).
"""

from __future__ import annotations

import json
import logging
from dataclasses import dataclass, field
from typing import Dict, List, Optional

import numpy as np
import pandas as pd

from ..config import Config

logger = logging.getLogger(__name__)

#: Status values used by every ``*_status`` column.
STATUS_OK = "measured"
STATUS_NOT_TESTABLE = "not testable"
STATUS_DISABLED = "stage disabled"
STATUS_MISSING = "not reported by the stage"
STATUS_FAILED = "stage failed"

#: Which stage owns each atlas column, so an absent value can say *why* it is
#: absent instead of defaulting to "stage disabled".
_COLUMN_STAGE = {
    "transcriptional_magnitude": "cell_type",
    "target_transcript_log2fc": "cell_type",
    "n_de_genes_replicate_level": "replicate",
    "energy_distance": "context_scores",
    "mmd": "context_scores",
    "ps_score": "context_scores",
    "lochness": "context_scores",
    "clr_difference": "organoid",
    "pseudotime_shift": "trajectory",
    "max_abs_program_response": "regulatory",
}


@dataclass
class AtlasResults:
    """The integrated atlas and its machine-readable form."""

    #: One row per (target, cell type), all dimensions joined.
    by_cell_type: pd.DataFrame = field(default_factory=pd.DataFrame)
    #: One row per target, aggregated across identities.
    by_target: pd.DataFrame = field(default_factory=pd.DataFrame)
    #: Numeric feature matrix for downstream modelling.
    features: pd.DataFrame = field(default_factory=pd.DataFrame)
    #: Which experimental units support each row (for leakage-free splits).
    unit_support: pd.DataFrame = field(default_factory=pd.DataFrame)
    #: Per dimension: whether it contributed, and why not.
    dimensions: pd.DataFrame = field(default_factory=pd.DataFrame)
    notes: List[str] = field(default_factory=list)

    @property
    def ran(self) -> bool:
        return not self.by_cell_type.empty or not self.by_target.empty


def _safe(frame: Optional[pd.DataFrame], *cols: str) -> Optional[pd.DataFrame]:
    if frame is None or frame.empty:
        return None
    missing = [c for c in cols if c not in frame.columns]
    if missing:
        return None
    return frame


def _absent_reason(stage: Optional[str], stage_status: Optional[Dict[str, str]]) -> str:
    """Why a dimension is absent — the distinction the atlas exists to preserve.

    A stage that was switched off and a stage that ran and found nothing
    testable are different facts, and recording both as "stage disabled" is
    exactly the conflation this table is meant to prevent.
    """
    status = (stage_status or {}).get(stage) if stage else None
    if status == "disabled":
        return STATUS_DISABLED
    if status == "skipped":
        return STATUS_NOT_TESTABLE
    if status == "failed":
        return STATUS_FAILED
    if status == "completed":
        return STATUS_MISSING
    return STATUS_DISABLED


def _merge(base: pd.DataFrame, extra: Optional[pd.DataFrame], keys: List[str], label: str,
           dimensions: List[dict], *, stage: Optional[str] = None,
           stage_status: Optional[Dict[str, str]] = None) -> pd.DataFrame:
    """Left-join one dimension, recording whether it contributed and why not."""
    if extra is None or extra.empty:
        dimensions.append(
            {
                "dimension": label,
                "contributed": False,
                "reason": _absent_reason(stage, stage_status),
                "n_rows": 0,
            }
        )
        return base
    merged = base.merge(extra, on=keys, how="left")
    n = int(extra.shape[0])
    dimensions.append({"dimension": label, "contributed": True, "reason": STATUS_OK, "n_rows": n})
    return merged


def build_atlas(
    cfg: Config,
    *,
    cell_type_summary: Optional[pd.DataFrame] = None,
    cell_type_target_expression: Optional[pd.DataFrame] = None,
    replicate_results: Optional[pd.DataFrame] = None,
    replicate_comparison: Optional[pd.DataFrame] = None,
    context_distance: Optional[pd.DataFrame] = None,
    context_ps: Optional[pd.DataFrame] = None,
    context_lochness: Optional[pd.DataFrame] = None,
    abundance: Optional[pd.DataFrame] = None,
    phenotype_split: Optional[pd.DataFrame] = None,
    trajectory_shifts: Optional[pd.DataFrame] = None,
    program_activity: Optional[pd.DataFrame] = None,
    composition_per_unit: Optional[pd.DataFrame] = None,
    perturbation_meta: Optional[pd.DataFrame] = None,
    stage_status: Optional[Dict[str, str]] = None,
) -> AtlasResults:
    """Join every available dimension into the atlas.

    ``stage_status`` maps a contributing stage name to the status the pipeline
    gave it ("completed", "skipped", "disabled", "failed"). It is what lets an
    absent dimension be recorded as *not testable* rather than *stage disabled*:
    a stage that ran and found nothing testable is not a stage that was off.
    """
    acfg = cfg.atlas
    out = AtlasResults()
    dimensions: List[dict] = []
    keys = ["target_gene", "cell_type"]

    # The index is the union of every (target, cell type) any stage reported.
    frames = [
        f[keys]
        for f in (
            _safe(cell_type_summary, *keys),
            _safe(context_distance, *keys),
            _safe(abundance, *keys),
            _safe(program_activity, *keys),
        )
        if f is not None
    ]
    if not frames:
        out.notes.append("no stage produced a (target, cell type) table; the atlas has nothing to join")
        out.dimensions = pd.DataFrame(dimensions)
        return out
    base = pd.concat(frames, ignore_index=True).drop_duplicates().reset_index(drop=True)

    # --- transcriptional -----------------------------------------------------
    ct = _safe(cell_type_summary, *keys, "effect_magnitude", "n_genes_fdr_sig")
    if ct is not None:
        ct = ct[keys + ["n_perturbed", "n_control", "effect_magnitude", "n_genes_fdr_sig"]].rename(
            columns={
                "effect_magnitude": "transcriptional_magnitude",
                "n_genes_fdr_sig": "n_de_genes_cell_level",
                "n_perturbed": "n_cells",
                "n_control": "n_control_cells",
            }
        )
    base = _merge(base, ct, keys, "transcriptional (cell-type stage)", dimensions,
                  stage="cell_type", stage_status=stage_status)

    te = _safe(cell_type_target_expression, *keys, "log2fc")
    if te is not None:
        te = te[keys + ["log2fc"]].rename(columns={"log2fc": "target_transcript_log2fc"})
    base = _merge(base, te, keys, "target transcript", dimensions,
                  stage="cell_type", stage_status=stage_status)

    # --- replicate-aware -----------------------------------------------------
    rep = _safe(replicate_results, *keys, "fdr")
    if rep is not None:
        agg = (
            rep.assign(_sig=rep["fdr"] < cfg.replicate.fdr_alpha)
            .groupby(keys, observed=True)
            .agg(
                n_de_genes_replicate_level=("_sig", "sum"),
                n_units=("n_units", "max"),
                max_abs_log2fc_replicate=("log2fc", lambda s: float(np.nanmax(np.abs(s))) if len(s) else np.nan),
            )
            .reset_index()
        )
    else:
        agg = None
    base = _merge(base, agg, keys, "replicate-aware DE", dimensions,
                  stage="replicate", stage_status=stage_status)

    cmp_ = _safe(replicate_comparison, *keys, "verdict")
    if cmp_ is not None:
        cmp_ = cmp_[keys + ["verdict", "replicate_testable"]].rename(
            columns={"verdict": "reproducibility_verdict"}
        )
    base = _merge(base, cmp_, keys, "reproducibility verdict", dimensions,
                  stage="replicate", stage_status=stage_status)

    # --- phenotypic distance -------------------------------------------------
    dist = _safe(context_distance, *keys, "energy_distance")
    if dist is not None:
        cols = keys + ["energy_distance", "fdr"]
        if "mmd" in dist.columns:
            cols.insert(-1, "mmd")
        dist = dist[cols].rename(columns={"fdr": "energy_distance_fdr"})
    base = _merge(base, dist, keys, "energy distance / MMD", dimensions,
                  stage="context_scores", stage_status=stage_status)

    ps = _safe(context_ps, *keys)
    if ps is not None:
        value_col = next((c for c in ("ps_score", "mean_ps", "ps") if c in ps.columns), None)
        ps = ps[keys + [value_col]].rename(columns={value_col: "ps_score"}) if value_col else None
    base = _merge(base, ps, keys, "PS score", dimensions,
                  stage="context_scores", stage_status=stage_status)

    loch = _safe(context_lochness, *keys)
    if loch is not None:
        value_col = next(
            (c for c in ("mean_lochness_in_own_cells", "mean_lochness_all_cells", "max_lochness") if c in loch.columns),
            None,
        )
        loch = loch[keys + [value_col]].rename(columns={value_col: "lochness"}) if value_col else None
    base = _merge(base, loch, keys, "lochNESS", dimensions,
                  stage="context_scores", stage_status=stage_status)

    # --- compositional -------------------------------------------------------
    ab = _safe(abundance, *keys, "clr_difference")
    if ab is not None:
        ab = ab[keys + ["clr_difference", "fdr_per_unit", "fdr_cmh", "n_units_paired", "testable"]].rename(
            columns={"testable": "abundance_testable"}
        )
    base = _merge(base, ab, keys, "differential abundance", dimensions,
                  stage="organoid", stage_status=stage_status)

    # --- developmental -------------------------------------------------------
    traj = _safe(trajectory_shifts, "target_gene", "median_shift")
    if traj is not None:
        cols = ["target_gene", "median_shift", "fdr_cell_level"]
        if "median_shift_per_unit" in traj.columns:
            cols.append("median_shift_per_unit")
        traj = traj[cols].rename(columns={"median_shift": "pseudotime_shift"})
        traj = traj.groupby("target_gene", as_index=False).first()
    # Trajectory is per target, not per cell type: joined on target only.
    if traj is not None:
        base = base.merge(traj, on="target_gene", how="left")
        dimensions.append(
            {"dimension": "developmental shift", "contributed": True, "reason": STATUS_OK, "n_rows": len(traj)}
        )
    else:
        dimensions.append(
            {
                "dimension": "developmental shift",
                "contributed": False,
                "reason": _absent_reason("trajectory", stage_status),
                "n_rows": 0,
            }
        )

    # --- regulatory ----------------------------------------------------------
    prog = _safe(program_activity, *keys, "activity_difference")
    if prog is not None:
        prog = (
            prog.groupby(keys, observed=True)
            .agg(
                max_abs_program_response=("activity_difference", lambda s: float(np.nanmax(np.abs(s)))),
                n_programs_tested=("program", "nunique"),
            )
            .reset_index()
        )
    base = _merge(base, prog, keys, "regulatory programs", dimensions,
                  stage="regulatory", stage_status=stage_status)

    # --- explicit missingness ------------------------------------------------
    numeric_dims = [
        "transcriptional_magnitude",
        "target_transcript_log2fc",
        "n_de_genes_replicate_level",
        "energy_distance",
        "mmd",
        "ps_score",
        "lochness",
        "clr_difference",
        "pseudotime_shift",
        "max_abs_program_response",
    ]
    for col in numeric_dims:
        status_col = f"{col}_status"
        if col not in base.columns:
            base[col] = np.nan
            base[status_col] = _absent_reason(_COLUMN_STAGE.get(col), stage_status)
        else:
            base[status_col] = np.where(base[col].notna(), STATUS_OK, STATUS_MISSING)
    # A contrast the replicate stage declared untestable is 'not testable',
    # which is different from 'measured as zero'.
    if "replicate_testable" in base.columns:
        untestable = base["replicate_testable"] == False  # noqa: E712 - NaN must stay NaN
        base.loc[untestable, "n_de_genes_replicate_level_status"] = STATUS_NOT_TESTABLE
    if "abundance_testable" in base.columns:
        base.loc[base["abundance_testable"] == False, "clr_difference_status"] = STATUS_NOT_TESTABLE  # noqa: E712

    out.by_cell_type = base.sort_values(keys).reset_index(drop=True)
    out.dimensions = pd.DataFrame(dimensions)

    # --- per-target rollup ---------------------------------------------------
    agg_spec: Dict[str, tuple] = {"n_cell_types": ("cell_type", "nunique")}
    for col in numeric_dims:
        if base[col].notna().any():
            agg_spec[f"mean_{col}"] = (col, "mean")
            agg_spec[f"max_abs_{col}"] = (col, lambda s: float(np.nanmax(np.abs(s))) if s.notna().any() else np.nan)
    by_target = base.groupby("target_gene", observed=True).agg(**agg_spec).reset_index()
    if phenotype_split is not None and not phenotype_split.empty:
        keep = [c for c in ("target_gene", "compositional_magnitude", "phenotype_class") if c in phenotype_split.columns]
        by_target = by_target.merge(phenotype_split[keep], on="target_gene", how="left")
    if perturbation_meta is not None and not perturbation_meta.empty and "target_gene" in perturbation_meta.columns:
        extra = [c for c in perturbation_meta.columns if c not in by_target.columns and c != "target_gene"]
        by_target = by_target.merge(perturbation_meta[["target_gene"] + extra[:12]], on="target_gene", how="left")
    out.by_target = by_target.sort_values("target_gene").reset_index(drop=True)

    # --- machine-readable features ------------------------------------------
    feature_cols = [c for c in numeric_dims if base[c].notna().any()]
    features = base[keys + feature_cols].copy()
    for col in feature_cols:
        features[f"{col}_is_missing"] = base[col].isna().astype(int)
    out.features = features

    if composition_per_unit is not None and not composition_per_unit.empty:
        cols = [c for c in ("target_gene", "experimental_unit", "n_cells_in_group") if c in composition_per_unit.columns]
        if len(cols) >= 2:
            out.unit_support = (
                composition_per_unit[cols].drop_duplicates().sort_values(cols[:2]).reset_index(drop=True)
            )

    out.notes.append(
        "Dimensions are kept separate on purpose: no single composite score is produced, because "
        "transcriptional, compositional, developmental and distance phenotypes are different "
        "quantities and collapsing them would hide which one moved."
    )
    out.notes.append(
        "Missing values are NaN with a companion *_status column ('not testable', 'stage disabled', "
        "'not reported'). A measurement that was never made is never written as zero."
    )
    if not out.unit_support.empty:
        out.notes.append(
            "unit_support lists the experimental units behind each target, so a downstream split can "
            "group by unit and stay leakage-free; splitting by cell would leak."
        )
    logger.info(
        "Atlas: %d (target, cell type) rows, %d targets, %d dimensions contributing",
        len(out.by_cell_type),
        len(out.by_target),
        int(out.dimensions["contributed"].sum()) if not out.dimensions.empty else 0,
    )
    return out
