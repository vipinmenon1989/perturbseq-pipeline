"""Organoid experimental design, and what it can and cannot support.

This module exists so that an unsupported analysis is **refused with a reason**
rather than approximated. The central rule:

    A pool of organoids is not an organoid.

If the experiment pooled several organoids before dissociation, per-organoid
heterogeneity is not recoverable, and no amount of processing recovers it. The
same applies to clonal analysis without clone barcodes and to lineage tracing
without lineage information. Each of those is declared ``NOT_SUPPORTED`` with
the missing requirement named, and the corresponding analysis does not run.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field
from typing import Dict, List, Optional

import anndata as ad
import numpy as np
import pandas as pd

from ..config import Config
from ..guides import CLASS_NTC, CLASS_TARGETING, OBS_CLASS, OBS_TARGET

logger = logging.getLogger(__name__)

#: Verdicts, matching the vocabulary used in the dataset feasibility reports.
SUPPORTED = "SUPPORTED"
SUPPORTED_WITH_CAVEATS = "SUPPORTED WITH CAVEATS"
EXPLORATORY_ONLY = "EXPLORATORY ONLY"
NOT_SUPPORTED = "NOT SUPPORTED"

#: Design kinds.
MOSAIC = "mosaic"
UNIFORM = "uniform"
UNKNOWN_DESIGN = "unknown"


@dataclass
class FeasibilityVerdict:
    """One analysis, and whether this dataset can support it."""

    analysis: str
    verdict: str
    reason: str = ""
    missing: str = ""
    available: str = ""

    def as_row(self) -> Dict[str, str]:
        return {
            "analysis": self.analysis,
            "verdict": self.verdict,
            "reason": self.reason,
            "missing_requirement": self.missing,
            "metadata_available": self.available,
        }


@dataclass
class OrganoidDesign:
    """What the experiment is, as far as the metadata can say."""

    #: 'mosaic' (perturbed and unperturbed cells share an organoid),
    #: 'uniform' (perturbation assigned per organoid/clone), or 'unknown'.
    kind: str = UNKNOWN_DESIGN
    #: Column naming the pool of organoids, if any.
    pool_column: str = ""
    #: Column naming an individual organoid, if any. Empty means not recoverable.
    organoid_column: str = ""
    #: Column naming a clone / lineage barcode, if any.
    clone_column: str = ""
    #: Batch column, if any.
    batch_column: str = ""
    n_pools: int = 0
    n_organoids: Optional[int] = None
    n_batches: int = 0
    #: Pools holding both perturbed and control cells.
    n_pools_with_controls: int = 0
    verdicts: List[FeasibilityVerdict] = field(default_factory=list)
    notes: List[str] = field(default_factory=list)

    @property
    def has_organoid_identity(self) -> bool:
        return bool(self.organoid_column)

    @property
    def has_clone_identity(self) -> bool:
        return bool(self.clone_column)

    def verdict_for(self, analysis: str) -> Optional[FeasibilityVerdict]:
        return next((v for v in self.verdicts if v.analysis == analysis), None)

    def supports(self, analysis: str) -> bool:
        v = self.verdict_for(analysis)
        return v is not None and v.verdict in (SUPPORTED, SUPPORTED_WITH_CAVEATS)

    def table(self) -> pd.DataFrame:
        return pd.DataFrame([v.as_row() for v in self.verdicts])


def _column_if_usable(adata: ad.AnnData, name: Optional[str], what: str, notes: List[str]) -> str:
    """A design column is usable only if it exists and is complete."""
    if not name:
        return ""
    if name not in adata.obs.columns:
        notes.append(f"{what}: obs[{name!r}] was configured but is not a column of this dataset.")
        return ""
    if adata.obs[name].isna().any():
        n = int(adata.obs[name].isna().sum())
        notes.append(
            f"{what}: obs[{name!r}] is missing for {n:,} cells, so it cannot identify the unit for "
            "every cell and was not used."
        )
        return ""
    return str(name)


def resolve_organoid_design(adata: ad.AnnData, cfg: Config) -> OrganoidDesign:
    """Read the design out of the configured columns, refusing to infer."""
    ocfg = cfg.organoid.design
    notes: List[str] = []
    design = OrganoidDesign()

    design.pool_column = _column_if_usable(adata, ocfg.pool_column, "pool", notes)
    design.organoid_column = _column_if_usable(adata, ocfg.organoid_column, "organoid", notes)
    design.clone_column = _column_if_usable(adata, ocfg.clone_column, "clone", notes)
    design.batch_column = _column_if_usable(adata, ocfg.batch_column, "batch", notes)

    if design.pool_column:
        design.n_pools = int(adata.obs[design.pool_column].nunique())
    if design.organoid_column:
        design.n_organoids = int(adata.obs[design.organoid_column].nunique())
    if design.batch_column:
        design.n_batches = int(adata.obs[design.batch_column].nunique())

    # Is an organoid column really distinct from the pool column, or a copy of it?
    if design.organoid_column and design.pool_column:
        per_pool = adata.obs.groupby(design.pool_column, observed=True)[design.organoid_column].nunique()
        if int(per_pool.max()) <= 1:
            notes.append(
                f"obs[{design.organoid_column!r}] has no more values than obs[{design.pool_column!r}] "
                "within any pool, so it does not identify individual organoids. It is NOT being used as "
                "an organoid identifier."
            )
            design.organoid_column = ""
            design.n_organoids = None

    # Mosaic or uniform? Decided from the data, not assumed.
    klass = adata.obs[OBS_CLASS].astype(str) if OBS_CLASS in adata.obs.columns else None
    unit_col = design.organoid_column or design.pool_column
    if klass is not None and unit_col:
        per_unit = adata.obs.assign(_k=klass.to_numpy()).groupby(unit_col, observed=True)["_k"]
        mixed = per_unit.apply(lambda s: (CLASS_NTC in set(s)) and (CLASS_TARGETING in set(s)))
        design.n_pools_with_controls = int(mixed.sum())
        if mixed.mean() >= 0.5:
            design.kind = MOSAIC
            notes.append(
                f"{int(mixed.sum())} of {len(mixed)} units contain both perturbed and control cells: "
                "treated as a mosaic design, so within-unit contrasts are available."
            )
        elif design.n_pools_with_controls == 0:
            design.kind = UNIFORM
            notes.append(
                "No unit contains both perturbed and control cells: treated as a uniformly perturbed "
                "design, so perturbation is modelled at the unit level."
            )
        else:
            design.kind = MOSAIC
            notes.append(
                f"Only {int(mixed.sum())} of {len(mixed)} units are mosaic; within-unit contrasts are "
                "restricted to those units."
            )
    if ocfg.kind and ocfg.kind != "auto":
        if ocfg.kind != design.kind and design.kind != UNKNOWN_DESIGN:
            notes.append(
                f"organoid.design.kind is set to {ocfg.kind!r} but the data look {design.kind!r}; "
                "the configured value is used."
            )
        design.kind = ocfg.kind

    design.notes = notes
    design.verdicts = assess_organoid_feasibility(adata, cfg, design)
    logger.info(
        "Organoid design: kind=%s, pools=%s, organoids=%s, batches=%s",
        design.kind,
        design.n_pools or "none",
        design.n_organoids if design.n_organoids is not None else "not recoverable",
        design.n_batches or "none",
    )
    for note in notes:
        logger.warning("organoid design: %s", note)
    return design


def assess_organoid_feasibility(adata: ad.AnnData, cfg: Config, design: OrganoidDesign) -> List[FeasibilityVerdict]:
    """Decide, per analysis, what this dataset supports."""
    out: List[FeasibilityVerdict] = []
    min_rep = cfg.organoid.min_units
    pools = design.n_pools

    # Composition / differential abundance
    if design.pool_column and pools >= min_rep and design.n_pools_with_controls >= min_rep:
        out.append(
            FeasibilityVerdict(
                "differential_abundance",
                SUPPORTED_WITH_CAVEATS,
                reason=(
                    f"{design.n_pools_with_controls} units hold both arms, enough for a stratified test "
                    "and for per-unit effect sizes. Proportions are compositional: an increase in one "
                    "population can be caused by depletion of another."
                ),
                available=f"{design.pool_column} ({pools} units)",
            )
        )
    elif design.pool_column and pools >= 2:
        out.append(
            FeasibilityVerdict(
                "differential_abundance",
                EXPLORATORY_ONLY,
                reason=f"only {design.n_pools_with_controls} units hold both arms (need {min_rep})",
                missing=f"at least {min_rep} units containing perturbed and control cells",
                available=f"{design.pool_column} ({pools} units)",
            )
        )
    else:
        out.append(
            FeasibilityVerdict(
                "differential_abundance",
                NOT_SUPPORTED,
                reason="no usable experimental-unit column",
                missing="a complete pool / organoid / replicate column",
            )
        )

    # Organoid-to-organoid heterogeneity
    if design.has_organoid_identity and (design.n_organoids or 0) >= min_rep:
        out.append(
            FeasibilityVerdict(
                "organoid_heterogeneity",
                SUPPORTED_WITH_CAVEATS,
                reason=f"{design.n_organoids} individual organoids are identified",
                available=design.organoid_column,
            )
        )
    else:
        out.append(
            FeasibilityVerdict(
                "organoid_heterogeneity",
                NOT_SUPPORTED,
                reason=(
                    "individual organoids are not identified. A pool of organoids is not an organoid: "
                    "where organoids were combined before dissociation, per-organoid variation cannot be "
                    "recovered and the pool identifier must not be substituted for it."
                ),
                missing="a per-organoid identifier (organoid hashing, or one library per organoid)",
                available=f"{design.pool_column} (pools only)" if design.pool_column else "none",
            )
        )

    # Clonal expansion / bottleneck
    if design.has_clone_identity:
        n_clones = int(adata.obs[design.clone_column].nunique())
        out.append(
            FeasibilityVerdict(
                "clonal_analysis",
                SUPPORTED_WITH_CAVEATS if n_clones >= 10 else EXPLORATORY_ONLY,
                reason=f"{n_clones} clone labels present",
                available=design.clone_column,
            )
        )
    else:
        out.append(
            FeasibilityVerdict(
                "clonal_analysis",
                NOT_SUPPORTED,
                reason="no clone or lineage barcode is present in the dataset",
                missing="a clone barcode per cell (e.g. a unique clone barcode read out alongside the guide)",
            )
        )

    # Lineage tracing — deliberately separate from a 'lineage' annotation column.
    out.append(
        FeasibilityVerdict(
            "lineage_tracing",
            NOT_SUPPORTED if not design.has_clone_identity else SUPPORTED_WITH_CAVEATS,
            reason=(
                "lineage tracing requires heritable barcodes. A transcriptional 'lineage' annotation "
                "(e.g. dorsal/ventral) is a cell-state label, not a traced lineage, and pseudotime is "
                "not lineage information."
                if not design.has_clone_identity
                else "clone barcodes are present"
            ),
            missing="" if design.has_clone_identity else "heritable lineage barcodes",
        )
    )

    # Non-cell-autonomous effects
    out.append(
        FeasibilityVerdict(
            "non_cell_autonomous",
            NOT_SUPPORTED if not design.has_organoid_identity else EXPLORATORY_ONLY,
            reason=(
                "distinguishing a wild-type cell that sat among mutant cells from one that did not "
                "requires organoid-resolved sampling or spatial information, and a measured mutant "
                "fraction per organoid."
                if not design.has_organoid_identity
                else "organoid identity is available, but neighbourhood composition is still unmeasured"
            ),
            missing="spatial data, or organoid-resolved sampling with a measured mutant fraction",
        )
    )
    return out
