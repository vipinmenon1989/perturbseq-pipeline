"""Where cell identities and experimental units come from.

Three questions are answered here:

``resolve_cell_types``
    Which ``obs`` column holds the biological cell identity. A Leiden partition
    is never silently promoted to a cell type: the column must be configured,
    supplied as an external table, or produced by marker scoring against a
    reference the user provided.

``resolve_replicate_units``
    Which column identifies the *independent* experimental unit. Only a column
    the researcher declared is used; otherwise the result says why there is
    none. Replicate-aware pseudobulk and the per-unit trajectory and
    regulatory tests take their units from here.

``resolve_experimental_units``
    Which column groups the cells for description and for restricted
    permutations. It may fall back to a technical grouping such as the lane,
    which does not make that grouping a biological replicate.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Sequence

import anndata as ad
import numpy as np
import pandas as pd

from ..config import Config
from ..guides import CLASS_NTC, CLASS_TARGETING, OBS_CLASS, OBS_TARGET

logger = logging.getLogger(__name__)

#: ``obs`` column the resolved cell identity is published under. The source
#: column is always left untouched alongside it.
OBS_CELL_TYPE = "cell_type"
#: ``obs`` column the resolved experimental unit is published under.
OBS_UNIT = "experimental_unit"

#: Columns that are never accepted as a cell-type annotation without the user
#: naming them, because they are cluster labels rather than biological identities.
_CLUSTER_LIKE = ("leiden", "louvain", "seurat_clusters", "clusters")


@dataclass
class CellTypeContext:
    """The resolved cell identity for one run."""

    #: Per-cell labels, aligned to ``adata.obs_names``.
    labels: pd.Series
    #: Where the labels came from: 'obs', 'table' or 'markers'.
    source: str
    #: The ``obs`` column (or file) the labels were taken from.
    source_detail: str
    #: Label used for cells without an identity.
    unannotated_label: str
    #: Identities with at least one annotated cell, in descending size.
    categories: List[str] = field(default_factory=list)
    #: Per-cell confidence, when the source provides one (marker scoring).
    confidence: Optional[pd.Series] = None
    notes: List[str] = field(default_factory=list)

    @property
    def n_annotated(self) -> int:
        return int((self.labels != self.unannotated_label).sum())

    @property
    def coverage(self) -> float:
        return float(self.n_annotated / max(len(self.labels), 1))


@dataclass
class ExperimentalUnits:
    """The resolved experimental unit and which units can carry a contrast."""

    #: Per-cell unit id, aligned to ``adata.obs_names``.
    units: pd.Series
    #: The ``obs`` column the ids came from, or '' when none was available.
    column: str
    #: What the unit represents, as declared by the user.
    kind: str
    #: Units holding at least ``min_control_cells`` control cells, i.e. units in
    #: which a within-unit perturbed-vs-control contrast is possible.
    eligible: List[str] = field(default_factory=list)
    #: Optional higher-level blocking factor (batch), per unit.
    blocks: Optional[pd.Series] = None
    block_column: str = ""
    notes: List[str] = field(default_factory=list)
    #: Why no column could be used for replicate-level inference; '' when one was.
    refusal: str = ""

    @property
    def n_units(self) -> int:
        return int(self.units.nunique())

    @property
    def n_eligible(self) -> int:
        return len(self.eligible)


def _read_table(path: str) -> pd.DataFrame:
    p = Path(path)
    if not p.is_file():
        raise FileNotFoundError(f"cell_type.annotation table not found: {p}")
    sep = "\t" if p.suffix.lower() in (".tsv", ".txt") else ","
    return pd.read_csv(p, sep=sep)


def _from_obs(adata: ad.AnnData, column: str, unannotated: str) -> pd.Series:
    if column not in adata.obs.columns:
        raise ValueError(
            f"cell_type.annotation.column={column!r} is not an obs column. "
            f"Available: {sorted(map(str, adata.obs.columns))[:30]}"
        )
    values = pd.Series(adata.obs[column].astype(object).values, index=adata.obs_names)
    return values.where(values.notna(), unannotated).astype(str)


def _from_table(adata: ad.AnnData, acfg, unannotated: str) -> pd.Series:
    table = _read_table(acfg.table)
    for col in (acfg.table_cell_column, acfg.table_label_column):
        if col not in table.columns:
            raise ValueError(
                f"cell_type.annotation.table is missing column {col!r}. Found: {list(table.columns)[:20]}"
            )
    mapping = table.set_index(acfg.table_cell_column)[acfg.table_label_column]
    if mapping.index.duplicated().any():
        n_dup = int(mapping.index.duplicated().sum())
        raise ValueError(f"cell_type.annotation.table has {n_dup} duplicated cell ids; cannot join unambiguously.")
    joined = mapping.reindex(adata.obs_names)
    return joined.where(joined.notna(), unannotated).astype(str)


def _read_markers(path: str) -> Dict[str, List[str]]:
    """Read a marker reference: CSV with cell_type,gene rows, or a GMT file."""
    p = Path(path)
    if not p.is_file():
        raise FileNotFoundError(f"cell_type.annotation.markers not found: {p}")
    if p.suffix.lower() in (".gmt",):
        out: Dict[str, List[str]] = {}
        for line in p.read_text().splitlines():
            parts = [x for x in line.rstrip("\n").split("\t") if x != ""]
            if len(parts) >= 3:
                out[parts[0]] = parts[2:]
        return out
    table = _read_table(path)
    cols = {c.lower(): c for c in table.columns}
    ct_col = cols.get("cell_type") or cols.get("celltype") or table.columns[0]
    gene_col = cols.get("gene") or cols.get("marker") or table.columns[1]
    return {str(k): [str(g) for g in v] for k, v in table.groupby(ct_col)[gene_col].apply(list).items()}


def _from_markers(adata: ad.AnnData, acfg, unannotated: str) -> tuple:
    """Score every identity's marker set per cell and take the best, with a margin."""
    import scanpy as sc

    markers = _read_markers(acfg.markers)
    present = {k: [g for g in v if g in adata.var_names] for k, v in markers.items()}
    usable = {k: v for k, v in present.items() if v}
    if not usable:
        raise ValueError(
            "cell_type.annotation.markers: none of the marker genes are present in the dataset; "
            "check that the reference uses the same gene identifiers."
        )
    dropped = sorted(set(markers) - set(usable))
    scores = pd.DataFrame(index=adata.obs_names, columns=list(usable), dtype=float)
    work = adata.copy()
    for name, genes in usable.items():
        key = f"_ct_score_{name}"
        sc.tl.score_genes(work, gene_list=genes, score_name=key, random_state=0)
        scores[name] = work.obs[key].to_numpy()
    del work
    order = np.argsort(-scores.to_numpy(), axis=1)
    best = scores.columns.to_numpy()[order[:, 0]]
    top = np.take_along_axis(scores.to_numpy(), order[:, :1], axis=1).ravel()
    if scores.shape[1] > 1:
        second = np.take_along_axis(scores.to_numpy(), order[:, 1:2], axis=1).ravel()
        margin = top - second
    else:
        margin = np.full(len(best), np.inf)
    labels = pd.Series(best, index=adata.obs_names, dtype=object)
    if acfg.marker_min_margin > 0:
        labels[margin < acfg.marker_min_margin] = unannotated
    notes = [
        f"marker scoring over {len(usable)} identities using "
        f"{sum(len(v) for v in usable.values())} genes present in the dataset"
    ]
    if dropped:
        notes.append(f"{len(dropped)} identities had no markers in the dataset and were dropped: {dropped[:10]}")
    if acfg.marker_min_margin > 0:
        notes.append(
            f"{int((margin < acfg.marker_min_margin).sum())} cells scored below the "
            f"{acfg.marker_min_margin} margin and are '{unannotated}'"
        )
    return labels.astype(str), pd.Series(margin, index=adata.obs_names), notes


def resolve_cell_types(adata: ad.AnnData, cfg: Config) -> CellTypeContext:
    """Resolve the per-cell identity for cell-type mode.

    Precedence: an explicit ``obs`` column, then an external table, then marker
    scoring. Exactly one source is used, and it is recorded in the result.
    """
    acfg = cfg.cell_type.annotation
    unannotated = acfg.unannotated_label
    notes: List[str] = []
    confidence = None

    if acfg.column:
        labels = _from_obs(adata, acfg.column, unannotated)
        source, detail = "obs", acfg.column
        if any(acfg.column.lower().startswith(p) for p in _CLUSTER_LIKE):
            notes.append(
                f"obs[{acfg.column!r}] looks like a clustering result. It is being used as the cell "
                "identity because it was named explicitly; cluster labels are not biological cell types."
            )
    elif acfg.table:
        labels = _from_table(adata, acfg, unannotated)
        source, detail = "table", str(acfg.table)
        adata.obs[acfg.output_column] = pd.Categorical(labels.values)
    elif acfg.markers:
        labels, confidence, marker_notes = _from_markers(adata, acfg, unannotated)
        source, detail = "markers", str(acfg.markers)
        notes.extend(marker_notes)
        adata.obs[acfg.output_column] = pd.Categorical(labels.values)
        adata.obs[f"{acfg.output_column}_margin"] = confidence.to_numpy()
    else:
        raise ValueError(
            "Cell-type mode needs an annotation source. Set one of "
            "cell_type.annotation.column (an existing obs column), "
            "cell_type.annotation.table (an external per-cell annotation file), or "
            "cell_type.annotation.markers (a marker reference). Cluster labels are not "
            "used as cell types automatically."
        )

    counts = labels[labels != unannotated].value_counts()
    ctx = CellTypeContext(
        labels=labels,
        source=source,
        source_detail=detail,
        unannotated_label=unannotated,
        categories=[str(x) for x in counts.index],
        confidence=confidence,
        notes=notes,
    )
    if ctx.coverage < acfg.min_coverage:
        raise ValueError(
            f"Cell-type annotation covers {100 * ctx.coverage:.1f}% of cells, below "
            f"cell_type.annotation.min_coverage={100 * acfg.min_coverage:.1f}%."
        )
    # Published under a stable key; the source column is untouched.
    adata.obs[OBS_CELL_TYPE] = pd.Categorical(labels.values)
    logger.info(
        "Cell identities from %s (%s): %d identities, %d/%d cells annotated (%.1f%%)",
        source,
        detail,
        len(ctx.categories),
        ctx.n_annotated,
        len(labels),
        100 * ctx.coverage,
    )
    for note in notes:
        logger.warning("cell-type annotation: %s", note)
    return ctx


def annotation_coverage(adata: ad.AnnData, ctx: CellTypeContext, cfg: Config) -> pd.DataFrame:
    """Per-identity coverage, cell counts and testability."""
    labels = ctx.labels
    klass = adata.obs[OBS_CLASS].astype(str) if OBS_CLASS in adata.obs.columns else pd.Series("", index=adata.obs_names)
    rows = []
    for name in [*ctx.categories, ctx.unannotated_label]:
        mask = (labels == name).to_numpy()
        if not mask.any():
            continue
        row = {
            "cell_type": name,
            "n_cells": int(mask.sum()),
            "pct_of_dataset": round(100 * float(mask.mean()), 3),
            "n_targeting_cells": int((klass[mask] == CLASS_TARGETING).sum()),
            "n_control_cells": int((klass[mask] == CLASS_NTC).sum()),
            "is_annotated": name != ctx.unannotated_label,
        }
        row["meets_min_control_cells"] = row["n_control_cells"] >= cfg.cell_type.min_control_cells
        if ctx.confidence is not None:
            row["median_annotation_margin"] = round(float(np.median(ctx.confidence.to_numpy()[mask])), 4)
        rows.append(row)
    out = pd.DataFrame(rows)
    return out.sort_values("n_cells", ascending=False).reset_index(drop=True)


def _candidate_unit_columns(cfg: Config) -> List[str]:
    """Unit columns in precedence order, from the organoid/cell-type config."""
    names: List[str] = []
    organoid = getattr(cfg, "organoid", None)
    if organoid is not None:
        for attr in ("organoid_column", "replicate_column", "pool_column", "donor_column"):
            value = getattr(getattr(organoid, "design", organoid), attr, None)
            if value:
                names.append(str(value))
    return names


def resolve_experimental_units(
    adata: ad.AnnData,
    cfg: Config,
    *,
    min_control_cells: Optional[int] = None,
    fallback_columns: Sequence[str] = (),
) -> ExperimentalUnits:
    """Resolve the column that groups cells for description and restricted permutations.

    The first complete column wins: the organoid design, then the caller's
    ``fallback_columns``. A fallback such as the lane is a technical grouping,
    not evidence of independent replication; replicate-level inference uses
    :func:`resolve_replicate_units` instead.
    """
    min_control = cfg.cell_type.min_control_cells if min_control_cells is None else min_control_cells
    notes: List[str] = []
    candidates = [*_candidate_unit_columns(cfg), *fallback_columns]
    column = ""
    for name in candidates:
        if name and name in adata.obs.columns:
            if adata.obs[name].isna().any():
                notes.append(
                    f"obs[{name!r}] has {int(adata.obs[name].isna().sum())} missing values and was not used as the "
                    "experimental unit; a unit id must be defined for every cell."
                )
                continue
            column = name
            break
    if not column:
        notes.append(
            "No experimental-unit column was configured or found; all cells are treated as one unit. "
            "Replicate-level inference is not possible in this state."
        )
    return _build_units(adata, cfg, column, notes, min_control)


def _missing_ids(adata: ad.AnnData, column: str) -> pd.Series:
    """Cells of a perturbed-vs-control comparison that have no id in ``column``."""
    values = adata.obs[column]
    missing = values.isna() | values.astype(str).str.strip().eq("")
    if OBS_CLASS in adata.obs.columns:
        missing &= adata.obs[OBS_CLASS].astype(str).isin([CLASS_TARGETING, CLASS_NTC])
    return missing


def resolve_replicate_units(
    adata: ad.AnnData, cfg: Config, *, fallback_columns: Sequence[str] = ()
) -> ExperimentalUnits:
    """Resolve the independent experimental unit for replicate-level inference.

    ``replicate.unit_column`` is a declaration, not a preference: that column is
    used or the result carries a ``refusal``. Without it, the organoid design
    columns are used in their usual order. An incomplete column is refused; no
    other column replaces it and no cell is dropped to make it complete.
    """
    declared = cfg.replicate.unit_column
    candidates = [str(declared)] if declared else [*_candidate_unit_columns(cfg), *fallback_columns]
    notes: List[str] = []
    column = refusal = ""
    for name in candidates:
        if name not in adata.obs.columns:
            notes.append(f"obs[{name!r}] was declared as the experimental unit but is not a column of this dataset.")
            continue
        n_missing = int(_missing_ids(adata, name).sum())
        if n_missing:
            refusal = (
                f"Replicate-aware inference was skipped because obs[{name!r}], the experimental unit, is missing for "
                f"{n_missing:,} perturbed or control cells. Provide complete metadata for this column; cells without "
                "an id are not dropped, and no other column is used instead."
            )
        else:
            column = name
        break
    else:
        if declared:
            refusal = (
                f"Replicate-aware inference was skipped because replicate.unit_column={declared!r} is not a column of "
                f"this dataset; no other column is used instead. Available: {sorted(map(str, adata.obs.columns))[:30]}"
            )
        else:
            refusal = (
                "Replicate-aware inference was skipped because no independent experimental unit was specified. "
                "Configure replicate.unit_column with the appropriate experimental-unit metadata column. "
                "Sequencing lanes are not used automatically, because a lane is not a biological replicate."
            )
    if refusal:
        notes = [refusal] if declared else [*notes, refusal]
    units = _build_units(adata, cfg, column, notes, cfg.replicate.min_cells_per_sample)
    units.refusal = refusal
    return units


def _build_units(
    adata: ad.AnnData, cfg: Config, column: str, notes: List[str], min_control: int
) -> ExperimentalUnits:
    """Describe the units of ``column``, or a single unit when ``column`` is empty."""
    if column:
        ids = adata.obs[column]
        units = pd.Series(ids.astype(str).where(ids.notna()).values, index=adata.obs_names)
    else:
        units = pd.Series("all_cells", index=adata.obs_names)

    kind = "unspecified"
    organoid = getattr(cfg, "organoid", None)
    if organoid is not None and column:
        design = getattr(organoid, "design", organoid)
        for attr, label in (
            ("organoid_column", "organoid"),
            ("replicate_column", "biological replicate"),
            ("pool_column", "pool of organoids"),
            ("donor_column", "donor"),
        ):
            if getattr(design, attr, None) == column:
                kind = label
                break

    klass = adata.obs[OBS_CLASS].astype(str) if OBS_CLASS in adata.obs.columns else None
    eligible: List[str] = []
    if klass is not None:
        control_counts = klass[klass == CLASS_NTC].groupby(units[klass == CLASS_NTC]).size()
        eligible = sorted(str(u) for u, n in control_counts.items() if n >= min_control)
        if not eligible and column:
            notes.append(
                f"No experimental unit holds at least {min_control} non-targeting control cells, so no "
                "within-unit perturbed-vs-control contrast is possible."
            )
        elif len(eligible) < units.nunique():
            notes.append(
                f"{units.nunique() - len(eligible)} of {units.nunique()} units lack {min_control} control cells "
                "and are excluded from within-unit contrasts."
            )

    blocks = None
    block_column = ""
    if organoid is not None:
        design = getattr(organoid, "design", organoid)
        candidate = getattr(design, "batch_column", None)
        if candidate and candidate in adata.obs.columns:
            block_column = str(candidate)
            blocks = pd.Series(adata.obs[candidate].astype(str).values, index=adata.obs_names)
            if column:
                per_unit = blocks.groupby(units).nunique()
                if (per_unit > 1).any():
                    notes.append(
                        f"{int((per_unit > 1).sum())} experimental units span more than one {block_column!r} "
                        "value; the blocking factor is not nested in the unit."
                    )

    out = ExperimentalUnits(
        units=units,
        column=column,
        kind=kind,
        eligible=eligible,
        blocks=blocks,
        block_column=block_column,
        notes=notes,
    )
    # Publish only a declared unit: a fallback grouping must not be saved as the
    # experimental unit, nor overwrite an input column of that name.
    declared = cfg.replicate.unit_column
    if column and column in ([declared] if declared else _candidate_unit_columns(cfg)):
        adata.obs[OBS_UNIT] = pd.Categorical(units.values)
    logger.info(
        "Experimental unit: %s (%d units, %d eligible for a within-unit contrast)",
        f"obs[{column!r}] = {kind}" if column else "none configured",
        out.n_units,
        out.n_eligible,
    )
    for note in notes:
        logger.warning("experimental units: %s", note)
    return out
