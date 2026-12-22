"""Adapter for inputs that already carry a per-cell perturbation assignment.

``guides.assignment_mode: precomputed_membership``.

Published Perturb-seq data very often ships a *call*, not guide UMI counts: a
per-cell construct or guide label, or a cell x perturbation binary matrix. The
other assignment modes all start from UMIs, so using such a dataset would mean
inventing counts, guide efficiencies and dominance ratios that were never
measured. This module instead takes the published assignment as given and
writes exactly the contract :mod:`perturbseq_pipeline.high_moi` writes, so every
downstream stage runs unchanged:

``obsm[guides.high_moi.membership_obsm_key]``
    cells x targets, sparse CSR int8 (the NTC column last).
``obsm[guides.high_moi.guide_membership_obsm_key]``
    cells x guides, sparse CSR int8, when guide-level labels are supplied.
``uns['membership_targets']``, ``uns['membership_guides']``,
``uns['membership_guide_targets']``, ``uns['membership_ntc_guides']``
``obs['n_guides_assigned']``, ``obs['n_targets_assigned']``,
``obs['n_guides_called']``, ``obs['is_ntc_only']``,
``obs['perturbation_class']``, ``obs['target_gene']``, ``obs['guide_id']``

Inputs
------
The assignment arrives in one of two ways, in this order of preference.

1. **The matrices are already in the object.** A converter wrote
   ``obsm[membership_obsm_key]`` and ``uns['membership_targets']`` directly.
   The adapter validates them (shape, dtype, binary, matching names, NTC column)
   and derives the ``obs`` columns. Nothing is re-derived or re-thresholded.
2. **An obs column of labels.** ``guides.precomputed.obs_column`` holds, per
   cell, the targets the cell carries, separated by
   ``guides.precomputed.delimiter``. Values matching the non-targeting pattern
   become the NTC column.

The columns that the UMI-based modes fill from the counts
(``top_guide_count``, ``second_guide_count``, ``total_guide_counts``) are set to
``NaN`` here rather than to a made-up number, and
``obs['guide_assignment_mode']`` records ``precomputed_membership`` so a reader
can tell which stages had real UMIs behind them.
"""

from __future__ import annotations

import logging
from typing import List, Optional, Tuple

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from .config import Config
from .guides import (
    CLASS_NTC,
    CLASS_TARGETING,
    CLASS_UNASSIGNED,
    OBS_CLASS,
    OBS_GUIDE,
    OBS_NDETECTED,
    OBS_SECOND,
    OBS_TARGET,
    OBS_TOP,
    OBS_TOTAL,
    is_non_targeting,
)
from .high_moi import (
    OBS_MODE,
    OBS_N_CALLED,
    OBS_N_GUIDES,
    OBS_N_TARGETS,
    OBS_NTC_ONLY,
    UNS_GUIDE_TARGETS,
    UNS_GUIDES,
    UNS_NTC_GUIDES,
    UNS_TARGETS,
)

logger = logging.getLogger(__name__)

MODE_PRECOMPUTED = "precomputed_membership"


def is_precomputed_mode(cfg: Config) -> bool:
    return cfg.guides.assignment_mode == MODE_PRECOMPUTED


def _as_binary_csr(M, what: str) -> sparse.csr_matrix:
    out = sparse.csr_matrix(M)
    out.eliminate_zeros()
    if out.data.size and not np.all(np.isin(np.unique(out.data), (1,))):
        values = np.unique(out.data)
        raise ValueError(
            f"{what} must be a binary 0/1 assignment matrix; found values {values[:5].tolist()}. "
            "This adapter does not threshold: supply the published call, not counts."
        )
    return sparse.csr_matrix((out.data.astype(np.int8), out.indices, out.indptr), shape=out.shape)


def _from_labels(expr: ad.AnnData, cfg: Config) -> Tuple[sparse.csr_matrix, List[str]]:
    pcfg = cfg.guides.precomputed
    column = pcfg.obs_column
    if not column or column not in expr.obs.columns:
        raise ValueError(
            f"guides.assignment_mode is {MODE_PRECOMPUTED!r} but neither "
            f"obsm[{cfg.guides.high_moi.membership_obsm_key!r}] nor obs[{column!r}] is present"
        )
    delim = pcfg.delimiter
    raw = expr.obs[column].astype(str).to_numpy()
    per_cell = [
        [t.strip() for t in value.split(delim) if t.strip() and t.strip().lower() not in ("nan", "none", "")]
        for value in raw
    ]
    labels = sorted({t for cell in per_cell for t in cell})
    ntc_flags = dict(zip(labels, is_non_targeting(labels, cfg.guides)))
    targets = [t for t in labels if not ntc_flags[t]]
    names = targets + [cfg.guides.ntc_label]
    pos = {t: j for j, t in enumerate(targets)}
    ntc_col = len(targets)
    rows, cols = [], []
    for i, cell in enumerate(per_cell):
        for t in cell:
            rows.append(i)
            cols.append(ntc_col if ntc_flags[t] else pos[t])
    M = sparse.csr_matrix(
        (np.ones(len(rows), dtype=np.int8), (np.asarray(rows, dtype=np.int64), np.asarray(cols, dtype=np.int64))),
        shape=(expr.n_obs, len(names)),
        dtype=np.int8,
    )
    M.sum_duplicates()
    M.data[:] = 1
    logger.info(
        "precomputed_membership: built a %d x %d membership matrix from obs[%r] (%d targets + NTC column)",
        M.shape[0],
        M.shape[1],
        column,
        len(targets),
    )
    return M, names


def assign_precomputed(expr: ad.AnnData, guides: Optional[ad.AnnData], cfg: Config) -> ad.AnnData:
    """Validate a published assignment and write the membership contract."""
    gcfg = cfg.guides
    mkey = gcfg.high_moi.membership_obsm_key
    gkey = gcfg.high_moi.guide_membership_obsm_key
    if guides is not None:
        logger.info(
            "precomputed_membership: a guide count matrix was supplied but is not used - the published "
            "assignment is taken as given (no re-thresholding)"
        )
    if mkey in expr.obsm and UNS_TARGETS in expr.uns:
        M = _as_binary_csr(expr.obsm[mkey], f"obsm[{mkey!r}]")
        names = [str(t) for t in expr.uns[UNS_TARGETS]]
        if M.shape[0] != expr.n_obs:
            raise ValueError(f"obsm[{mkey!r}] has {M.shape[0]} rows for {expr.n_obs} cells")
        if M.shape[1] != len(names):
            raise ValueError(
                f"obsm[{mkey!r}] has {M.shape[1]} columns but uns['{UNS_TARGETS}'] names {len(names)}"
            )
        if gcfg.ntc_label not in names:
            raise ValueError(
                f"uns['{UNS_TARGETS}'] must contain the non-targeting column {gcfg.ntc_label!r} "
                f"(guides.ntc_label); got {names[-3:]}"
            )
        if names[-1] != gcfg.ntc_label:
            order = [j for j, t in enumerate(names) if t != gcfg.ntc_label] + [names.index(gcfg.ntc_label)]
            M = sparse.csr_matrix(sparse.csc_matrix(M)[:, order])
            names = [names[j] for j in order]
        source = f"obsm[{mkey!r}]"
    else:
        M, names = _from_labels(expr, cfg)
        source = f"obs[{cfg.guides.precomputed.obs_column!r}]"
    n_targets = len(names) - 1
    expr.obsm[mkey] = M
    expr.uns[UNS_TARGETS] = list(names)
    # --- guide level (optional) -------------------------------------------
    guide_ids: List[str] = []
    if gkey in expr.obsm and UNS_GUIDES in expr.uns:
        G = _as_binary_csr(expr.obsm[gkey], f"obsm[{gkey!r}]")
        guide_ids = [str(g) for g in expr.uns[UNS_GUIDES]]
        if G.shape != (expr.n_obs, len(guide_ids)):
            raise ValueError(
                f"obsm[{gkey!r}] is {G.shape} but should be ({expr.n_obs}, {len(guide_ids)}) "
                f"from uns['{UNS_GUIDES}']"
            )
        expr.obsm[gkey] = G
        if UNS_GUIDE_TARGETS not in expr.uns:
            raise ValueError(
                f"obsm[{gkey!r}] needs uns['{UNS_GUIDE_TARGETS}'] (the target of each guide) so the "
                "negative-control pseudo-targets can be identified"
            )
        if UNS_NTC_GUIDES not in expr.uns:
            expr.uns[UNS_NTC_GUIDES] = [
                g for g, flag in zip(guide_ids, is_non_targeting(guide_ids, gcfg)) if flag
            ]
        n_guides = np.asarray(G.sum(axis=1)).ravel().astype(np.int64)
    else:
        G = None
        n_guides = np.asarray(M.sum(axis=1)).ravel().astype(np.int64)
    # --- obs contract ------------------------------------------------------
    targeting_counts = np.asarray(M[:, :n_targets].sum(axis=1)).ravel().astype(np.int64)
    ntc_counts = np.asarray(M[:, n_targets:].sum(axis=1)).ravel().astype(np.int64)
    obs = expr.obs
    obs[OBS_N_TARGETS] = targeting_counts
    obs[OBS_N_GUIDES] = n_guides
    obs[OBS_N_CALLED] = n_guides
    obs[OBS_NTC_ONLY] = (targeting_counts == 0) & (ntc_counts > 0)
    klass = np.where(
        targeting_counts > 0, CLASS_TARGETING, np.where(ntc_counts > 0, CLASS_NTC, CLASS_UNASSIGNED)
    )
    obs[OBS_CLASS] = pd.Categorical(klass, categories=[CLASS_TARGETING, CLASS_NTC, CLASS_UNASSIGNED])
    # Primary label: the first target carried, in the stored column order. There are
    # no UMIs here, so "highest-UMI target" is not available and is not invented.
    Mc = sparse.csr_matrix(M)
    primary = np.full(expr.n_obs, gcfg.unassigned_label, dtype=object)
    for i in range(expr.n_obs):
        cols = Mc.indices[Mc.indptr[i] : Mc.indptr[i + 1]]
        if cols.size == 0:
            continue
        real = cols[cols < n_targets]
        primary[i] = names[int(real.min())] if real.size else gcfg.ntc_label
    obs[OBS_TARGET] = pd.Categorical(primary)
    if OBS_GUIDE not in obs.columns:
        obs[OBS_GUIDE] = pd.Categorical(primary)
    for col in (OBS_TOP, OBS_SECOND, OBS_TOTAL):
        obs[col] = np.nan  # no UMIs behind this assignment; not fabricated
    obs[OBS_NDETECTED] = n_guides
    obs[OBS_MODE] = pd.Categorical([MODE_PRECOMPUTED] * expr.n_obs)
    logger.info(
        "precomputed_membership: %s -> %d cells, %d targets; %d targeting, %d non-targeting, %d unassigned; "
        "median %d target(s) per targeting cell",
        source,
        expr.n_obs,
        n_targets,
        int((klass == CLASS_TARGETING).sum()),
        int((klass == CLASS_NTC).sum()),
        int((klass == CLASS_UNASSIGNED).sum()),
        int(np.median(targeting_counts[targeting_counts > 0])) if (targeting_counts > 0).any() else 0,
    )
    return expr
