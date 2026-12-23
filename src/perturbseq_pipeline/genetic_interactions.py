"""Pairwise genetic interaction analysis (``genetic_interactions.enabled``).

Every other statistical stage in this pipeline estimates what *one*
perturbation does. This stage asks a different question: when two targets are
perturbed in the same cell, is the response explained by the two individual
effects, or not?

Estimand
--------
For a pair ``(A, B)`` and a downstream gene ``g`` the interaction is the
departure of the joint response from the additive prediction built from the
individual responses::

    I_AB(g) = [ Y_AB(g) - Y_A(g) ] - [ Y_B(g) - Y_ref(g) ]
            =   Y_AB(g) - Y_A(g) - Y_B(g) + Y_ref(g)

which is the coefficient ``beta_AB`` of the product term in

.. code-block:: text

    Y_cg = beta_0 + beta_A 1[A in c] + beta_B 1[B in c]
                  + beta_AB 1[A in c] 1[B in c] + covariates + e

**Response scale.** ``Y`` is, by default, ``layers['lognorm']``
(``log1p`` of library-size-normalised counts), the same response the membership
regression uses. Additivity on that scale is *multiplicative* additivity on the
count scale: ``I_AB = 0`` means the joint fold change equals the product of the
two individual fold changes. ``response_scale: normalized`` instead fits
``expm1(lognorm)``, i.e. normalised counts, where ``I_AB = 0`` means the joint
*difference* equals the sum of the two individual differences -- the scale of
the familiar "control 100, A 80, B 70, expected 50" arithmetic. The two nulls
are different hypotheses, not two estimates of one hypothesis; the chosen scale
is recorded in every output table and in the report.

Two designs, one estimator
--------------------------
``method: designed``
    A designed combinatorial screen: the groups *neither*, *A only*, *B only*,
    *A and B* are experimental conditions. Cells are restricted to those four
    groups (a cell carrying a third target belongs to another condition and is
    excluded), and the model above is fitted directly.

``method: high_moi``
    A random high-MOI screen: every cell carries many targets and the four
    "groups" are membership states, not conditions. The model is the membership
    regression extended with the product column: the focal pair's three columns
    (``A``, ``B``, ``A*B``) are **unpenalised**, the main effects of the targets
    that actually co-occur with the pair are carried as ridge-penalised nuisance
    columns, and a burden term counts the remaining targets. Model hierarchy is
    structural -- the product column is never present without both main effects.

``method: auto`` resolves the design from the assignment mode and the observed
number of targets per cell, and **raises** rather than guess when the two
disagree.

Inference
---------
Point estimates come from the (partially ridge-penalised) least-squares fit;
the reported standard error is a heteroscedasticity-robust HC1 sandwich,
optionally clustered on ``se_cluster_key``.

P-values are **not** taken from the ordinary t distribution of a penalised fit,
and the global-null membership permutation used by ``regression.py`` is not
reused: that null destroys the main effects, so a pair with strong individual
effects and no interaction would be judged against a null in which neither
target does anything. Instead the null is **restricted**: the reduced model
(main effects, nuisance targets and covariates, *no* product term) is fitted,
and resampled responses ``Y* = Y_hat_0 + r * v`` are built with mean-zero,
unit-variance multipliers ``v`` drawn per resampling block (a wild bootstrap
under H0). Every main effect is preserved exactly; only the interaction is
nulled. The multipliers are Gaussian by default: with Rademacher signs every
``v^2`` is 1, which leaves the pair-level sum-of-squares statistic with almost
no variance across resamples and makes its p-value useless. The product
column's sampling distribution under that null calibrates the test statistic
(genomic control, ``lambda = max(1, median(null t^2) / median(t^2 | H0))``), the
same device the membership regression uses, and the same calls made on each
resampled data set give the empirical FDR of the call set.

Resampling blocks are the levels of ``replicate_key`` when it is set, else of
``batch_key``, else a deterministic random partition of the cells into
``n_resample_blocks`` blocks. Blocks make the resampling cheap (the design is
factorised once, the per-block sums are formed once, and each resample is then
a small matrix product), and when they are replicates they also preserve
within-replicate correlation.

When ``replicate_key`` has at least ``min_replicates`` levels in which all four
groups are populated, a second, **replicate-level** estimate is computed: the
same model is fitted inside each replicate and the per-replicate interaction
coefficients are combined with a one-sample t test on ``n_replicates - 1``
degrees of freedom. That is the inference reported as
``inference_level: replicate``; everything else is ``inference_level: cell``
and is within-screen, not biological-replicate, evidence.

Refusal before estimation
-------------------------
Every candidate pair is classified from the design alone, before any expression
value is read: ``TESTABLE``, ``EXPLORATORY_ONLY``, ``INSUFFICIENT_COVERAGE``,
``NOT_IDENTIFIABLE``, ``CONFOUNDED``, ``NO_VALID_REFERENCE``, ``NOT_SUPPORTED``.
A refused pair is written to ``tables/interaction_coverage.csv`` with its
reason and is **absent** from the effect matrix -- it is never recorded as a
zero interaction, and a non-significant interaction is never reported as
evidence of additivity.

Candidate selection uses only coverage and conditioning -- never the expression
outcome -- so the tested set is independent of the response and no selective
inference correction is required.
"""

from __future__ import annotations

import logging
import math
import time
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

import anndata as ad
import numpy as np
import pandas as pd
from scipy import linalg, sparse
from scipy.stats import t as _tdist

from .cluster import LOGNORM_LAYER
from .compute import derive_seed
from .config import Config
from .perturbation import benjamini_hochberg

logger = logging.getLogger(__name__)

_LN2 = math.log(2.0)

# --- design modes ----------------------------------------------------------
MODE_DESIGNED = "designed"
MODE_HIGH_MOI = "high_moi"
MODE_AUTO = "auto"

# --- feasibility statuses --------------------------------------------------
#: Enough coverage, identifiable, and replicate-level inference is available
#: (or was not required).
STATUS_TESTABLE = "TESTABLE"
#: Fitted, but the evidence is within-screen only (no usable biological
#: replicate structure, or precision below the configured floor).
STATUS_EXPLORATORY = "EXPLORATORY_ONLY"
#: One of the four design groups is below its minimum cell count.
STATUS_INSUFFICIENT = "INSUFFICIENT_COVERAGE"
#: The individual and joint effects cannot be separated (an empty group,
#: near-perfect co-occurrence, or a rank-deficient / ill-conditioned design).
STATUS_NOT_IDENTIFIABLE = "NOT_IDENTIFIABLE"
#: Identifiable in principle, but the pair term is confounded with batch or
#: with guide burden to a degree that makes the estimate uninterpretable.
STATUS_CONFOUNDED = "CONFOUNDED"
#: No cells that carry neither target, so there is nothing to contrast against.
STATUS_NO_REFERENCE = "NO_VALID_REFERENCE"
#: The pair is outside what this stage estimates (same target, a control
#: pseudo-target, or an order above 2).
STATUS_NOT_SUPPORTED = "NOT_SUPPORTED"

#: Statuses whose pairs are actually fitted.
_FITTED_STATUSES = (STATUS_TESTABLE, STATUS_EXPLORATORY)

# --- scope of biological inference -----------------------------------------
# How far an estimate may be generalised is a property of the *design*, not of
# the fit. A pair can be estimated precisely and still license no statement
# about the gene pair, because the thing that was varied was a construct.
#
#: Exactly one construct delivers A+B. A construct-specific offset - an
#: off-target effect of that particular guide pair, a slot effect, a clone
#: effect - enters the four-group contrast in the same column as the
#: interaction, so the two are algebraically indistinguishable. The estimate is
#: valid *for that construct*; it is not evidence about the gene pair.
SCOPE_CONSTRUCT = "CONSTRUCT_LEVEL"
#: Two or more distinct constructs deliver A+B, so a construct-specific offset
#: is no longer collinear with the interaction. This stage does not fit a
#: construct term: the evidence is concordance across those constructs, which
#: must be read from the per-construct estimates. Note that this says nothing
#: about *what* differs between the constructs - a position swap of the same two
#: spacers counts here, and that is cross-position concordance, not independent
#: guide-sequence replication. Only the library annotation can tell them apart,
#: and the pipeline does not have it.
SCOPE_CONSTRUCT_REPLICATED = "CONSTRUCT_REPLICATED"
#: High-MOI mode: A and B co-occur because guides were delivered independently,
#: across many different guide combinations, so no single construct is
#: confounded with the pair.
SCOPE_INDEPENDENT = "INDEPENDENT_COOCCURRENCE"
#: The pair was not fitted, or the input carries no construct annotation, so the
#: question cannot be answered either way.
SCOPE_UNKNOWN = "NOT_SEPARABLE"

#: Prefix marking a negative-control pseudo-target built from a non-targeting guide.
PSEUDO_PREFIX = "NTC:"


def _is_pseudo(target: str) -> bool:
    return str(target).startswith(PSEUDO_PREFIX)

# --- membership sources ----------------------------------------------------
SRC_MEMBERSHIP = "membership_obsm"
SRC_DUAL_SLOTS = "dual_guide_slots"
SRC_SINGLE_LABEL = "single_guide_label"

# --- interpretation labels -------------------------------------------------
PATTERN_ADDITIVE = "no_detected_departure_from_additivity"
PATTERN_NEGATIVE = "negative_departure"
PATTERN_POSITIVE = "positive_departure"
PATTERN_MIXED = "mixed_departure"

TABLE_COVERAGE = "interaction_coverage"
TABLE_EFFECTS = "interaction_effect_matrix"
TABLE_SIGNIFICANCE = "interaction_significance"
TABLE_SUMMARY = "interaction_summary"
TABLE_QC = "interaction_qc"


# ===========================================================================
# Results
# ===========================================================================


@dataclass
class InteractionResults:
    """Everything the stage produces. All tables follow the repository schema."""

    #: One row per candidate pair: group counts, diagnostics, feasibility.
    coverage: pd.DataFrame
    #: Fitted pairs x downstream genes, interaction effect on ``response_scale``.
    effect_matrix: pd.DataFrame
    #: Long table, one row per (fitted pair, gene) hypothesis.
    significance: pd.DataFrame
    #: One row per fitted pair.
    summary: pd.DataFrame
    #: metric / value diagnostics of the whole stage.
    qc: pd.DataFrame
    #: Negative-control pseudo-pairs (real target x non-targeting guide), in
    #: their own BH family. Empty when no non-targeting guide is available.
    control_significance: pd.DataFrame = field(default_factory=pd.DataFrame)
    info: Dict[str, object] = field(default_factory=dict)

    @property
    def n_tested_pairs(self) -> int:
        return int(self.effect_matrix.shape[0])


# ===========================================================================
# Membership: one cells x targets indicator for every assignment mode
# ===========================================================================


@dataclass
class _Membership:
    """Mode-independent cells x targets indicator plus the reference cells."""

    matrix: sparse.csc_matrix  # cells x targets, float64, 0/1
    targets: List[str]
    #: Cells carrying at least one targeting membership.
    carrier_mask: np.ndarray
    #: Cells that carry no targeting membership and are a valid contrast group.
    reference_mask: np.ndarray
    #: How the matrix was built.
    source: str
    #: How the reference group was defined (for the report).
    reference_definition: str
    #: Targets carried per cell (real targets only).
    n_targets: np.ndarray
    #: True for the columns appended as negative-control pseudo-targets.
    pseudo_mask: np.ndarray = field(default_factory=lambda: np.zeros(0, dtype=bool))

    @property
    def n_cells(self) -> int:
        return int(self.matrix.shape[0])

    def column(self, target: str) -> np.ndarray:
        j = self.targets.index(target)
        out = np.zeros(self.n_cells, dtype=np.float64)
        out[self.matrix.indices[self.matrix.indptr[j] : self.matrix.indptr[j + 1]]] = 1.0
        return out


def _indicator_from_labels(labels: Sequence[Sequence[str]], n_cells: int) -> Tuple[sparse.csc_matrix, List[str]]:
    """Build a cells x targets CSC indicator from per-cell target sets."""
    names: Dict[str, int] = {}
    rows: List[int] = []
    cols: List[int] = []
    for i, targets in enumerate(labels):
        for t in targets:
            j = names.setdefault(t, len(names))
            rows.append(i)
            cols.append(j)
    order = sorted(names, key=lambda t: names[t])
    M = sparse.csc_matrix(
        (np.ones(len(rows), dtype=np.float64), (np.asarray(rows, dtype=np.int64), np.asarray(cols, dtype=np.int64))),
        shape=(n_cells, len(order)),
    )
    M.data[:] = 1.0  # duplicates (a target in both slots) collapse to one
    M.sum_duplicates()
    M.data[:] = 1.0
    return M, order


def build_membership(expr: ad.AnnData, cfg: Config) -> _Membership:
    """Cells x targets indicator for whichever assignment mode produced ``expr``.

    Preference order: the high-MOI membership matrix, then the dual-guide slot
    targets, then the single per-cell ``target_gene`` label (which can never
    produce a co-occurring pair, and therefore yields an honest refusal of every
    candidate rather than an invented one).
    """
    from .guides import CLASS_AMBIGUOUS, CLASS_NTC, CLASS_TARGETING, CLASS_UNASSIGNED, OBS_CLASS, OBS_TARGET

    n = int(expr.n_obs)
    obs = expr.obs
    ntc_label = str(cfg.guides.ntc_label)
    mkey = cfg.guides.high_moi.membership_obsm_key
    source = None
    if mkey in expr.obsm and "membership_targets" in expr.uns:
        names = [str(t) for t in expr.uns["membership_targets"]]
        keep = [j for j, t in enumerate(names) if t != ntc_label]
        M = sparse.csc_matrix(expr.obsm[mkey], dtype=np.float64)[:, keep]
        M.data[:] = 1.0
        targets = [names[j] for j in keep]
        source = SRC_MEMBERSHIP
    else:
        from . import dual_guides as dg

        slot_cols = [dg.OBS_SLOT_TARGET.format(c=c) for c in cfg.guides.scaffold_classes]
        if all(c in obs.columns for c in slot_cols):
            sets: List[List[str]] = []
            for values in zip(*(obs[c].astype(str).to_numpy() for c in slot_cols)):
                sets.append(sorted({v for v in values if v and v not in (ntc_label, "nan", "None", "")}))
            M, targets = _indicator_from_labels(sets, n)
            source = SRC_DUAL_SLOTS
        elif OBS_TARGET in obs.columns:
            labels = obs[OBS_TARGET].astype(str).to_numpy()
            classes = obs[OBS_CLASS].astype(str).to_numpy() if OBS_CLASS in obs.columns else None
            sets = []
            for i, lab in enumerate(labels):
                ok = lab and lab != ntc_label and lab not in ("nan", "None", "")
                if classes is not None and classes[i] != CLASS_TARGETING:
                    ok = False
                sets.append([lab] if ok else [])
            M, targets = _indicator_from_labels(sets, n)
            source = SRC_SINGLE_LABEL
        else:
            raise ValueError(
                "genetic_interactions: no usable perturbation assignment in the object "
                f"(no obsm[{mkey!r}], no dual-guide slot targets, no obs[{OBS_TARGET!r}])"
            )
    M = sparse.csc_matrix(M)
    n_targets = np.asarray(M.sum(axis=1)).ravel()
    carrier = n_targets > 0
    # Reference cells: no targeting membership. Prefer explicit negative controls.
    classes = obs[OBS_CLASS].astype(str).to_numpy() if OBS_CLASS in obs.columns else None
    ntc_only = obs["is_ntc_only"].to_numpy(dtype=bool) if "is_ntc_only" in obs.columns else None
    if ntc_only is not None and int((ntc_only & ~carrier).sum()) > 0:
        reference = ntc_only & ~carrier
        ref_def = "cells carrying only non-targeting guides (obs['is_ntc_only'])"
    elif classes is not None and int(((classes == CLASS_NTC) & ~carrier).sum()) > 0:
        reference = (classes == CLASS_NTC) & ~carrier
        ref_def = f"cells with perturbation_class == {CLASS_NTC!r}"
    elif classes is not None:
        reference = ~carrier & ~np.isin(classes, [CLASS_AMBIGUOUS, CLASS_UNASSIGNED])
        ref_def = "assigned cells carrying no targeting guide (no explicit non-targeting class available)"
    else:
        reference = ~carrier
        ref_def = "cells carrying no targeting guide"
    logger.info(
        "genetic_interactions: membership from %s - %d cells, %d targets, %d carriers, %d reference cells (%s)",
        source,
        n,
        len(targets),
        int(carrier.sum()),
        int(reference.sum()),
        ref_def,
    )
    return _Membership(
        matrix=M,
        pseudo_mask=np.zeros(len(targets), dtype=bool),
        targets=[str(t) for t in targets],
        carrier_mask=carrier,
        reference_mask=reference,
        source=source,
        reference_definition=ref_def,
        n_targets=n_targets,
    )


def resolve_mode(cfg: Config, mem: _Membership) -> str:
    """Resolve ``genetic_interactions.method``; raise rather than guess."""
    requested = str(cfg.genetic_interactions.method)
    if requested in (MODE_DESIGNED, MODE_HIGH_MOI):
        return requested
    if requested != MODE_AUTO:
        raise ValueError(f"genetic_interactions.method must be auto, designed or high_moi (got {requested!r})")
    carried = mem.n_targets[mem.carrier_mask]
    max_targets = int(carried.max()) if carried.size else 0
    median_targets = float(np.median(carried)) if carried.size else 0.0
    assign = cfg.guides.assignment_mode
    if assign in ("dual_guide_pair", "pair"):
        decided = MODE_DESIGNED
    elif max_targets <= 2:
        decided = MODE_DESIGNED
    elif assign == "high_moi":
        decided = MODE_HIGH_MOI
    else:
        raise ValueError(
            "genetic_interactions.method: 'auto' cannot determine the experimental design "
            f"(guides.assignment_mode={assign!r}, up to {max_targets} targets per cell). "
            "Set genetic_interactions.method to 'designed' or 'high_moi' explicitly."
        )
    logger.info(
        "genetic_interactions: method 'auto' resolved to %r (assignment_mode=%s, max %d / median %.0f targets "
        "per carrier cell)",
        decided,
        assign,
        max_targets,
        median_targets,
    )
    return decided


# ===========================================================================
# Candidate pairs (outcome-independent)
# ===========================================================================


def _cooccurrence(M: sparse.csc_matrix) -> sparse.coo_matrix:
    """Upper-triangular target x target co-occurrence counts."""
    C = (M.T @ M).tocoo()
    keep = C.row < C.col
    return sparse.coo_matrix(
        (C.data[keep], (C.row[keep], C.col[keep])), shape=C.shape
    )


def candidate_pairs(cfg: Config, mem: _Membership) -> List[Tuple[str, str]]:
    """Candidate pairs, chosen from coverage and design only -- never from expression."""
    gcfg = cfg.genetic_interactions
    if gcfg.pairs:
        out: List[Tuple[str, str]] = []
        for item in gcfg.pairs:
            a, b = (str(item[0]), str(item[1])) if not isinstance(item, str) else tuple(str(item).split(":", 1))
            out.append((a, b) if a <= b else (b, a))
        return out
    C = _cooccurrence(mem.matrix)
    if C.nnz == 0:
        return []
    keep = C.data >= float(gcfg.candidate_min_cooccurrence)
    rows, cols, vals = C.row[keep], C.col[keep], C.data[keep]
    order = np.lexsort((cols, rows, -vals))  # most co-occurring first, deterministic ties
    pairs = [(mem.targets[rows[i]], mem.targets[cols[i]]) for i in order]
    pairs = [(a, b) if a <= b else (b, a) for a, b in pairs]
    if gcfg.max_pairs and len(pairs) > int(gcfg.max_pairs):
        logger.info(
            "genetic_interactions: %d target pairs are observed together at least %d time(s); keeping the %d "
            "most co-observed (genetic_interactions.max_pairs). The rest are not in the coverage table.",
            len(pairs),
            gcfg.candidate_min_cooccurrence,
            gcfg.max_pairs,
        )
        pairs = pairs[: int(gcfg.max_pairs)]
    return pairs


# ===========================================================================
# Covariates and resampling blocks
# ===========================================================================


@dataclass
class _Context:
    """Everything shared by all pairs: covariates, blocks, genes, response."""

    mem: _Membership
    mode: str
    genes: List[str]
    gene_pos: np.ndarray
    response_scale: str
    #: cells x selected genes, sliced once (sparse or dense, as the layer is).
    response: object
    covariates: np.ndarray  # cells x k, centred, no intercept
    covariate_names: List[str]
    batch: Optional[np.ndarray]
    replicate: Optional[np.ndarray]
    blocks: np.ndarray
    block_source: str
    n_guides: Optional[np.ndarray]
    se_clusters: Optional[np.ndarray]
    rng: np.random.Generator


def _dummy_columns(values: np.ndarray, name: str) -> Tuple[np.ndarray, List[str]]:
    levels = sorted(set(values.tolist()))
    cols, names = [], []
    for lev in levels[1:]:
        cols.append((values == lev).astype(np.float64))
        names.append(f"{name}={lev}")
    if not cols:
        return np.zeros((values.size, 0)), []
    return np.column_stack(cols), names


def _build_context(expr: ad.AnnData, cfg: Config, mem: _Membership, mode: str) -> _Context:
    gcfg = cfg.genetic_interactions
    obs = expr.obs
    n = int(expr.n_obs)
    cols: List[np.ndarray] = []
    names: List[str] = []
    batch = None
    if gcfg.batch_key:
        if gcfg.batch_key in obs.columns:
            batch = obs[gcfg.batch_key].astype(str).to_numpy()
            block, bnames = _dummy_columns(batch, gcfg.batch_key)
            if block.shape[1]:
                cols.append(block)
                names += bnames
        else:
            logger.warning("genetic_interactions: obs[%r] not found - no batch term", gcfg.batch_key)
    replicate = None
    if gcfg.replicate_key:
        if gcfg.replicate_key in obs.columns:
            replicate = obs[gcfg.replicate_key].astype(str).to_numpy()
        else:
            logger.warning(
                "genetic_interactions: obs[%r] not found - no replicate-level inference", gcfg.replicate_key
            )
    if gcfg.depth_covariate:
        if "total_counts" not in obs.columns:
            raise ValueError("genetic_interactions.depth_covariate needs obs['total_counts']")
        v = np.log(np.maximum(obs["total_counts"].to_numpy(dtype=np.float64), 1.0))
        if np.ptp(v) > 0:
            cols.append((v - v.mean())[:, None])
            names.append("log_total_counts")
    n_guides = None
    if "n_guides_assigned" in obs.columns:
        g = obs["n_guides_assigned"].to_numpy(dtype=np.float64)
        if np.ptp(g) > 0:
            n_guides = g - g.mean()
    if gcfg.n_guides_covariate:
        if n_guides is None:
            logger.info(
                "genetic_interactions: obs['n_guides_assigned'] is missing or constant - no guide-burden covariate"
            )
        else:
            cols.append(n_guides[:, None])
            names.append("n_guides_assigned")
    covariates = np.column_stack(cols) if cols else np.zeros((n, 0))
    # --- resampling blocks -------------------------------------------------
    if replicate is not None and len(set(replicate.tolist())) >= 2:
        levels = sorted(set(replicate.tolist()))
        blocks = np.searchsorted(levels, replicate)
        block_source = f"replicate_key={gcfg.replicate_key} ({len(levels)} levels)"
    elif batch is not None and len(set(batch.tolist())) >= int(gcfg.min_resample_blocks):
        levels = sorted(set(batch.tolist()))
        blocks = np.searchsorted(levels, batch)
        block_source = f"batch_key={gcfg.batch_key} ({len(levels)} levels)"
    else:
        rng0 = np.random.default_rng(int(gcfg.seed if gcfg.seed is not None else cfg.run.seed))
        n_blocks = int(gcfg.n_resample_blocks)
        blocks = rng0.integers(0, n_blocks, size=n)
        block_source = f"random partition into {n_blocks} blocks (cells assumed independent)"
    se_clusters = None
    if gcfg.se_cluster_key:
        if gcfg.se_cluster_key in obs.columns:
            vals = obs[gcfg.se_cluster_key].astype(str).to_numpy()
            levels = sorted(set(vals.tolist()))
            se_clusters = np.searchsorted(levels, vals)
        else:
            logger.warning("genetic_interactions: obs[%r] not found - cell-level robust SE", gcfg.se_cluster_key)
    genes = _select_genes(expr, cfg, len(mem.targets))
    gene_pos = np.asarray([expr.var_names.get_loc(g) for g in genes], dtype=np.int64)
    return _Context(
        mem=mem,
        mode=mode,
        genes=genes,
        gene_pos=gene_pos,
        response_scale=str(gcfg.response_scale),
        response=_response_matrix(expr, gene_pos),
        covariates=covariates,
        covariate_names=names,
        batch=batch,
        replicate=replicate,
        blocks=blocks,
        block_source=block_source,
        n_guides=n_guides,
        se_clusters=se_clusters,
        rng=np.random.default_rng(int(gcfg.seed if gcfg.seed is not None else cfg.run.seed)),
    )


def _select_genes(expr: ad.AnnData, cfg: Config, n_targets: int) -> List[str]:
    choice = str(cfg.genetic_interactions.genes)
    if choice == "all":
        return [str(g) for g in expr.var_names]
    if choice == "hvg":
        if "highly_variable" not in expr.var.columns:
            raise ValueError("genetic_interactions.genes is 'hvg' but var['highly_variable'] is missing")
        return [str(g) for g in expr.var_names[expr.var["highly_variable"].to_numpy(dtype=bool)]]
    from .modules import select_genes

    return select_genes(expr, cfg, large_mode=cfg.use_large_mode(expr.n_obs, n_perturbations=n_targets))


def _response_matrix(expr: ad.AnnData, gene_pos: np.ndarray):
    """The selected genes of the response layer, sliced once for the whole stage.

    Slicing the genes per pair and per chunk would touch the full cells x genes
    layer thousands of times; this does it once and every pair then works on a
    cells x selected-genes view.
    """
    layer = expr.layers[LOGNORM_LAYER] if LOGNORM_LAYER in expr.layers else expr.X
    if gene_pos.size == expr.n_vars and np.array_equal(gene_pos, np.arange(expr.n_vars)):
        return layer
    if sparse.issparse(layer):
        return sparse.csr_matrix(sparse.csc_matrix(layer)[:, gene_pos])
    return np.asarray(layer)[:, gene_pos]


def _cell_block(ctx: "_Context", rows: np.ndarray):
    """The fitted cells of the response matrix (all selected genes)."""
    block = ctx.response[rows]
    return block


def _dense_chunk(ctx: "_Context", block, gene_slice: slice) -> np.ndarray:
    """Dense cells x genes response chunk on the configured scale."""
    part = block[:, gene_slice]
    Y = np.asarray(part.toarray() if sparse.issparse(part) else part, dtype=np.float64)
    if ctx.response_scale == "normalized":
        Y = np.expm1(Y)
    return Y


# ===========================================================================
# Feasibility
# ===========================================================================


@dataclass
class _PairDesign:
    """The cells, the design matrix and the diagnostics of one candidate pair."""

    a: str
    b: str
    rows: np.ndarray
    X: np.ndarray
    penalty: np.ndarray
    col_names: List[str]
    counts: Dict[str, int]
    diagnostics: Dict[str, float]
    usable_replicates: List[str]


def _group_counts(mA: np.ndarray, mB: np.ndarray, ref: np.ndarray) -> Dict[str, int]:
    return {
        "n_cells_a_only": int(np.count_nonzero(mA & ~mB)),
        "n_cells_b_only": int(np.count_nonzero(mB & ~mA)),
        "n_cells_ab": int(np.count_nonzero(mA & mB)),
        "n_cells_reference": int(np.count_nonzero(ref)),
    }


def _phi(x: np.ndarray, y: np.ndarray) -> float:
    """Pearson correlation of two 0/1 vectors (the phi coefficient)."""
    if x.size < 2 or np.ptp(x) == 0 or np.ptp(y) == 0:
        return float("nan")
    return float(np.corrcoef(x, y)[0, 1])



def _independent_columns(X: np.ndarray, order: Sequence[int], tol: float = 1e-8) -> List[int]:
    """Columns of ``X`` that are linearly independent, scanned in ``order``.

    Modified Gram-Schmidt with one re-orthogonalisation. A column whose residual
    after projection onto the ones already kept is below ``tol`` of its own norm
    adds nothing and is dropped. Scanning the focal pair first guarantees that a
    redundancy is never resolved by discarding the term under test.
    """
    kept: List[int] = []
    basis = np.zeros((X.shape[0], 0))
    for j in order:
        v = np.asarray(X[:, j], dtype=np.float64)
        norm0 = float(np.linalg.norm(v))
        if norm0 == 0.0:
            continue
        if basis.shape[1]:
            v = v - basis @ (basis.T @ v)
            v = v - basis @ (basis.T @ v)
        norm = float(np.linalg.norm(v))
        if norm / norm0 < tol:
            continue
        basis = np.column_stack([basis, v / norm])
        kept.append(j)
    return kept


def _assemble_design(ctx: _Context, cfg: Config, a: str, b: str) -> Tuple[Optional[_PairDesign], str, str]:
    """Build the pair's design, or return the refusal status and its reason."""
    gcfg = cfg.genetic_interactions
    mem = ctx.mem
    if a == b:
        return None, STATUS_NOT_SUPPORTED, "A and B are the same target: several guides against one gene are not a genetic interaction"
    if a not in mem.targets or b not in mem.targets:
        missing = [t for t in (a, b) if t not in mem.targets]
        return None, STATUS_NOT_SUPPORTED, f"target(s) not present in the membership matrix: {', '.join(missing)}"
    mA = mem.column(a) > 0
    mB = mem.column(b) > 0
    ref_all = mem.reference_mask
    if ctx.mode == MODE_DESIGNED:
        # Only the four design groups: a cell carrying a *third* real target belongs
        # to another experimental condition and is excluded. ``n_targets`` counts
        # real targets only, so a negative-control pseudo-target (a non-targeting
        # guide) does not make a cell look like a third condition.
        other_real = mem.n_targets.astype(int)
        if not _is_pseudo(a):
            other_real = other_real - mA.astype(int)
        if not _is_pseudo(b):
            other_real = other_real - mB.astype(int)
        only_pair = other_real == 0
        gA = mA & ~mB & only_pair
        gB = mB & ~mA & only_pair
        gAB = mA & mB & only_pair
        gR = ref_all & only_pair
    else:
        gA = mA & ~mB
        gB = mB & ~mA
        gAB = mA & mB
        gR = ref_all | (~mA & ~mB & mem.carrier_mask)
    rows = np.flatnonzero(gA | gB | gAB | gR)
    counts = _group_counts(mA[rows], mB[rows], (~mA & ~mB)[rows])
    counts["n_cells_fitted"] = int(rows.size)
    if counts["n_cells_reference"] < int(gcfg.min_cells_reference):
        return (
            None,
            STATUS_NO_REFERENCE,
            f"{counts['n_cells_reference']} cells carry neither target "
            f"(genetic_interactions.min_cells_reference={gcfg.min_cells_reference})",
        )
    empty = [k for k in ("n_cells_a_only", "n_cells_b_only", "n_cells_ab") if counts[k] == 0]
    if empty:
        return None, STATUS_NOT_IDENTIFIABLE, "empty design group(s): " + ", ".join(empty)
    xa, xb = mA[rows].astype(np.float64), mB[rows].astype(np.float64)
    xab = xa * xb
    phi_ab = _phi(xa, xb)
    burden_corr = float("nan")
    if ctx.n_guides is not None:
        burden_corr = _phi(xab, ctx.n_guides[rows])
    diagnostics = {"phi_ab": phi_ab, "burden_corr": burden_corr}
    if np.isfinite(burden_corr) and abs(burden_corr) > float(gcfg.max_burden_collinearity):
        # Checked before the general conditioning test so the diagnosis names the
        # real cause: carrying two targets implies carrying more guides.
        return (
            None,
            STATUS_CONFOUNDED,
            f"the product term is nearly collinear with guide burden (corr={burden_corr:.3f} > "
            f"max_burden_collinearity={gcfg.max_burden_collinearity}); set "
            "genetic_interactions.n_guides_covariate: false to estimate without it, and read "
            "effect_without_guide_burden in the significance table",
        )
    if np.isfinite(phi_ab) and abs(phi_ab) > float(gcfg.max_pair_collinearity):
        return (
            None,
            STATUS_NOT_IDENTIFIABLE,
            f"membership of {a} and {b} is almost perfectly {'co' if phi_ab > 0 else 'anti-'}occurring "
            f"(phi={phi_ab:.3f} > max_pair_collinearity={gcfg.max_pair_collinearity})",
        )
    # --- nuisance columns --------------------------------------------------
    cols = [xa, xb, xab]
    names = [f"main[{a}]", f"main[{b}]", f"interaction[{a}:{b}]"]
    penalty = [0.0, 0.0, 0.0]
    if ctx.mode == MODE_HIGH_MOI:
        # Nuisance main effects: the targets that actually co-occur with the focal
        # pair. Keeping all targets would make every pair's design as wide as the
        # whole screen; the targets a pair never meets cannot confound it.
        # Only *real* targets are nuisance candidates and only they count towards the
        # burden term. The negative-control pseudo-targets appended for calibration
        # are columns of the same matrix; letting them through would, in a screen
        # where control guides sit only in the reference cells, turn the burden
        # column into a reference-group indicator and change the estimand.
        real_cols = np.flatnonzero(~mem.pseudo_mask) if mem.pseudo_mask.size else np.arange(len(mem.targets))
        focal_pos = {mem.targets.index(a), mem.targets.index(b)}
        keep_cols = np.array(sorted(set(real_cols.tolist()) | focal_pos), dtype=np.int64)
        sub = sparse.csc_matrix(sparse.csc_matrix(mem.matrix)[:, keep_cols][rows])
        col_target = [mem.targets[j] for j in keep_cols]
        occ = np.asarray(sub.sum(axis=0)).ravel()
        focal = {col_target.index(a), col_target.index(b)}
        either = (xa > 0) | (xb > 0)
        co = np.asarray(sparse.csc_matrix(sub[either]).sum(axis=0)).ravel()
        ranked = [
            j
            for j in np.argsort(-co, kind="stable")
            if j not in focal
            and co[j] >= int(gcfg.nuisance_min_cooccurrence)
            and occ[j] >= int(gcfg.nuisance_min_cooccurrence)
        ][: int(gcfg.max_nuisance_targets)]
        modelled = np.zeros(rows.size)
        n_nuisance = 0
        for j in ranked:
            col = np.zeros(rows.size)
            col[sub.indices[sub.indptr[j] : sub.indptr[j + 1]]] = 1.0
            if np.ptp(col) == 0:
                continue
            cols.append(col)
            names.append(f"nuisance[{col_target[j]}]")
            penalty.append(float(gcfg.ridge_alpha))
            modelled = modelled + col
            n_nuisance += 1
        # Everything else the cell carries enters as a burden count, so a cell with
        # many unmodelled perturbations is not treated like a reference cell.
        rest = np.asarray(sub.sum(axis=1)).ravel() - xa - xb - modelled
        if np.ptp(rest) > 0:
            cols.append(rest - rest.mean())
            names.append("other_targets_carried")
            penalty.append(0.0)
        diagnostics["n_nuisance_targets"] = float(n_nuisance)
    cov = ctx.covariates[rows]
    cols.append(np.ones(rows.size))
    names.append("intercept")
    penalty.append(0.0)
    for k, nm in enumerate(ctx.covariate_names):
        col = cov[:, k]
        if np.ptp(col) == 0:
            continue
        cols.append(col)
        names.append(nm)
        penalty.append(0.0)
    X = np.column_stack(cols)
    penalty_vec = np.asarray(penalty, dtype=np.float64)
    # --- drop columns that add nothing, keeping the focal three -------------
    # A nuisance main effect that is an exact combination of the others carries no
    # information; removing it is not the same as hiding a non-identifiable pair,
    # which is why the focal columns are scanned first and never dropped.
    n_focal = 3
    # Scan order decides which column is dropped when two are aliased. The focal
    # three go first and are never dropped. Guide burden goes **last**: it is close
    # to the row sum of the membership matrix by construction, so if it is aliased
    # with the targets it must be the one that goes -- letting it absorb a target's
    # main effect would be exactly the confounding this stage is meant to expose.
    burden_names = {"n_guides_assigned"}
    structural = [
        i
        for i, nm in enumerate(names)
        if (nm == "intercept" or nm in ctx.covariate_names) and nm not in burden_names
    ]
    burden_idx = [i for i, nm in enumerate(names) if nm in burden_names]
    nuisance_idx = [
        i for i in range(X.shape[1]) if i >= n_focal and i not in structural and i not in burden_idx
    ]
    scan = list(range(n_focal)) + structural + nuisance_idx + burden_idx
    kept = sorted(_independent_columns(X, scan))
    if any(i not in kept for i in range(n_focal)):
        return (
            None,
            STATUS_NOT_IDENTIFIABLE,
            f"the main effects of {a} and {b} and their product are not linearly independent of each other "
            "or of the covariates in these cells",
        )
    n_dropped = X.shape[1] - len(kept)
    if n_dropped:
        logger.info(
            "genetic_interactions: %s:%s - %d redundant nuisance column(s) dropped (%s)",
            a,
            b,
            n_dropped,
            ", ".join(names[i] for i in range(X.shape[1]) if i not in kept),
        )
        X = X[:, kept]
        penalty_vec = penalty_vec[kept]
        names = [names[i] for i in kept]
    diagnostics["n_dropped_columns"] = float(n_dropped)
    # --- guide burden: drop it when it adds nothing but instability -------
    # obs['n_guides_assigned'] is close to the row sum of the membership matrix by
    # construction. Once the pair's targets and their co-occurring neighbours are
    # all in the model, the burden column can be almost a linear function of them.
    # Keeping it then adds no information and measurably degrades calibration (on
    # the synthetic high-MOI scenario the type I error went from 0.047 to 0.072),
    # so above max_burden_vif_r2 it is dropped and the drop is recorded.
    diagnostics["burden_r2_on_design"] = float("nan")
    diagnostics["burden_dropped_collinear"] = 0.0
    if "n_guides_assigned" in names:
        j = names.index("n_guides_assigned")
        other = [i for i in range(X.shape[1]) if i != j]
        y = X[:, j]
        Z = X[:, other]
        coef, *_ = np.linalg.lstsq(Z, y, rcond=None)
        ss_tot = float(((y - y.mean()) ** 2).sum())
        r2 = 1.0 - float(((y - Z @ coef) ** 2).sum()) / ss_tot if ss_tot > 0 else 1.0
        diagnostics["burden_r2_on_design"] = r2
        if r2 > float(gcfg.max_burden_vif_r2):
            logger.info(
                "genetic_interactions: %s:%s - guide burden is %.1f%% explained by the rest of the design "
                "(> max_burden_vif_r2 %.2f); dropped",
                a,
                b,
                100 * r2,
                gcfg.max_burden_vif_r2,
            )
            X = X[:, other]
            penalty_vec = penalty_vec[other]
            names = [names[i] for i in other]
            diagnostics["burden_dropped_collinear"] = 1.0
    # --- conditioning ------------------------------------------------------
    try:
        sv = linalg.svdvals(X)
    except linalg.LinAlgError:
        return None, STATUS_NOT_IDENTIFIABLE, "the design matrix could not be factorised"
    cond = float(sv[0] / sv[-1]) if sv[-1] > 0 else float("inf")
    diagnostics["condition_number"] = cond
    diagnostics["design_rank"] = float(int(np.sum(sv > sv[0] * 1e-12)))
    diagnostics["n_design_columns"] = float(X.shape[1])
    if diagnostics["design_rank"] < X.shape[1] or not np.isfinite(cond) or cond > float(gcfg.max_condition_number):
        return (
            None,
            STATUS_NOT_IDENTIFIABLE,
            f"design is rank deficient or ill-conditioned (rank {int(diagnostics['design_rank'])}/"
            f"{X.shape[1]}, condition number {cond:.3g} > max_condition_number={gcfg.max_condition_number:g})",
        )
    if rows.size - X.shape[1] < int(gcfg.min_residual_df):
        return (
            None,
            STATUS_INSUFFICIENT,
            f"{rows.size} fitted cells for {X.shape[1]} parameters (residual df below min_residual_df="
            f"{gcfg.min_residual_df})",
        )
    # --- replicate representation -----------------------------------------
    usable: List[str] = []
    if ctx.replicate is not None:
        rep = ctx.replicate[rows]
        for lev in sorted(set(rep.tolist())):
            sel = rep == lev
            if (
                int(np.count_nonzero(sel & (xa > 0) & (xab == 0))) >= int(gcfg.min_cells_single_replicate)
                and int(np.count_nonzero(sel & (xb > 0) & (xab == 0))) >= int(gcfg.min_cells_single_replicate)
                and int(np.count_nonzero(sel & (xab > 0))) >= int(gcfg.min_cells_joint_replicate)
                and int(np.count_nonzero(sel & (xa == 0) & (xb == 0))) >= int(gcfg.min_cells_single_replicate)
            ):
                usable.append(str(lev))
    counts["n_usable_replicates"] = len(usable)
    counts["n_batches_ab"] = (
        int(len(set(ctx.batch[rows][xab > 0].tolist()))) if ctx.batch is not None else 0
    )
    counts["n_batches_fitted"] = int(len(set(ctx.batch[rows].tolist()))) if ctx.batch is not None else 0
    design = _PairDesign(
        a=a,
        b=b,
        rows=rows,
        X=X,
        penalty=penalty_vec,
        col_names=names,
        counts=counts,
        diagnostics=diagnostics,
        usable_replicates=usable,
    )
    # --- coverage and confounding -----------------------------------------
    small = [
        (k, counts[k], thr)
        for k, thr in (
            ("n_cells_a_only", int(gcfg.min_cells_single)),
            ("n_cells_b_only", int(gcfg.min_cells_single)),
            ("n_cells_ab", int(gcfg.min_cells_joint)),
        )
        if counts[k] < thr
    ]
    if small:
        return design, STATUS_INSUFFICIENT, "; ".join(f"{k}={v} < {thr}" for k, v, thr in small)
    if counts["n_batches_fitted"] > 1 and counts["n_batches_ab"] == 1:
        return (
            design,
            STATUS_CONFOUNDED,
            f"every {a}+{b} cell is in a single {gcfg.batch_key} level while the fitted cells span "
            f"{counts['n_batches_fitted']}: the interaction is not separable from that batch",
        )
    if gcfg.require_replicates and len(usable) < int(gcfg.min_replicates):
        return (
            design,
            STATUS_EXPLORATORY,
            f"{len(usable)} replicate(s) carry all four design groups (min_replicates="
            f"{gcfg.min_replicates}); cell-level inference only",
        )
    if len(usable) < int(gcfg.min_replicates):
        return design, STATUS_EXPLORATORY, "no biological-replicate structure: within-screen inference only"
    return design, STATUS_TESTABLE, ""


# ===========================================================================
# Estimation
# ===========================================================================

#: Below this many resampling blocks the pair-level omnibus null is coarse.
_MIN_BLOCKS_FOR_OMNIBUS = 10


class _Fit:
    """Factorised design: coefficients, robust SE and the restricted null."""

    def __init__(self, X: np.ndarray, penalty: np.ndarray, interaction_col: int):
        self.X = X
        self.penalty = penalty
        self.k = interaction_col
        n, p = X.shape
        A = X.T @ X
        A[np.diag_indices_from(A)] += penalty
        self.factor = linalg.cho_factor(A, lower=False, check_finite=False)
        self.Ainv = linalg.cho_solve(self.factor, np.eye(p), check_finite=False)
        self.n = n
        self.p = p
        # Effective residual df: n - tr(H), tr(H) = p - tr(Ainv @ diag(penalty)).
        self.df_model = float(p - float(np.sum(np.diag(self.Ainv) * penalty)))
        self.resid_df = float(n - self.df_model)
        # Row of A^-1 for each reported coefficient, pushed through X once.
        self.report = [0, 1, interaction_col]
        self.W = X @ self.Ainv[self.report, :].T  # n x 3
        # Leverages of the smoother X A^-1 X', for the HC3 correction. The product
        # column of an unbalanced pair puts high leverage on the few double cells,
        # and HC1 then underestimates its standard error.
        self.leverage = np.clip(np.einsum("ij,ij->i", X @ self.Ainv, X), 0.0, 0.999)

    def coef(self, Y: np.ndarray) -> np.ndarray:
        return linalg.cho_solve(self.factor, self.X.T @ Y, check_finite=False)

    def residuals(self, Y: np.ndarray, beta: np.ndarray) -> np.ndarray:
        return Y - self.X @ beta

    def robust_se(self, E: np.ndarray, clusters: Optional[np.ndarray], se_type: str = "hc3") -> np.ndarray:
        """Heteroscedasticity-robust standard errors of the three reported coefficients.

        ``hc3`` (default) divides each residual by ``1 - h_i`` before squaring.
        In a pair with few double-perturbation cells the product column carries
        high leverage there, and the uncorrected ``hc1`` form underestimates its
        standard error by roughly ten per cent, which shows up directly as an
        inflated type I error. ``clusters`` switches to the cluster-robust form.
        """
        n = self.n
        if se_type == "hc3":
            Eadj = E / (1.0 - self.leverage)[:, None]
            scale = 1.0
        else:
            Eadj = E
            scale = n / max(n - self.df_model, 1.0)
        if clusters is None:
            S = (self.W**2).T @ (Eadj**2)  # 3 x G
        else:
            levels = np.unique(clusters)
            S = np.zeros((3, E.shape[1]))
            for lev in levels:
                sel = clusters == lev
                Z = self.W[sel].T @ Eadj[sel]
                S += Z**2
            c = levels.size
            scale = scale * (c / max(c - 1.0, 1.0))
        return np.sqrt(np.maximum(S * scale, 0.0))


def _t_stat(coef: np.ndarray, se: np.ndarray) -> np.ndarray:
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(se > 0, coef / se, np.where(coef != 0, np.copysign(np.inf, coef), 0.0))


@dataclass
class _PairFit:
    """Per-gene estimates of one pair, accumulated over gene chunks."""

    effect: np.ndarray
    se: np.ndarray
    tstat: np.ndarray
    main_a: np.ndarray
    main_b: np.ndarray
    group_means: Dict[str, np.ndarray]
    null_t: np.ndarray  # resamples x genes
    resid_df: float
    n_columns: int
    n_blocks: int = 0
    rep_effect: Optional[np.ndarray] = None
    rep_se: Optional[np.ndarray] = None
    rep_t: Optional[np.ndarray] = None
    rep_n: int = 0
    effect_no_burden: Optional[np.ndarray] = None


def _pair_seed(cfg: Config, a: str, b: str) -> int:
    """Deterministic bootstrap seed for one pair.

    The resampling draw has to be a function of the *pair* and the configured
    seed and of nothing else, so that a reported p-value can be regenerated.
    Python's built-in ``hash()`` cannot be used for this: string hashing is
    salted per process (PEP 456), so the same pair gets a different seed on
    every run and ``run.seed`` controls nothing. This reuses the repository's
    existing stable derivation, :func:`compute.derive_seed`, which takes a
    SHA-256 digest of ``f"{base_seed}_{identifier}"``.

    The identifier is the two target names sorted and joined, so that A+B and
    B+A derive the *same* seed: they are one hypothesis, and the pair-order
    invariance of the result must extend to the resampling, not only to the
    point estimate.
    """
    base = int(cfg.genetic_interactions.seed if cfg.genetic_interactions.seed is not None else cfg.run.seed)
    return derive_seed(base, "|".join(sorted((str(a), str(b)))))


def _multipliers(rng: np.random.Generator, n_blocks: int, n_resamples: int, kind: str) -> np.ndarray:
    """Wild-bootstrap multipliers, one per (block, resample); mean 0, variance 1.

    ``gaussian`` (the default) is required for the pair-level omnibus. With
    Rademacher weights ``v`` every ``v^2`` is exactly 1, so the diagonal part of
    a sum-of-squares statistic is the *same number* in every resample and the
    null distribution of ``sum_g t_g^2`` is far too narrow -- the omnibus p-value
    then sits at its floor about half the time under a true null. Gaussian
    weights let ``v^2`` vary, which restores the dispersion.
    """
    if kind == "rademacher":
        return rng.integers(0, 2, size=(n_blocks, n_resamples)).astype(np.float64) * 2.0 - 1.0
    return rng.standard_normal(size=(n_blocks, n_resamples))


def _fit_pair(
    expr: ad.AnnData, cfg: Config, ctx: _Context, design: _PairDesign
) -> _PairFit:
    """Fit one pair over all selected genes, with the restricted resampling null."""
    gcfg = cfg.genetic_interactions
    X = design.X
    rows = design.rows
    k = design.col_names.index(f"interaction[{design.a}:{design.b}]")
    fit = _Fit(X, design.penalty, k)
    keep0 = [j for j in range(X.shape[1]) if j != k]
    fit0 = _Fit(X[:, keep0], design.penalty[keep0], 0)  # reduced model (no interaction)
    w = fit.W[:, 2]
    blocks = ctx.blocks[rows]
    block_levels = np.unique(blocks)
    n_blocks = block_levels.size
    B = int(gcfg.n_resamples)
    rng = np.random.default_rng(_pair_seed(cfg, design.a, design.b))
    V = _multipliers(rng, n_blocks, B, str(gcfg.resample_weights))
    se_clusters = ctx.se_clusters[rows] if ctx.se_clusters is not None else None
    xa = X[:, 0] > 0
    xb = X[:, 1] > 0
    masks = {
        "reference": ~xa & ~xb,
        "a_only": xa & ~xb,
        "b_only": xb & ~xa,
        "ab": xa & xb,
    }
    G = len(ctx.genes)
    effect = np.empty(G)
    se = np.empty(G)
    main_a = np.empty(G)
    main_b = np.empty(G)
    group_means = {g: np.empty(G) for g in masks}
    null_t = np.empty((B, G), dtype=np.float32)
    effect_no_burden = None
    fit_nb = None
    #: When the burden column was dropped as collinear the primary model already is
    #: the model without it, so the sensitivity estimate is the primary estimate.
    burden_in_design = "n_guides_assigned" in design.col_names
    if gcfg.burden_sensitivity and burden_in_design:
        drop = design.col_names.index("n_guides_assigned")
        keep_nb = [j for j in range(X.shape[1]) if j != drop]
        try:
            fit_nb = _Fit(X[:, keep_nb], design.penalty[keep_nb], keep_nb.index(k))
            effect_no_burden = np.empty(G)
        except linalg.LinAlgError:
            fit_nb = None
    chunk = int(cfg.scaling.effect_gene_chunk)
    block = _cell_block(ctx, rows)
    for start in range(0, G, chunk):
        stop = min(start + chunk, G)
        Y = _dense_chunk(ctx, block, slice(start, stop))
        beta = fit.coef(Y)
        E = fit.residuals(Y, beta)
        se_block = fit.robust_se(E, se_clusters, str(gcfg.se_type))
        effect[start:stop] = beta[k]
        main_a[start:stop] = beta[0]
        main_b[start:stop] = beta[1]
        se[start:stop] = se_block[2]
        for name, m in masks.items():
            group_means[name][start:stop] = Y[m].mean(axis=0) if m.any() else np.nan
        # restricted null: reduced-model fit + multiplier-weighted residuals
        beta0 = fit0.coef(Y)
        # Restricted residuals, leverage-corrected (the HC3 form of the wild
        # bootstrap). Fitted residuals are shrunk by 1 - h_i; with a
        # near-collinear nuisance column (guide burden is close to the membership
        # row sum) the leverages are large, the uncorrected residuals make the
        # null too narrow, and the test becomes anti-conservative.
        r = (Y - fit0.X @ beta0) / (1.0 - fit0.leverage)[:, None]
        Q = np.zeros((n_blocks, stop - start))
        wr = r * w[:, None]
        for bi, lev in enumerate(block_levels):
            Q[bi] = wr[blocks == lev].sum(axis=0)
        null_beta = V.T @ Q  # B x genes
        with np.errstate(divide="ignore", invalid="ignore"):
            null_t[:, start:stop] = np.where(se_block[2] > 0, null_beta / se_block[2], 0.0).astype(np.float32)
        if fit_nb is not None:
            beta_nb = fit_nb.coef(Y)
            effect_no_burden[start:stop] = beta_nb[fit_nb.k]
        del Y, E, beta, beta0, r, wr, Q, null_beta
    if effect_no_burden is None and gcfg.burden_sensitivity and ctx.n_guides is not None:
        effect_no_burden = effect.copy()
    tstat = _t_stat(effect, se)
    out = _PairFit(
        effect=effect,
        se=se,
        tstat=tstat,
        main_a=main_a,
        main_b=main_b,
        group_means=group_means,
        null_t=null_t,
        resid_df=fit.resid_df,
        n_columns=X.shape[1],
        n_blocks=int(n_blocks),
        effect_no_burden=effect_no_burden,
    )
    if len(design.usable_replicates) >= int(gcfg.min_replicates):
        _replicate_inference(expr, cfg, ctx, design, out)
    return out


def _replicate_inference(
    expr: ad.AnnData, cfg: Config, ctx: _Context, design: _PairDesign, out: _PairFit
) -> None:
    """Fit the same model inside each usable replicate; combine with a one-sample t."""
    rep = ctx.replicate[design.rows]
    G = len(ctx.genes)
    per_rep: List[np.ndarray] = []
    used: List[str] = []
    chunk = int(cfg.scaling.effect_gene_chunk)
    for lev in design.usable_replicates:
        sel = np.flatnonzero(rep == lev)
        Xr = design.X[sel]
        keep = [j for j, name in enumerate(design.col_names) if np.ptp(Xr[:, j]) > 0 or name == "intercept"]
        k_local = [design.col_names[j] for j in keep].index(f"interaction[{design.a}:{design.b}]")
        try:
            fit = _Fit(Xr[:, keep], design.penalty[keep], k_local)
        except linalg.LinAlgError:
            logger.info("genetic_interactions: %s:%s replicate %s is singular - dropped", design.a, design.b, lev)
            continue
        if fit.resid_df < 1:
            continue
        vals = np.empty(G)
        rep_block = _cell_block(ctx, design.rows[sel])
        for start in range(0, G, chunk):
            stop = min(start + chunk, G)
            Y = _dense_chunk(ctx, rep_block, slice(start, stop))
            vals[start:stop] = fit.coef(Y)[k_local]
        per_rep.append(vals)
        used.append(str(lev))
    if len(per_rep) < int(cfg.genetic_interactions.min_replicates):
        return
    Breps = np.vstack(per_rep)
    R = Breps.shape[0]
    mean = Breps.mean(axis=0)
    sd = Breps.std(axis=0, ddof=1)
    se = sd / math.sqrt(R)
    out.rep_effect = mean
    out.rep_se = se
    out.rep_t = _t_stat(mean, se)
    out.rep_n = R
    logger.info(
        "genetic_interactions: %s:%s replicate-level inference over %d replicates (%s)",
        design.a,
        design.b,
        R,
        ", ".join(used),
    )


# ===========================================================================
# Interpretation
# ===========================================================================


def _pattern(n_pos: int, n_neg: int) -> str:
    if n_pos == 0 and n_neg == 0:
        return PATTERN_ADDITIVE
    if n_pos and n_neg:
        return PATTERN_MIXED
    return PATTERN_POSITIVE if n_pos else PATTERN_NEGATIVE


_LIMITATION = (
    "Statistical departure from the fitted additive null on the stated response scale. "
    "It is not evidence of a physical interaction, of a direct regulatory link, or of a "
    "causal mechanism; the sign of the departure alone does not establish synergy, "
    "antagonism, buffering or rescue, which also depend on the direction and size of the "
    "individual effects."
)


# ===========================================================================
# Negative-control pseudo-pairs
# ===========================================================================

def _add_pseudo_targets(expr: ad.AnnData, cfg: Config, mem: _Membership) -> List[str]:
    """Append non-targeting guides as pseudo-targets; return their names.

    A pair ``(real target, NTC guide)`` has a real main effect and, by
    construction, **no** interaction. The call rate on such pairs is the
    stage's negative-control calibration. They live in their own BH family and
    never enter the reported tables of real pairs -- the convention the
    enrichment and distance stages already use for pseudo-targets.
    """
    gkey = cfg.guides.high_moi.guide_membership_obsm_key
    if gkey not in expr.obsm or "membership_guides" not in expr.uns:
        return []
    guides = [str(g) for g in expr.uns["membership_guides"]]
    if "membership_ntc_guides" in expr.uns:
        ntc = {str(g) for g in expr.uns["membership_ntc_guides"]}
    else:
        from .guides import is_non_targeting

        ntc = {g for g, flag in zip(guides, is_non_targeting(guides, cfg.guides)) if flag}
    if not ntc:
        return []
    Gm = sparse.csc_matrix(expr.obsm[gkey], dtype=np.float64)
    cols, names = [], []
    minimum = int(cfg.genetic_interactions.min_cells_single)
    for j, g in enumerate(guides):
        if g not in ntc:
            continue
        col = np.zeros(mem.n_cells)
        col[Gm.indices[Gm.indptr[j] : Gm.indptr[j + 1]]] = 1.0
        if col.sum() >= minimum:
            cols.append(col)
            names.append(PSEUDO_PREFIX + g)
    if not cols:
        return []
    mem.matrix = sparse.csc_matrix(sparse.hstack([mem.matrix, sparse.csc_matrix(np.column_stack(cols))]))
    mem.targets = list(mem.targets) + names
    mem.pseudo_mask = np.concatenate([mem.pseudo_mask, np.ones(len(names), dtype=bool)])
    return names


def _control_pairs(cfg: Config, mem: _Membership, pseudo: List[str], real_pairs: List[Tuple[str, str]]) -> List[Tuple[str, str]]:
    """Real target x NTC pseudo-target pairs, chosen on co-occurrence alone."""
    gcfg = cfg.genetic_interactions
    if not pseudo or not gcfg.negative_control_pairs:
        return []
    reals = sorted({t for pair in real_pairs for t in pair})
    if not reals:
        return []
    pos = {t: j for j, t in enumerate(mem.targets)}
    out: List[Tuple[Tuple[str, str], int]] = []
    M = mem.matrix
    for a in reals:
        ca = np.zeros(mem.n_cells)
        ja = pos[a]
        ca[M.indices[M.indptr[ja] : M.indptr[ja + 1]]] = 1.0
        for p in pseudo:
            jp = pos[p]
            cp = np.zeros(mem.n_cells)
            cp[M.indices[M.indptr[jp] : M.indptr[jp + 1]]] = 1.0
            joint = int(np.count_nonzero((ca > 0) & (cp > 0)))
            if joint >= int(gcfg.min_cells_joint):
                out.append(((a, p), joint))
    out.sort(key=lambda kv: (-kv[1], kv[0]))
    return [pair for pair, _ in out[: int(gcfg.max_control_pairs)]]


# ===========================================================================
# Public entry point
# ===========================================================================


def _representation(
    expr: ad.AnnData, cfg: Config, design: _PairDesign, mode: str, fitted: bool
) -> Dict[str, object]:
    """Distinct guides / constructs behind each design group, and the scope the design supports."""
    out: Dict[str, object] = {"n_guides_a": 0, "n_guides_b": 0, "n_constructs_ab": 0}
    obs = expr.obs
    rows = design.rows
    xa = design.X[:, 0] > 0
    xb = design.X[:, 1] > 0
    gkey = cfg.guides.high_moi.guide_membership_obsm_key
    if gkey in expr.obsm and "membership_guides" in expr.uns and "membership_guide_targets" in expr.uns:
        guides = [str(g) for g in expr.uns["membership_guides"]]
        gt = [str(t) for t in expr.uns["membership_guide_targets"]]
        Gm = sparse.csr_matrix(expr.obsm[gkey])[rows]
        counts = np.asarray(Gm.sum(axis=0)).ravel()
        out["n_guides_a"] = int(sum(1 for j, t in enumerate(gt) if t == design.a and counts[j] > 0))
        out["n_guides_b"] = int(sum(1 for j, t in enumerate(gt) if t == design.b and counts[j] > 0))
        del guides
    identifies_pair = False
    for col in ("pair_assignment", "guide_id"):
        if col in obs.columns:
            vals = obs[col].astype(str).to_numpy()[rows]
            joint = set(vals[xa & xb].tolist())
            out["n_constructs_ab"] = int(len(joint))
            # A label that also appears on a single-target arm is naming a guide,
            # not the construct that delivers the pair. Counting those as
            # distinct constructs would manufacture replication that is not
            # there, so the scope is left unanswered instead.
            singles = set(vals[(xa & ~xb) | (xb & ~xa)].tolist())
            identifies_pair = bool(joint) and not (joint & singles)
            break
    out["interaction_scope"] = _scope(mode, int(out["n_constructs_ab"]), identifies_pair, fitted)
    return out


def _scope(mode: str, n_constructs_ab: int, identifies_pair: bool, fitted: bool) -> str:
    """Which population an estimate for this pair may be generalised to.

    The rule is identifiability, not a quality threshold. One construct means a
    construct-specific offset occupies the same column of the design as the
    interaction; two or more means it does not. Nothing here is tuned, and no
    count other than the one/many boundary is used.
    """
    if not fitted:
        return SCOPE_UNKNOWN
    if mode == MODE_HIGH_MOI:
        return SCOPE_INDEPENDENT
    if not identifies_pair:
        return SCOPE_UNKNOWN
    if n_constructs_ab >= 2:
        return SCOPE_CONSTRUCT_REPLICATED
    if n_constructs_ab == 1:
        return SCOPE_CONSTRUCT
    return SCOPE_UNKNOWN


def run_genetic_interactions(expr: ad.AnnData, cfg: Config) -> Optional[InteractionResults]:
    """Run the pairwise genetic interaction stage; ``None`` when nothing is testable."""
    gcfg = cfg.genetic_interactions
    if int(gcfg.max_order) != 2:
        raise ValueError(
            f"genetic_interactions.max_order: only pairwise (2) interactions are implemented, got {gcfg.max_order}"
        )
    t_start = time.time()
    mem = build_membership(expr, cfg)
    mode = resolve_mode(cfg, mem)
    carried = mem.n_targets[mem.carrier_mask]
    if carried.size == 0 or int(carried.max()) < 2:
        logger.info(
            "genetic_interactions: no cell carries two or more targets (assignment mode %r, membership source %s) "
            "- nothing to test",
            cfg.guides.assignment_mode,
            mem.source,
        )
        return None
    ctx = _build_context(expr, cfg, mem, mode)
    if not ctx.genes:
        logger.info("genetic_interactions: no genes selected - skipping")
        return None
    pairs = candidate_pairs(cfg, mem)
    pseudo = _add_pseudo_targets(expr, cfg, mem) if gcfg.negative_control_pairs else []
    controls = _control_pairs(cfg, mem, pseudo, pairs)
    logger.info(
        "genetic_interactions: mode %s, %d candidate pair(s), %d negative-control pseudo-pair(s), %d genes, "
        "response scale %s; resampling blocks: %s",
        mode,
        len(pairs),
        len(controls),
        len(ctx.genes),
        ctx.response_scale,
        ctx.block_source,
    )
    G = len(ctx.genes)
    cov_rows: List[Dict[str, object]] = []
    fits: Dict[Tuple[str, str], Tuple[_PairDesign, _PairFit, str]] = {}
    control_fits: Dict[Tuple[str, str], Tuple[_PairDesign, _PairFit]] = {}
    failures: List[str] = []
    for is_control, pair_list in ((False, pairs), (True, controls)):
        for a, b in pair_list:
            design, status, reason = _assemble_design(ctx, cfg, a, b)
            row: Dict[str, object] = {
                "target_a": a,
                "target_b": b,
                "is_negative_control_pair": is_control,
                "design_mode": mode,
                "feasibility": status,
                "reason": reason,
                "fitted": bool(design is not None and status in _FITTED_STATUSES),
                "interaction_scope": SCOPE_UNKNOWN,
            }
            if design is not None:
                row.update(design.counts)
                row.update({k: float(v) for k, v in design.diagnostics.items()})
                row.update(_representation(expr, cfg, design, mode, bool(row["fitted"])))
                row["usable_replicates"] = ";".join(design.usable_replicates)
            cov_rows.append(row)
            if design is None or status not in _FITTED_STATUSES:
                continue
            try:
                fit = _fit_pair(expr, cfg, ctx, design)
            except (linalg.LinAlgError, ValueError) as exc:  # pragma: no cover - defensive
                failures.append(f"{a}:{b}: {exc}")
                cov_rows[-1]["feasibility"] = STATUS_NOT_IDENTIFIABLE
                cov_rows[-1]["reason"] = f"model fit failed: {exc}"
                cov_rows[-1]["fitted"] = False
                cov_rows[-1]["interaction_scope"] = SCOPE_UNKNOWN
                continue
            if is_control:
                control_fits[(a, b)] = (design, fit)
            else:
                fits[(a, b)] = (design, fit, status)
    coverage = pd.DataFrame(cov_rows)
    if not fits:
        logger.info("genetic_interactions: no pair is testable - coverage table only")
        qc = _qc_table(cfg, ctx, mem, mode, coverage, {}, {}, failures, t_start, G)
        return InteractionResults(
            coverage=coverage,
            effect_matrix=pd.DataFrame(),
            significance=pd.DataFrame(),
            summary=pd.DataFrame(),
            qc=qc,
            control_significance=pd.DataFrame(),
            info={"n_candidate_pairs": len(pairs), "n_tested_pairs": 0, "design_mode": mode},
        )
    # --- calibration, p-values, global BH ---------------------------------
    med_t2 = {}
    pvals = {}
    lambdas = {}
    for key, (design, fit, status) in fits.items():
        expected = float(_tdist.ppf(0.75, fit.resid_df) ** 2)
        null2 = np.square(fit.null_t.astype(np.float64))
        lam = max(1.0, float(np.median(null2)) / expected) if null2.size else 1.0
        lambdas[key] = lam
        med_t2[key] = expected
        if fit.rep_t is not None and gcfg.inference in ("auto", "replicate") and fit.rep_n >= int(gcfg.min_replicates):
            pvals[key] = (2.0 * _tdist.sf(np.abs(fit.rep_t), max(fit.rep_n - 1, 1)), "replicate_t", "replicate")
        else:
            pvals[key] = (
                2.0 * _tdist.sf(np.abs(fit.tstat) / math.sqrt(lam), fit.resid_df),
                f"wild_bootstrap_calibrated_t(B={gcfg.n_resamples})",
                "cell",
            )
    keys = list(fits)
    flat_p = np.concatenate([pvals[k][0] for k in keys])
    if gcfg.fdr_scope == "pair":
        fdr_blocks = [benjamini_hochberg(pvals[k][0]) for k in keys]
        flat_q = np.concatenate(fdr_blocks)
    else:
        flat_q = benjamini_hochberg(flat_p)
    q_by_key = {k: flat_q[i * G : (i + 1) * G] for i, k in enumerate(keys)}
    called = flat_q < float(gcfg.fdr_alpha)
    p_threshold = float(flat_p[called].max()) if called.any() else 0.0
    # --- tables -------------------------------------------------------------
    sig_rows = []
    effect_rows = {}
    summary_rows = []
    for key in keys:
        a, b = key
        design, fit, status = fits[key]
        p, method, level = pvals[key]
        q = q_by_key[key]
        sig = (q < float(gcfg.fdr_alpha)) & (np.abs(fit.effect) > float(gcfg.min_abs_effect))
        eff = fit.rep_effect if level == "replicate" else fit.effect
        err = fit.rep_se if level == "replicate" else fit.se
        df = max(fit.rep_n - 1, 1) if level == "replicate" else fit.resid_df
        crit = float(_tdist.ppf(1.0 - float(gcfg.ci_alpha) / 2.0, df))
        effect_rows[f"{a}:{b}"] = pd.Series(eff, index=ctx.genes)
        n_pos = int((sig & (eff > 0)).sum())
        n_neg = int((sig & (eff < 0)).sum())
        # pair-level omnibus on the resampling null (always cell-level)
        obs_T = float(np.nansum(np.square(fit.tstat)))
        null_T = np.nansum(np.square(fit.null_t.astype(np.float64)), axis=1)
        p_pair = float((1 + int(np.count_nonzero(null_T >= obs_T))) / (null_T.size + 1))
        # The omnibus is a quadratic form in as many multipliers as there are
        # resampling blocks. With few blocks (a handful of replicates) its null is
        # coarse and the p-value conservative; that is stated rather than hidden.
        pair_note = (
            f"resampling omnibus over {fit.n_blocks} block(s); with fewer than "
            f"{_MIN_BLOCKS_FOR_OMNIBUS} blocks the null is coarse and this p-value is conservative"
            if fit.n_blocks < _MIN_BLOCKS_FOR_OMNIBUS
            else f"resampling omnibus over {fit.n_blocks} blocks"
        )
        null_calls = _null_calls_at(fit, lambdas[key], p_threshold, gcfg)
        emp_fdr = float(null_calls / max(int(sig.sum()), 1)) if sig.any() else float("nan")
        flags = []
        if status == STATUS_EXPLORATORY:
            flags.append("exploratory_only")
        if level == "cell":
            flags.append("within_screen_inference")
        if fit.effect_no_burden is not None:
            shift = float(np.nanmax(np.abs(fit.effect_no_burden - fit.effect))) if G else 0.0
            if shift > float(gcfg.burden_shift_warn):
                flags.append("burden_sensitive")
        flag_text = ";".join(flags)
        for gi, gene in enumerate(ctx.genes):
            if not sig[gi] and gcfg.significance_table == "significant_only":
                continue
            row = {
                "target_a": a,
                "target_b": b,
                "gene": gene,
                "interaction_effect": float(eff[gi]),
                "standard_error": float(err[gi]) if err is not None else float("nan"),
                "ci_low": float(eff[gi] - crit * err[gi]) if err is not None else float("nan"),
                "ci_high": float(eff[gi] + crit * err[gi]) if err is not None else float("nan"),
                "pval": float(p[gi]),
                "fdr": float(q[gi]),
                "significant": bool(sig[gi]),
                "inference_method": method,
                "inference_level": level,
                "response_scale": ctx.response_scale,
                "feasibility": status,
                "main_effect_a": float(fit.main_a[gi]),
                "main_effect_b": float(fit.main_b[gi]),
                "mean_reference": float(fit.group_means["reference"][gi]),
                "mean_a_only": float(fit.group_means["a_only"][gi]),
                "mean_b_only": float(fit.group_means["b_only"][gi]),
                "mean_ab_observed": float(fit.group_means["ab"][gi]),
                "mean_ab_expected_additive": float(
                    fit.group_means["a_only"][gi] + fit.group_means["b_only"][gi] - fit.group_means["reference"][gi]
                ),
                "effect_without_guide_burden": (
                    float(fit.effect_no_burden[gi]) if fit.effect_no_burden is not None else float("nan")
                ),
                "flags": flag_text,
            }
            sig_rows.append(row)
        summary_rows.append(
            {
                "target_a": a,
                "target_b": b,
                "feasibility": status,
                "design_mode": mode,
                "response_scale": ctx.response_scale,
                "n_genes_evaluated": G,
                "n_significant_positive": n_pos,
                "n_significant_negative": n_neg,
                "interaction_magnitude_rms": float(np.sqrt(np.nanmean(np.square(eff)))),
                "max_abs_interaction": float(np.nanmax(np.abs(eff))) if G else float("nan"),
                "top_gene": ctx.genes[int(np.nanargmax(np.abs(eff)))] if G else "",
                "pair_pvalue_resample": p_pair,
                "pair_test_note": pair_note,
                "n_resample_blocks": int(fit.n_blocks),
                "gc_lambda": float(lambdas[key]),
                "inference_level": level,
                "inference_method": method,
                "n_replicates_used": int(fit.rep_n),
                "empirical_fdr_of_calls": emp_fdr,
                "resample_calls_expected": float(null_calls),
                "n_cells_ab": int(design.counts["n_cells_ab"]),
                "median_minimum_detectable_effect": float(
                    np.nanmedian((crit + float(_tdist.ppf(0.8, df))) * err)
                )
                if err is not None
                else float("nan"),
                "pattern": _pattern(n_pos, n_neg),
                "interpretation": _interpretation(n_pos, n_neg, level, status),
                "limitations": _LIMITATION,
                "flags": flag_text,
            }
        )
    summary = pd.DataFrame(summary_rows)
    if not summary.empty:
        summary["pair_fdr_resample"] = benjamini_hochberg(summary["pair_pvalue_resample"].to_numpy())
        summary = summary.sort_values(
            ["n_significant_positive", "n_significant_negative", "interaction_magnitude_rms"],
            ascending=False,
            ignore_index=True,
        )
    significance = pd.DataFrame(sig_rows)
    if not significance.empty:
        significance = significance.sort_values(["fdr", "target_a", "target_b"], ignore_index=True)
    effect_matrix = pd.DataFrame(effect_rows).T
    effect_matrix.index.name = "pair"
    control_rows = []
    for (a, b), (cdesign, cfit) in control_fits.items():
        expected = float(_tdist.ppf(0.75, cfit.resid_df) ** 2)
        null2 = np.square(cfit.null_t.astype(np.float64))
        lam = max(1.0, float(np.median(null2)) / expected) if null2.size else 1.0
        p_c = 2.0 * _tdist.sf(np.abs(cfit.tstat) / math.sqrt(lam), cfit.resid_df)
        control_rows.append(
            pd.DataFrame(
                {
                    "target_a": a,
                    "target_b": b,
                    "gene": ctx.genes,
                    "interaction_effect": cfit.effect,
                    "standard_error": cfit.se,
                    "pval": p_c,
                    "gc_lambda": lam,
                }
            )
        )
    control_significance = pd.concat(control_rows, ignore_index=True) if control_rows else pd.DataFrame()
    if not control_significance.empty:
        control_significance["fdr"] = benjamini_hochberg(control_significance["pval"].to_numpy())
    qc = _qc_table(cfg, ctx, mem, mode, coverage, fits, control_fits, failures, t_start, G, p_threshold, lambdas)
    info = {
        "design_mode": mode,
        "response_scale": ctx.response_scale,
        "n_candidate_pairs": len(pairs),
        "n_tested_pairs": len(fits),
        "n_control_pairs": len(control_fits),
        "n_genes": G,
        "n_hypotheses": int(len(fits) * G),
        "n_significant_pairs_genes": int(called.sum()),
        "n_pairs_with_signal": int((summary[["n_significant_positive", "n_significant_negative"]].sum(axis=1) > 0).sum())
        if not summary.empty
        else 0,
        "membership_source": mem.source,
        "resampling_blocks": ctx.block_source,
    }
    logger.info(
        "genetic_interactions: %d/%d candidate pairs fitted; %d significant (pair, gene) hypotheses at FDR %.3g; "
        "%d pair(s) with at least one call",
        len(fits),
        len(pairs),
        int(called.sum()),
        float(gcfg.fdr_alpha),
        info["n_pairs_with_signal"],
    )
    return InteractionResults(
        coverage=coverage,
        effect_matrix=effect_matrix,
        significance=significance,
        summary=summary,
        qc=qc,
        control_significance=control_significance,
        info=info,
    )


def _null_calls_at(fit: _PairFit, lam: float, p_threshold: float, gcfg) -> float:
    """Mean number of resampled hypotheses of this pair below the realised p threshold."""
    if p_threshold <= 0 or fit.null_t.size == 0:
        return 0.0
    crit = float(_tdist.isf(p_threshold / 2.0, fit.resid_df)) * math.sqrt(lam)
    return float(np.count_nonzero(np.abs(fit.null_t) >= crit)) / fit.null_t.shape[0]


def _interpretation(n_pos: int, n_neg: int, level: str, status: str) -> str:
    base = {
        PATTERN_ADDITIVE: (
            "No departure from the additive null was detected on the tested genes. This is not evidence of "
            "additivity: see the confidence intervals and the minimum detectable effect in interaction_qc.csv."
        ),
        PATTERN_NEGATIVE: (
            "The joint response falls below the additive prediction on the called genes (negative departure). "
            "Whether this is buffering, masking or synergy depends on the direction of the individual effects, "
            "reported per gene in interaction_significance.csv."
        ),
        PATTERN_POSITIVE: (
            "The joint response exceeds the additive prediction on the called genes (positive departure). "
            "Whether this is enhancement or antagonism depends on the direction of the individual effects, "
            "reported per gene in interaction_significance.csv."
        ),
        PATTERN_MIXED: (
            "Called genes depart from the additive prediction in both directions, so the pair has no single "
            "interaction sign; inspect the per-gene table."
        ),
    }[_pattern(n_pos, n_neg)]
    if level == "cell":
        base += " Inference is within-screen (cells as units), not across biological replicates."
    if status == STATUS_EXPLORATORY:
        base += " This pair is reported as EXPLORATORY_ONLY."
    return base


def _peak_memory_mb() -> float:
    try:
        import resource

        return float(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss) / 1024.0
    except Exception:  # pragma: no cover - platform dependent
        return float("nan")


def _qc_table(
    cfg: Config,
    ctx: _Context,
    mem: _Membership,
    mode: str,
    coverage: pd.DataFrame,
    fits: Dict[Tuple[str, str], Tuple[_PairDesign, _PairFit, str]],
    control_fits: Dict[Tuple[str, str], Tuple[_PairDesign, _PairFit]],
    failures: List[str],
    t_start: float,
    n_genes: int,
    p_threshold: float = 0.0,
    lambdas: Optional[Dict[Tuple[str, str], float]] = None,
) -> pd.DataFrame:
    """metric / value diagnostics: design, calibration, negative controls, cost."""
    gcfg = cfg.genetic_interactions
    lambdas = lambdas or {}
    rows: List[Tuple[str, object]] = [
        ("design_mode", mode),
        ("membership_source", mem.source),
        ("reference_definition", mem.reference_definition),
        ("response_scale", ctx.response_scale),
        ("null_model", "additive in the two main effects on the stated response scale"),
        ("covariates", ", ".join(ctx.covariate_names) if ctx.covariate_names else "none"),
        ("batch_key", cfg.genetic_interactions.batch_key or "none"),
        ("replicate_key", cfg.genetic_interactions.replicate_key or "none"),
        ("resampling_blocks", ctx.block_source),
        ("n_resamples", int(gcfg.n_resamples)),
        ("n_cells_total", int(mem.n_cells)),
        ("n_targets", int(len(mem.targets))),
        ("n_genes_evaluated", int(n_genes)),
        ("n_candidate_pairs", int((~coverage["is_negative_control_pair"]).sum()) if not coverage.empty else 0),
    ]
    if not coverage.empty:
        real = coverage[~coverage["is_negative_control_pair"]]
        for status in (
            STATUS_TESTABLE,
            STATUS_EXPLORATORY,
            STATUS_INSUFFICIENT,
            STATUS_NOT_IDENTIFIABLE,
            STATUS_CONFOUNDED,
            STATUS_NO_REFERENCE,
            STATUS_NOT_SUPPORTED,
        ):
            rows.append((f"n_pairs_{status}", int((real["feasibility"] == status).sum())))
    rows.append(("n_pairs_fitted", int(len(fits))))
    rows.append(("n_hypotheses", int(len(fits) * n_genes)))
    rows.append(("fdr_alpha", float(gcfg.fdr_alpha)))
    rows.append(("fdr_scope", gcfg.fdr_scope))
    rows.append(("multiple_testing_family", "all (pair, gene) hypotheses of fitted real pairs" if gcfg.fdr_scope == "global" else "genes within each pair"))
    rows.append(("realised_p_threshold", p_threshold))
    if lambdas:
        vals = np.asarray(list(lambdas.values()), dtype=float)
        rows.append(("gc_lambda_median", float(np.median(vals))))
        rows.append(("gc_lambda_max", float(vals.max())))
    # --- precision ---------------------------------------------------------
    if fits:
        mde = []
        for _, fit, _ in fits.values():
            err = fit.rep_se if fit.rep_se is not None else fit.se
            df = max(fit.rep_n - 1, 1) if fit.rep_se is not None else fit.resid_df
            crit = float(_tdist.ppf(1.0 - float(gcfg.ci_alpha) / 2.0, df)) + float(_tdist.ppf(0.8, df))
            mde.append(float(np.nanmedian(crit * err)))
        rows.append(("median_minimum_detectable_effect_80pct_power", float(np.median(mde))))
    # --- negative controls -------------------------------------------------
    if control_fits:
        p_all = []
        for _, fit in control_fits.values():
            expected = float(_tdist.ppf(0.75, fit.resid_df) ** 2)
            null2 = np.square(fit.null_t.astype(np.float64))
            lam = max(1.0, float(np.median(null2)) / expected) if null2.size else 1.0
            p_all.append(2.0 * _tdist.sf(np.abs(fit.tstat) / math.sqrt(lam), fit.resid_df))
        p_all = np.concatenate(p_all)
        q_ctrl = benjamini_hochberg(p_all)
        rows += [
            ("n_negative_control_pairs", int(len(control_fits))),
            ("negative_control_hypotheses", int(p_all.size)),
            ("negative_control_frac_p_below_0.05", float(np.mean(p_all < 0.05))),
            ("negative_control_frac_p_below_0.01", float(np.mean(p_all < 0.01))),
            ("negative_control_calls_at_fdr", int((q_ctrl < float(gcfg.fdr_alpha)).sum())),
            (
                "negative_control_note",
                "pairs of a real target with a non-targeting guide, in a BH family separate from the "
                "reported pairs. The rate above is a DESCRIPTIVE DIAGNOSTIC, not a false-positive rate. "
                "In a designed two-position library, carrying the control guide in the second slot IS the "
                "event 'no second gene there', so the target-only arm is made of cells carrying the target "
                "AND some other gene, whose real effects enter the contrast. Read it as a null only on a "
                "design where it is one.",
            ),
        ]
    else:
        rows.append(("n_negative_control_pairs", 0))
    # --- guide-burden sensitivity -----------------------------------------
    if not coverage.empty and "burden_dropped_collinear" in coverage.columns:
        real_cov = coverage[~coverage["is_negative_control_pair"]]
        rows.append(
            (
                "burden_dropped_collinear_pairs",
                int(real_cov["burden_dropped_collinear"].fillna(0).sum()),
            )
        )
        r2 = pd.to_numeric(real_cov["burden_r2_on_design"], errors="coerce").dropna()
        if len(r2):
            rows.append(("burden_r2_on_design_median", float(r2.median())))
            rows.append(("burden_r2_on_design_max", float(r2.max())))
            rows.append(
                (
                    "burden_collinearity_note",
                    "obs['n_guides_assigned'] is close to the membership row sum by construction. Above "
                    f"max_burden_vif_r2 ({gcfg.max_burden_vif_r2}) it is dropped from that pair's model: it "
                    "adds no information there and degrades calibration.",
                )
            )
    shifts = [
        float(np.nanmax(np.abs(fit.effect_no_burden - fit.effect)))
        for _, fit, _ in fits.values()
        if fit.effect_no_burden is not None
    ]
    if shifts:
        rows += [
            ("burden_sensitivity_pairs", len(shifts)),
            ("burden_sensitivity_max_abs_shift", float(np.max(shifts))),
            ("burden_sensitivity_median_abs_shift", float(np.median(shifts))),
            (
                "burden_sensitivity_note",
                "largest change in an interaction estimate when obs['n_guides_assigned'] is dropped from the "
                "model. Guide burden is associated with carrying two targets by construction, so including it "
                "changes the estimand; this is reported, not assumed harmless.",
            ),
        ]
    rows += [
        ("n_model_fit_failures", len(failures)),
        ("model_fit_failures", "; ".join(failures) if failures else "none"),
        ("runtime_seconds", round(time.time() - t_start, 1)),
        ("peak_memory_mb", round(_peak_memory_mb(), 1)),
    ]
    out = pd.DataFrame(rows, columns=["metric", "value"])
    out["value"] = out["value"].astype(str)
    return out
