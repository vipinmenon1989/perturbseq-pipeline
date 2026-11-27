"""Synthetic heterogeneous Perturb-seq data with known ground truth.

Used by the cell-type, replicate-aware and composition tests. Everything is
deterministic for a given seed, so a failure is reproducible.

The generator builds cells belonging to several cell types across several
experimental units, and applies perturbation effects that are *known* by
construction:

``global``
    the target shifts a gene set in every cell type;
``context``
    the target shifts a gene set in one cell type only;
``null``
    the target does nothing;
``composition``
    the target changes how many cells of a type there are, without changing
    expression within any type.

The point of these is to be able to tell a real detection from a false one, not
to look like a real experiment.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

#: Default identities and their marker genes.
DEFAULT_CELL_TYPES = ("progenitor", "intermediate", "neuron")


@dataclass
class SyntheticSpec:
    """What to build."""

    n_genes: int = 300
    cell_types: Sequence[str] = DEFAULT_CELL_TYPES
    #: Independent experimental units (pools / organoids / donors).
    n_units: int = 6
    #: Units per batch, so that batch is a strict super-set of unit.
    units_per_batch: int = 3
    n_cells_per_unit_per_type: int = 120
    n_control_cells_per_unit: int = 90
    #: target -> effect kind ('global', 'context', 'null', 'composition').
    targets: Dict[str, str] = field(
        default_factory=lambda: {
            "GLOBAL1": "global",
            "CONTEXT1": "context",
            "NULL1": "null",
        }
    )
    #: Cell type a 'context' effect is confined to.
    context_cell_type: str = "neuron"
    #: Genes affected per effect, taken from the front of the response block.
    n_effect_genes: int = 25
    #: Log-space shift applied to affected genes.
    effect_size: float = 1.2
    #: Fraction by which a 'composition' target changes its cell type's share.
    composition_shift: float = 0.5
    composition_cell_type: str = "progenitor"
    #: Mean library size; counts are Poisson around the per-gene rate.
    mean_counts: float = 1500.0
    #: Between-unit variability of the baseline expression (log scale).
    unit_effect_sd: float = 0.25
    #: Between-unit variability of the *perturbation* effect itself.
    effect_heterogeneity_sd: float = 0.0
    seed: int = 0
    n_guides_per_target: int = 1


def _marker_blocks(spec: SyntheticSpec) -> Dict[str, np.ndarray]:
    """Gene blocks: identity markers first, then the perturbation-response block."""
    n_types = len(spec.cell_types)
    per_type = max(10, spec.n_genes // (n_types + 3))
    blocks = {}
    start = 0
    for name in spec.cell_types:
        blocks[name] = np.arange(start, start + per_type)
        start += per_type
    blocks["_response"] = np.arange(start, spec.n_genes)
    return blocks


def make_synthetic_heterogeneous(spec: Optional[SyntheticSpec] = None) -> ad.AnnData:
    """Build the dataset described by ``spec``, with ground truth in ``uns``."""
    spec = spec or SyntheticSpec()
    rng = np.random.default_rng(spec.seed)
    blocks = _marker_blocks(spec)
    response = blocks["_response"]
    effect_genes = response[: spec.n_effect_genes]

    gene_names = [f"GENE{i:04d}" for i in range(spec.n_genes)]
    # Give each target a gene of its own so that own-transcript behaviour can be
    # exercised without assuming a knockout lowers it.
    for i, target in enumerate(spec.targets):
        gene_names[response[-(i + 1)]] = target

    base_rate = rng.lognormal(mean=-1.0, sigma=0.8, size=spec.n_genes)
    rows: List[np.ndarray] = []
    obs_records: List[dict] = []

    labels = list(spec.cell_types)
    targets = list(spec.targets)

    for unit_index in range(spec.n_units):
        unit = f"unit{unit_index + 1}"
        batch = f"batch{unit_index // max(spec.units_per_batch, 1) + 1}"
        unit_shift = rng.normal(0.0, spec.unit_effect_sd, size=spec.n_genes)

        def emit(cell_type: str, target: str, klass: str, n_cells: int) -> None:
            if n_cells <= 0:
                return
            rate = np.log(base_rate) + unit_shift
            # identity markers
            rate = rate.copy()
            rate[blocks[cell_type]] += 1.5
            kind = spec.targets.get(target, "null")
            if klass == "targeting" and kind in ("global", "context"):
                applies = kind == "global" or cell_type == spec.context_cell_type
                if applies:
                    size = spec.effect_size
                    if spec.effect_heterogeneity_sd > 0:
                        size = size + rng.normal(0.0, spec.effect_heterogeneity_sd)
                    rate[effect_genes] += size
            lam = np.exp(rate)
            lam = lam / lam.sum() * spec.mean_counts
            counts = rng.poisson(lam[None, :], size=(n_cells, spec.n_genes))
            rows.append(counts)
            guide = target
            for j in range(n_cells):
                if klass == "targeting" and spec.n_guides_per_target > 1:
                    guide = f"{target}_g{j % spec.n_guides_per_target + 1}"
                obs_records.append(
                    {
                        "cell_type_truth": cell_type,
                        "target_gene": target,
                        "perturbation_class": klass,
                        "guide_id": guide,
                        "unit": unit,
                        "batch": batch,
                    }
                )

        for cell_type in labels:
            for target in targets:
                n = spec.n_cells_per_unit_per_type
                if spec.targets[target] == "composition" and cell_type == spec.composition_cell_type:
                    n = int(round(n * (1 + spec.composition_shift)))
                emit(cell_type, target, "targeting", n)
            emit(cell_type, "non-targeting", "non-targeting", spec.n_control_cells_per_unit)

    X = sp.csr_matrix(np.vstack(rows).astype(np.float32))
    obs = pd.DataFrame(obs_records)
    obs.index = pd.Index([f"cell{i:06d}" for i in range(X.shape[0])], name=None)
    for col in obs.columns:
        obs[col] = pd.Categorical(obs[col])
    var = pd.DataFrame(index=pd.Index(gene_names))
    var["highly_variable"] = False
    var.iloc[response, var.columns.get_loc("highly_variable")] = True

    adata = ad.AnnData(X=X, obs=obs, var=var)
    adata.layers["counts"] = X.copy()
    totals = np.asarray(X.sum(axis=1)).ravel()
    norm = sp.csr_matrix(X.multiply(1e4 / np.maximum(totals, 1)[:, None]))
    norm.data = np.log1p(norm.data)
    adata.layers["lognorm"] = norm.astype(np.float32)
    # A real PCA of the expression, so the embedding carries the perturbation
    # signal. A synthetic "embedding" built only from cell-type centroids would
    # make every distance-based test pass or fail for the wrong reason: the
    # perturbation effect simply would not be in the representation.
    from sklearn.decomposition import TruncatedSVD

    n_comp = min(10, min(adata.shape) - 1)
    svd = TruncatedSVD(n_components=n_comp, random_state=spec.seed)
    pcs = svd.fit_transform(adata.layers["lognorm"])
    adata.obsm["X_pca"] = np.asarray(pcs, dtype=float)
    # A 2-D view for plotting only; never used for statistics.
    adata.obsm["X_umap"] = adata.obsm["X_pca"][:, :2].copy()

    adata.uns["ground_truth"] = {
        "targets": dict(spec.targets),
        "context_cell_type": spec.context_cell_type,
        "effect_genes": [gene_names[i] for i in effect_genes],
        "effect_size": spec.effect_size,
        "composition_cell_type": spec.composition_cell_type,
        "composition_shift": spec.composition_shift,
        "n_units": spec.n_units,
        "seed": spec.seed,
    }
    return adata
