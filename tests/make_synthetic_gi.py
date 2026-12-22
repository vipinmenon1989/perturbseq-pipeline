"""Synthetic data with a *known* pairwise genetic interaction.

The generator writes the response directly on the scale the interaction stage
models (``layers['lognorm']``), so the ground truth is exact: for cell ``c``
and gene ``g``

    lognorm[c, g] = base[g]
                  + effect_A[g] * 1[c carries A]
                  + effect_B[g] * 1[c carries B]
                  + interaction[g] * 1[c carries both]
                  + batch[g, lane(c)]
                  + replicate[g, rep(c)]
                  + noise

so a correct estimator must return ``interaction[g]`` and nothing else. Pairs
are configured one by one, which lets a single object hold an additive pair, a
positive pair, a negative pair, a perfectly co-occurring (non-identifiable)
pair and a rare (under-covered) pair at the same time.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

NTC_LABEL = "non-targeting"


@dataclass
class PairSpec:
    """One designed pair in the synthetic screen."""

    a: str
    b: str
    #: Cells in the A-only, B-only and A+B groups.
    n_a: int = 120
    n_b: int = 120
    n_ab: int = 120
    #: Interaction size applied to the first ``n_interaction_genes`` genes.
    interaction: float = 0.0
    n_interaction_genes: int = 20
    #: Main effects of A and B (applied to their own blocks of genes).
    effect_a: float = 0.8
    effect_b: float = -0.6
    n_effect_genes: int = 40
    #: ``True`` makes every A cell also a B cell (structurally non-identifiable).
    perfectly_cooccurring: bool = False


@dataclass
class GISynthetic:
    adata: ad.AnnData
    truth: pd.DataFrame
    pairs: List[PairSpec]
    genes: List[str]


def make_gi_dataset(
    pairs: Sequence[PairSpec],
    *,
    n_genes: int = 120,
    n_reference: int = 400,
    n_lanes: int = 2,
    n_replicates: int = 0,
    noise: float = 0.35,
    base_expression: float = 4.5,
    batch_shift: float = 0.25,
    seed: int = 0,
    high_moi_background: int = 0,
    n_ntc_guides: int = 3,
    constant_guide_burden: bool = True,
) -> GISynthetic:
    """Build the object. ``high_moi_background`` adds random extra targets per cell."""
    rng = np.random.default_rng(seed)
    genes = [f"GENE{i:04d}" for i in range(n_genes)]
    targets: List[str] = []
    for spec in pairs:
        for t in (spec.a, spec.b):
            if t not in targets:
                targets.append(t)
    background = [f"BG{i}" for i in range(high_moi_background)]
    all_targets = targets + background

    rows: List[Dict[str, object]] = []

    def add(group: str, carried: Sequence[str], n: int, pair: str) -> None:
        for _ in range(n):
            rows.append({"group": group, "carried": tuple(sorted(set(carried))), "pair": pair})

    add("reference", (), n_reference, "")
    for spec in pairs:
        key = f"{spec.a}:{spec.b}"
        if spec.perfectly_cooccurring:
            add("ab", (spec.a, spec.b), spec.n_a + spec.n_ab, key)
            add("b_only", (spec.b,), spec.n_b, key)
        else:
            add("a_only", (spec.a,), spec.n_a, key)
            add("b_only", (spec.b,), spec.n_b, key)
            add("ab", (spec.a, spec.b), spec.n_ab, key)
    n_cells = len(rows)
    order = rng.permutation(n_cells)
    rows = [rows[i] for i in order]

    # --- per-gene truth -----------------------------------------------------
    base = rng.normal(base_expression, 0.25, size=n_genes)
    effect_a: Dict[str, np.ndarray] = {}
    effect_b: Dict[str, np.ndarray] = {}
    interaction: Dict[str, np.ndarray] = {}
    for k, spec in enumerate(pairs):
        ea = np.zeros(n_genes)
        eb = np.zeros(n_genes)
        it = np.zeros(n_genes)
        start = (k * 7) % max(n_genes - spec.n_effect_genes, 1)
        ea[start : start + spec.n_effect_genes] = spec.effect_a
        eb[start + 3 : start + 3 + spec.n_effect_genes] = spec.effect_b
        it[:: max(n_genes // max(spec.n_interaction_genes, 1), 1)][: spec.n_interaction_genes] = spec.interaction
        effect_a[spec.a] = effect_a.get(spec.a, np.zeros(n_genes)) + ea
        effect_b[spec.b] = effect_b.get(spec.b, np.zeros(n_genes)) + eb
        interaction[f"{spec.a}:{spec.b}"] = it

    lanes = np.array([f"lane{(i % n_lanes) + 1}" for i in range(n_cells)])
    lane_effect = rng.normal(0.0, batch_shift, size=(n_lanes, n_genes))
    if n_replicates:
        reps = np.array([f"rep{(i % n_replicates) + 1}" for i in range(n_cells)])
        rep_effect = rng.normal(0.0, batch_shift / 2.0, size=(n_replicates, n_genes))
    else:
        reps = None

    carried_sets: List[List[str]] = []
    Y = np.empty((n_cells, n_genes))
    for i, row in enumerate(rows):
        carried = list(row["carried"])
        if background and rng.random() < 0.5:
            extra = rng.choice(background, size=rng.integers(1, min(3, len(background)) + 1), replace=False)
            carried = sorted(set(carried) | set(extra.tolist()))
        carried_sets.append(carried)
        y = base.copy()
        for t in carried:
            if t in effect_a:
                y = y + effect_a[t]
            if t in effect_b:
                y = y + effect_b[t]
        for spec in pairs:
            if spec.a in carried and spec.b in carried:
                y = y + interaction[f"{spec.a}:{spec.b}"]
        y = y + lane_effect[int(lanes[i][-1]) - 1]
        if reps is not None:
            y = y + rep_effect[int(reps[i][-1]) - 1]
        Y[i] = y + rng.normal(0.0, noise, size=n_genes)
    # The response must stay non-negative so it can be turned back into counts.
    # *Clipping* would create non-additivity that is not in ``truth`` and would be
    # correctly detected as an interaction; a single global offset cannot, because
    # every contrast here is a difference of group means. So shift, never clip.
    if Y.min() < 0.0:
        Y = Y + (-Y.min() + 0.05)

    # --- membership ---------------------------------------------------------
    col = {t: j for j, t in enumerate(all_targets + [NTC_LABEL])}
    r_idx, c_idx = [], []
    for i, carried in enumerate(carried_sets):
        if carried:
            for t in carried:
                r_idx.append(i)
                c_idx.append(col[t])
        else:
            r_idx.append(i)
            c_idx.append(col[NTC_LABEL])
    M = sparse.csr_matrix(
        (np.ones(len(r_idx), dtype=np.int8), (np.asarray(r_idx), np.asarray(c_idx))),
        shape=(n_cells, len(col)),
        dtype=np.int8,
    )
    # One guide per target plus several distinct non-targeting guides.
    guide_names = [f"{t}_g1" for t in all_targets] + [f"NTC_{k}" for k in range(n_ntc_guides)]
    guide_targets = list(all_targets) + [NTC_LABEL] * n_ntc_guides
    gcol = {g: j for j, g in enumerate(guide_names)}
    gr, gc = [], []
    for i, carried in enumerate(carried_sets):
        slots = [f"{t}_g1" for t in carried]
        if constant_guide_burden:
            # A designed dual-guide library puts exactly two guides in every cell:
            # target+target, target+NTC or NTC+NTC. Guide burden is then constant,
            # which is what keeps it from standing in for the product term.
            while len(slots) < 2:
                slots.append(f"NTC_{(i + len(slots)) % n_ntc_guides}")
            slots = slots[:2]
        elif not slots:
            slots = [f"NTC_{i % n_ntc_guides}"]
        for g in dict.fromkeys(slots):
            gr.append(i)
            gc.append(gcol[g])
    GM = sparse.csr_matrix(
        (np.ones(len(gr), dtype=np.int8), (np.asarray(gr), np.asarray(gc))),
        shape=(n_cells, len(gcol)),
        dtype=np.int8,
    )
    n_targets_assigned = np.asarray(M[:, : len(all_targets)].sum(axis=1)).ravel()
    obs = pd.DataFrame(
        {
            "lane_id": lanes,
            "total_counts": rng.lognormal(9.0, 0.25, size=n_cells),
            "n_guides_assigned": np.asarray(GM.sum(axis=1)).ravel().astype(float),
            "n_targets_assigned": n_targets_assigned.astype(int),
            "is_ntc_only": n_targets_assigned == 0,
            "perturbation_class": np.where(n_targets_assigned > 0, "targeting", "non-targeting"),
            "target_gene": [c[0] if c else NTC_LABEL for c in carried_sets],
            "guide_id": [f"{c[0]}_g1" if c else "NTC_0" for c in carried_sets],
            "design_group": [r["group"] for r in rows],
        },
        index=[f"cell{i:06d}" for i in range(n_cells)],
    )
    if reps is not None:
        obs["replicate"] = reps
    counts = np.rint(np.expm1(Y) * 10.0)
    adata = ad.AnnData(X=sparse.csr_matrix(counts), obs=obs, var=pd.DataFrame(index=genes))
    adata.layers["counts"] = adata.X.copy()
    adata.layers["lognorm"] = Y
    adata.obsm["perturbation_membership"] = M
    adata.obsm["guide_membership"] = GM
    adata.uns["membership_targets"] = all_targets + [NTC_LABEL]
    adata.uns["membership_guides"] = guide_names
    adata.uns["membership_guide_targets"] = guide_targets
    adata.uns["membership_ntc_guides"] = [g for g in guide_names if g.startswith("NTC_")]
    adata.var["highly_variable"] = True

    truth = pd.DataFrame(
        [
            {"target_a": spec.a, "target_b": spec.b, "gene": g, "interaction": float(interaction[f"{spec.a}:{spec.b}"][j])}
            for spec in pairs
            for j, g in enumerate(genes)
        ]
    )
    return GISynthetic(adata=adata, truth=truth, pairs=list(pairs), genes=genes)


def gi_config(**overrides):
    """A :class:`Config` wired for the synthetic object."""
    from perturbseq_pipeline.config import Config

    data = {
        "input": {"h5ad": "synthetic.h5ad"},
        "run": {"seed": 0},
        "guides": {"assignment_mode": "high_moi", "ntc_label": NTC_LABEL},
        "genetic_interactions": {
            "enabled": True,
            "genes": "all",
            "batch_key": "lane_id",
            "n_resamples": 50,
            "max_pairs": 50,
        },
    }
    for key, value in overrides.items():
        section, _, field_name = key.partition(".")
        if field_name:
            data.setdefault(section, {})[field_name] = value
        else:
            data[section] = value
    cfg = Config.from_dict(data)
    cfg.validate()
    return cfg
