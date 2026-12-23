#!/usr/bin/env python
"""Convert Yao et al. 2024 (GSE221321) into pipeline-compatible ``.h5ad`` files.

    Yao D, Binan L, Bezney J, et al. Scalable genetic screening for regulatory
    circuits using compressed Perturb-seq. Nature Biotechnology 42:1282-1295
    (2024). doi:10.1038/s41587-023-01964-9. GEO: GSE221321.

Two samples are converted:

``GSM6858449_KD_conventional``
    conventional low-MOI CRISPRi, 66,283 cells. The reference for *individual*
    perturbation effects.
``GSM6858450_KD_guide_pooled``
    **guide**-pooled high-MOI CRISPRi, 24,192 cells, mean 2.5 targets per cell.
    Guides are pooled before transduction so one cell receives several
    perturbations. This is **not** the same as pooling several cells into one
    droplet ("cell-pooled", GSM6858448), which is a different compression and is
    not used here.

Both carry ``Biological_replicate`` (Run_1 / Run_2) -- genuine independent
replicates -- and ``10X_channel`` (lane).

The published per-cell call (``Guides`` / ``Guides_collapsed_by_gene``) is used
as given; no UMI threshold is re-applied and no count is invented. Raw counts
come from ``raw/X``; the ``X`` of these files is already log-normalised and the
pipeline recomputes its own normalisation from the counts.

Usage
-----
    python convert_yao2024.py --raw <raw/yao2024> --outdir <processed> \
        [--manifest-dir <manifests>] [--min-cells-per-gene 20]
"""

from __future__ import annotations

import argparse
import hashlib
import json
import logging
import sys
from collections import Counter
from itertools import combinations
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
log = logging.getLogger("yao2024")

NTC_LABEL = "non-targeting"
#: Labels the study uses for its two control classes. ``safe-targeting`` guides
#: do cut/bind at a "safe harbour" locus, so they are kept as a *separate*
#: control class rather than merged into the non-targeting column.
CONTROL_LABELS = {"non-targeting": "non-targeting", "safe-targeting": "safe-targeting"}
SEP = "--"
DOI = "10.1038/s41587-023-01964-9"
GEO = "GSE221321"

SAMPLES = {
    "KD_conventional": {
        "h5ad": "GSM6858449_KD_conventional.h5ad",
        "gsm": "GSM6858449",
        "design": "conventional low-MOI CRISPRi",
        "fr_perturb": "GSM6858449_KD_conventional_FRPerturb_effect_sizes.csv.gz",
        "perturbations": "GSM6858449_KD_conventional_perturbations.txt.gz",
    },
    "KD_guide_pooled": {
        "h5ad": "GSM6858450_KD_guide_pooled.h5ad",
        "gsm": "GSM6858450",
        "design": "guide-pooled high-MOI CRISPRi (guides pooled before transduction; NOT cell pooling)",
        "fr_perturb": "GSM6858450_KD_guide_pooled_FRPerturb_effect_sizes.csv.gz",
        "perturbations": "GSM6858450_KD_guide_pooled_perturbations.txt.gz",
    },
}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 22), b""):
            h.update(block)
    return h.hexdigest()


def convert(name: str, spec: dict, raw: Path, outdir: Path, manifest_dir: Path, min_cells: int) -> None:
    src = raw / spec["h5ad"]
    if not src.is_file():
        raise FileNotFoundError(f"{src} (gunzip the .gz first)")
    log.info("[%s] reading %s", name, src.name)
    a = ad.read_h5ad(src)
    counts = a.raw.X if a.raw is not None else a.X
    counts = sparse.csr_matrix(counts)
    # These published objects do not declare which var column is the index, so
    # anndata reads '_index' as an ordinary column and leaves a positional index.
    # Taking that index would silently turn every gene name into a number and make
    # any cross-dataset comparison meaningless.
    var = a.var.copy() if a.var.shape[0] == counts.shape[1] else a.raw.var.copy()

    def _looks_numeric(values) -> bool:
        return pd.Index(values).astype(str).str.fullmatch(r"\d+").all()

    if _looks_numeric(var.index):
        for column in ("features", "_index", "gene_symbols", "gene_ids"):
            if column in var.columns and not _looks_numeric(var[column]):
                log.info("[%s] using var[%r] as the gene index", name, column)
                var = var.set_index(column)
                break
        else:
            raise ValueError(
                f"{src.name}: the gene index is positional ({list(var.index[:3])}) and no var column "
                f"holds gene names (columns: {list(var.columns)})"
            )
    var = var.drop(columns=[c for c in ("_index",) if c in var.columns])
    log.info("[%s] %d cells x %d genes raw counts", name, counts.shape[0], counts.shape[1])

    detected = np.asarray((counts > 0).sum(axis=0)).ravel()
    keep = detected >= min_cells
    log.info("[%s] genes: %d -> %d detected in >= %d cells", name, keep.size, int(keep.sum()), min_cells)
    counts = sparse.csr_matrix(counts[:, keep])
    var = var.iloc[keep].copy()
    # anndata reserves '_index'; the published object keeps it as an ordinary column.
    var = var.drop(columns=[c for c in ("_index",) if c in var.columns])
    var.index = pd.Index(ad.utils.make_index_unique(pd.Index(var.index.astype(str))))
    var.index.name = None

    obs = a.obs.copy()
    labels = obs["Guides_collapsed_by_gene"].astype(str).to_numpy()
    guides_raw = obs["Guides"].astype(str).to_numpy()
    per_cell = [[t for t in s.split(SEP) if t] for s in labels]
    guide_sets = [[g for g in s.split(SEP) if g] for s in guides_raw]

    all_labels = sorted({t for cell in per_cell for t in cell})
    controls = [t for t in all_labels if t in CONTROL_LABELS]
    targets = [t for t in all_labels if t not in CONTROL_LABELS]
    names = targets + [NTC_LABEL]
    tpos = {t: j for j, t in enumerate(targets)}
    ntc_col = len(targets)

    guide_names = sorted({g for cell in guide_sets for g in cell})
    gpos = {g: j for j, g in enumerate(guide_names)}

    def guide_target(guide: str) -> str:
        head = guide.split("_", 1)[0]
        return NTC_LABEL if head in CONTROL_LABELS else head

    rt, ct, rg, cg = [], [], [], []
    for i, (cell, gcell) in enumerate(zip(per_cell, guide_sets)):
        for t in cell:
            rt.append(i)
            ct.append(ntc_col if t in CONTROL_LABELS else tpos[t])
        for g in gcell:
            rg.append(i)
            cg.append(gpos[g])
    n = counts.shape[0]

    def binary(rows, cols, ncol):
        M = sparse.csr_matrix(
            (np.ones(len(rows), np.int8), (np.asarray(rows, np.int64), np.asarray(cols, np.int64))),
            shape=(n, ncol),
            dtype=np.int8,
        )
        M.sum_duplicates()
        M.data[:] = 1
        return M

    T = binary(rt, ct, len(names))
    G = binary(rg, cg, len(guide_names))
    n_real = np.asarray(T[:, :ntc_col].sum(axis=1)).ravel()

    out_obs = pd.DataFrame(
        {
            "lane_id": obs["10X_channel"].astype(str).to_numpy(),
            "biological_replicate": obs["Biological_replicate"].astype(str).to_numpy(),
            "perturbation_labels": labels,
            "guide_labels": guides_raw,
            "n_targets_called": n_real.astype(int),
            "n_guides_called_published": obs["Total_number_of_guides"].to_numpy(),
            "cell_cycle_phase": obs["Cell_cycle_phase"].astype(str).to_numpy(),
            "pct_counts_mt_published": obs["Percent_mitochondrial_reads"].to_numpy(),
            "target_gene": [
                next((t for t in cell if t not in CONTROL_LABELS), NTC_LABEL) for cell in per_cell
            ],
            "guide_id": [gcell[0] if gcell else "" for gcell in guide_sets],
        },
        index=a.obs_names.astype(str),
    )
    out_obs["total_counts"] = np.asarray(counts.sum(axis=1)).ravel()
    out_obs["n_genes_by_counts"] = np.asarray((counts > 0).sum(axis=1)).ravel()

    out = ad.AnnData(X=counts, obs=out_obs, var=var)
    out.layers["counts"] = out.X.copy()
    out.obsm["perturbation_membership"] = T
    out.obsm["guide_membership"] = G
    out.uns["membership_targets"] = names
    out.uns["membership_guides"] = guide_names
    out.uns["membership_guide_targets"] = [guide_target(g) for g in guide_names]
    out.uns["membership_ntc_guides"] = [g for g in guide_names if guide_target(g) == NTC_LABEL]
    out.uns["dataset"] = {
        "name": f"Yao 2024 {name}",
        "doi": DOI,
        "geo": GEO,
        "gsm": spec["gsm"],
        "design": spec["design"],
        "modality": "CRISPRi, K562",
        "assignment": "published per-cell guide call; no UMI threshold re-applied",
        "replicate_key": "biological_replicate (Run_1 / Run_2)",
    }
    outdir.mkdir(parents=True, exist_ok=True)
    path = outdir / f"yao2024_{name}.h5ad"
    out.write_h5ad(path, compression="gzip")
    log.info("[%s] wrote %s (%.2f GB)", name, path, path.stat().st_size / 1e9)

    # --- coverage of pairs, the question this dataset has to answer ---------
    pair_counts: Counter = Counter()
    for cell in per_cell:
        real = sorted({t for t in cell if t not in CONTROL_LABELS})
        if 1 < len(real) <= 12:
            for x, y in combinations(real, 2):
                pair_counts[(x, y)] += 1
    v = np.array(sorted(pair_counts.values())) if pair_counts else np.array([0])
    manifest = {
        "dataset": f"Yao et al. 2024 — {name}",
        "publication_doi": DOI,
        "geo_accession": GEO,
        "gsm": spec["gsm"],
        "design": spec["design"],
        "files": {
            f.name: {"bytes": f.stat().st_size, "sha256": sha256(f)}
            for f in [raw / spec["h5ad"]]
            + [raw / spec[k] for k in ("fr_perturb", "perturbations") if (raw / spec[k]).is_file()]
        },
        "licence": "GEO public data; NCBI GEO terms. Cite the publication.",
        "original_shape_cells_x_genes": [int(a.n_obs), int(a.raw.n_vars if a.raw is not None else a.n_vars)],
        "cells_before_filtering": int(a.n_obs),
        "cells_after_filtering": int(n),
        "cell_filter": "none beyond the published object",
        "genes_after_gene_filter": int(out.n_vars),
        "gene_filter": f"detected in >= {min_cells} cells",
        "gene_identifiers": "gene symbols (var index)",
        "perturbation_modality": "CRISPRi",
        "assignment_representation": "binary cell x target and cell x guide membership from the published call",
        "control_definition": f"control classes {sorted(controls)} collapsed into the '{NTC_LABEL}' column",
        "n_distinct_targets": len(targets),
        "batch_metadata": f"10X_channel ({obs['10X_channel'].nunique()} lanes)",
        "replicate_metadata": f"Biological_replicate ({sorted(set(obs['Biological_replicate'].astype(str)))})",
        "target_burden_distribution": {str(k): int(v_) for k, v_ in sorted(Counter(n_real.tolist()).items())},
        "guide_burden_distribution": {
            str(k): int(v_)
            for k, v_ in sorted(Counter(np.asarray(G.sum(axis=1)).ravel().tolist()).items())
        },
        "pairwise_coverage": {
            "n_distinct_cooccurring_gene_pairs": int(len(pair_counts)),
            "max_cells_carrying_both": int(v.max()),
            "pairs_with_at_least_5_joint_cells": int((v >= 5).sum()),
            "pairs_with_at_least_10_joint_cells": int((v >= 10).sum()),
            "pairs_with_at_least_25_joint_cells": int((v >= 25).sum()),
        },
        "output_h5ad": str(path),
        "output_bytes": path.stat().st_size,
        "converter": str(Path(__file__).resolve()),
    }
    manifest_dir.mkdir(parents=True, exist_ok=True)
    mpath = manifest_dir / f"yao2024_{name}_provenance.json"
    mpath.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    log.info("[%s] wrote %s", name, mpath)
    log.info(
        "[%s] pairwise coverage: %d co-occurring gene pairs, max %d joint cells, %d pairs with >= 25",
        name,
        len(pair_counts),
        int(v.max()),
        int((v >= 25).sum()),
    )


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--raw", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--manifest-dir", required=True)
    ap.add_argument("--min-cells-per-gene", type=int, default=20)
    ap.add_argument("--samples", nargs="*", default=list(SAMPLES))
    args = ap.parse_args(argv)
    for name in args.samples:
        convert(
            name,
            SAMPLES[name],
            Path(args.raw),
            Path(args.outdir),
            Path(args.manifest_dir),
            args.min_cells_per_gene,
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
