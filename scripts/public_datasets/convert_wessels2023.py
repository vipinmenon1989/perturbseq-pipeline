#!/usr/bin/env python
"""Convert Wessels et al. 2023 THP-1 CaRPool-seq (GSE213957) to a pipeline ``.h5ad``.

    Wessels H-H, Mendez-Mancilla A, Hao Y, et al. Efficient combinatorial
    targeting of RNA transcripts in single cells with Cas13 RNA Perturb-seq.
    Nature Methods 20:86-94 (2023). doi:10.1038/s41592-022-01705-x
    GEO: GSE213957.

This is the **independent external validation** dataset: a different
perturbation modality (Cas13d, RNA targeting, not DNA), a different cell type
(THP-1 monocytic leukaemia), and a different library format (one CRISPR array
carrying two gRNAs) from the development dataset. It is a *designed*
combinatorial screen: each array is ``<g1>:<g2>`` with either, both or neither
position targeting, which is exactly the four-group structure the interaction
contrast needs.

Inputs (from ``GSE213957_THP1-CaRPool-seq_and_GSE213957_HEX293FTstabRNA.tar.gz``)
``...GEXGDO{1..4}.{matrix.mtx,barcodes.tsv,features.tsv}.gz``
    features x cells; ``Gene Expression`` and ``CRISPR Guide Capture`` rows in
    one matrix. Lane ``GEXGDO{k}`` is lane ``L{k}`` of the metadata. The tar
    also holds HEK293FT cells; restricting to the THP-1 metadata barcodes
    selects the THP-1 experiment.
``GSE213957_THP1-CaRPool-seq.metadata.tsv.gz``
    the published per-cell call: ``CRISPR.Array`` (``EP300_g1:GSE1_g2``),
    ``GenePair``, ``Guide.Class`` (Dual / Single / NT), the two guide UMI counts
    and the 10x lane.

The published call is used as given. The guide UMI counts behind it are carried
into ``obs`` for provenance but no threshold is re-applied.

Usage
-----
    python convert_wessels2023.py --raw <raw/wessels2023> --out <processed/wessels2023_thp1.h5ad> \
        --manifest <manifests/wessels2023_provenance.json>
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import logging
import re
import shutil
import sys
import tempfile
from collections import Counter
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import io as spio
from scipy import sparse

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
log = logging.getLogger("wessels2023")

NTC_LABEL = "non-targeting"
NT_RE = re.compile(r"^NT\d*$")
DOI = "10.1038/s41592-022-01705-x"
GEO = "GSE213957"
STEM = "THP1-CaRPool-seq_and_HEK293FTstabRNA"
GEX_TYPE = "Gene Expression"


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 22), b""):
            h.update(block)
    return h.hexdigest()


def read_lane(extracted: Path, k: int, wanted: set, tmp: Path):
    """Gene-expression counts (cells x genes) of lane ``k`` for the wanted barcodes."""
    feats = pd.read_csv(
        extracted / f"{STEM}.GEXGDO{k}.features.tsv.gz", sep="\t", header=None,
        names=["ensembl_id", "symbol", "feature_type"],
    )
    barcodes = pd.read_csv(
        extracted / f"{STEM}.GEXGDO{k}.barcodes.tsv.gz", sep="\t", header=None, names=["bc"]
    )["bc"].astype(str)
    plain = tmp / f"lane{k}.mtx"
    with gzip.open(extracted / f"{STEM}.GEXGDO{k}.matrix.mtx.gz", "rb") as src, open(plain, "wb") as dst:
        shutil.copyfileobj(src, dst, length=1 << 24)
    M = sparse.csc_matrix(spio.mmread(plain))
    plain.unlink()
    keep_cells = np.flatnonzero(barcodes.isin(wanted).to_numpy())
    gex = np.flatnonzero((feats["feature_type"] == GEX_TYPE).to_numpy())
    X = sparse.csr_matrix(sparse.csr_matrix(M[:, keep_cells])[gex].T)
    log.info("lane %d: %d/%d barcodes kept, %d gene rows, %d stored values", k, keep_cells.size, barcodes.size, gex.size, X.nnz)
    return X, feats.iloc[gex].reset_index(drop=True), [f"L{k}_{b}" for b in barcodes.iloc[keep_cells]]


def tokens(array: str):
    """``EP300_g1:GSE1_g2`` -> (``EP300``, ``GSE1``)."""
    try:
        g1, g2 = str(array).split(":")
    except ValueError:
        return None
    return g1.rsplit("_g", 1)[0], g2.rsplit("_g", 1)[0]


def build(args) -> None:
    raw = Path(args.raw)
    extracted = raw / "extracted"
    meta_f = raw / "GSE213957_THP1-CaRPool-seq.metadata.tsv.gz"
    meta = pd.read_csv(meta_f, sep="\t", index_col=0)
    log.info("metadata: %d cells, Guide.Class %s", len(meta), meta["Guide.Class"].value_counts().to_dict())
    parsed = meta["CRISPR.Array"].map(tokens)
    bad = int(parsed.isna().sum())
    if bad:
        raise ValueError(f"{bad} cells whose CRISPR.Array is not '<g1>:<g2>'")
    meta["token_1"] = [p[0] for p in parsed]
    meta["token_2"] = [p[1] for p in parsed]
    meta["is_ctrl_1"] = meta["token_1"].map(lambda t: bool(NT_RE.match(t)))
    meta["is_ctrl_2"] = meta["token_2"].map(lambda t: bool(NT_RE.match(t)))
    meta["n_targets_designed"] = (~meta["is_ctrl_1"]).astype(int) + (~meta["is_ctrl_2"]).astype(int)

    blocks, ids, var = [], [], None
    with tempfile.TemporaryDirectory(dir=args.workdir or None) as tmp:
        for k in (1, 2, 3, 4):
            wanted = {i.split("_", 1)[1] for i in meta.index if i.startswith(f"L{k}_")}
            X, v, cell_ids = read_lane(extracted, k, wanted, Path(tmp))
            if var is None:
                var = v
            elif not var["ensembl_id"].equals(v["ensembl_id"]):
                raise ValueError(f"lane {k} has a different feature list")
            blocks.append(X)
            ids.extend(cell_ids)
    X = sparse.csr_matrix(sparse.vstack(blocks))
    del blocks
    order = pd.Index(ids)
    missing = meta.index.difference(order)
    if len(missing):
        log.warning("%d metadata cells have no matrix column and are dropped", len(missing))
    meta = meta.loc[order.intersection(meta.index)]
    X = sparse.csr_matrix(X[[order.get_loc(i) for i in meta.index]])
    log.info("assembled %d cells x %d genes", X.shape[0], X.shape[1])

    detected = np.asarray((X > 0).sum(axis=0)).ravel()
    keep = detected >= int(args.min_cells_per_gene)
    log.info("genes: %d -> %d detected in >= %d cells", keep.size, int(keep.sum()), args.min_cells_per_gene)
    X = sparse.csr_matrix(X[:, keep])
    var = var.iloc[keep].reset_index(drop=True)
    var_index = pd.Index(ad.utils.make_index_unique(pd.Index(var["symbol"].astype(str))))

    # --- membership --------------------------------------------------------
    real_targets = sorted(
        set(meta.loc[~meta["is_ctrl_1"], "token_1"]) | set(meta.loc[~meta["is_ctrl_2"], "token_2"])
    )
    names = real_targets + [NTC_LABEL]
    tpos = {t: j for j, t in enumerate(real_targets)}
    ntc_col = len(real_targets)
    guide_names, gpos, guide_target = [], {}, []

    def gidx(token: str, position: int) -> int:
        name = f"{token}@g{position}"
        if name not in gpos:
            gpos[name] = len(guide_names)
            guide_names.append(name)
            guide_target.append(NTC_LABEL if NT_RE.match(token) else token)
        return gpos[name]

    rt, ct, rg, cg = [], [], [], []
    for i, row in enumerate(meta.itertuples()):
        for token, ctrl, position in ((row.token_1, row.is_ctrl_1, 1), (row.token_2, row.is_ctrl_2, 2)):
            rt.append(i)
            ct.append(ntc_col if ctrl else tpos[token])
            rg.append(i)
            cg.append(gidx(token, position))
    n = len(meta)

    def binary(rows, cols, ncol):
        M = sparse.csr_matrix(
            (np.ones(len(rows), np.int8), (np.asarray(rows, np.int64), np.asarray(cols, np.int64))),
            shape=(n, ncol), dtype=np.int8,
        )
        M.sum_duplicates()
        M.data[:] = 1
        return M

    T = binary(rt, ct, len(names))
    G = binary(rg, cg, len(guide_names))
    n_real = np.asarray(T[:, :ntc_col].sum(axis=1)).ravel()

    obs = pd.DataFrame(
        {
            "lane_id": meta["TenX.Lane"].astype(str).to_numpy(),
            "hto": meta["HTO"].astype(str).to_numpy(),
            "crispr_array": meta["CRISPR.Array"].astype(str).to_numpy(),
            "gene_pair": meta["GenePair"].astype(str).to_numpy(),
            "guide_class": meta["Guide.Class"].astype(str).to_numpy(),
            "token_1": meta["token_1"].to_numpy(),
            "token_2": meta["token_2"].to_numpy(),
            "n_targets_designed": n_real.astype(int),
            "condition": np.where(n_real == 2, "double", np.where(n_real == 1, "single", "control")),
            "guide_umi_g1": meta["UMI.g1"].to_numpy(),
            "guide_umi_g2": meta["UMI.g2"].to_numpy(),
            "cell_cycle_phase": meta["Phase"].astype(str).to_numpy(),
            "pct_counts_mt_published": meta["percent.mt"].to_numpy(),
            "target_gene": np.where(
                ~meta["is_ctrl_1"].to_numpy(), meta["token_1"].to_numpy(),
                np.where(~meta["is_ctrl_2"].to_numpy(), meta["token_2"].to_numpy(), NTC_LABEL),
            ),
            "guide_id": meta["CRISPR.Array"].astype(str).to_numpy(),
        },
        index=pd.Index(meta.index.astype(str)),
    )
    obs["total_counts"] = np.asarray(X.sum(axis=1)).ravel()
    obs["n_genes_by_counts"] = np.asarray((X > 0).sum(axis=1)).ravel()

    out = ad.AnnData(X=X, obs=obs, var=pd.DataFrame({"ensembl_id": var["ensembl_id"].to_numpy()}, index=var_index))
    out.layers["counts"] = out.X.copy()
    out.obsm["perturbation_membership"] = T
    out.obsm["guide_membership"] = G
    out.uns["membership_targets"] = names
    out.uns["membership_guides"] = guide_names
    out.uns["membership_guide_targets"] = guide_target
    out.uns["membership_ntc_guides"] = [g for g, t in zip(guide_names, guide_target) if t == NTC_LABEL]
    out.uns["dataset"] = {
        "name": "Wessels 2023 THP-1 CaRPool-seq",
        "doi": DOI,
        "geo": GEO,
        "modality": "Cas13d RNA targeting (CaRPool-seq), THP-1",
        "assignment": "published per-cell CRISPR array call; no UMI threshold re-applied",
        "batch_key": "lane_id (TenX.Lane L1-L4)",
        "hto_note": "HTO is a hashtag; the study does not document it as an independent biological replicate",
    }
    outp = Path(args.out)
    outp.parent.mkdir(parents=True, exist_ok=True)
    out.write_h5ad(outp, compression="gzip")
    log.info("wrote %s (%.2f GB)", outp, outp.stat().st_size / 1e9)

    doubles = Counter(
        tuple(sorted((r.token_1, r.token_2))) for r in meta.itertuples() if r.n_targets_designed == 2
    )
    singles = {
        (r.token_1 if not r.is_ctrl_1 else r.token_2) for r in meta.itertuples() if r.n_targets_designed == 1
    }
    both = [p for p in doubles if p[0] in singles and p[1] in singles]
    v = np.array(sorted(doubles.values()))
    manifest = {
        "dataset": "Wessels et al. 2023 — THP-1 CaRPool-seq",
        "publication_doi": DOI,
        "geo_accession": GEO,
        "files": {
            f.name: {"bytes": f.stat().st_size, "sha256": sha256(f)}
            for f in [meta_f, raw / f"GSE213957_{STEM}.tar.gz"]
            if f.is_file()
        },
        "licence": "GEO public data; NCBI GEO terms. Cite the publication.",
        "cells_before_filtering": int(len(pd.read_csv(meta_f, sep="\t", index_col=0))),
        "cells_after_filtering": int(n),
        "cell_filter": "cells present in the published THP-1 metadata with a matrix column",
        "genes_after_gene_filter": int(out.n_vars),
        "gene_filter": f"detected in >= {args.min_cells_per_gene} cells",
        "gene_identifiers": "10x reference: Ensembl id + symbol; var index = unique symbol",
        "perturbation_modality": "Cas13d (RNA targeting)",
        "assignment_representation": "binary cell x target and cell x guide membership from the published call",
        "guide_to_target_mapping": "array token -> gene symbol; NT/NT2/NT3/NT4 -> non-targeting",
        "control_definition": f"both array positions non-targeting ({int((n_real == 0).sum())} cells)",
        "n_distinct_targets": len(real_targets),
        "n_distinct_single_gene_conditions": len(singles),
        "n_distinct_two_gene_combinations": len(doubles),
        "n_two_gene_combinations_with_both_singles": len(both),
        "cells_per_two_gene_combination": {
            "min": int(v.min()), "median": int(np.median(v)), "max": int(v.max())
        },
        "batch_metadata": f"TenX.Lane {sorted(set(obs['lane_id']))}",
        "replicate_metadata": (
            f"HTO hashtags ({obs['hto'].nunique()} levels); the study does not document them as "
            "independent biological replicates, so no replicate key is set by default"
        ),
        "hto_by_lane": {
            f"{lane}|{hto}": int(count)
            for (lane, hto), count in obs.groupby(["lane_id", "hto"]).size().items()
        },
        "target_burden_distribution": {str(k): int(v_) for k, v_ in sorted(Counter(n_real.tolist()).items())},
        "guide_burden_distribution": {
            str(k): int(v_) for k, v_ in sorted(Counter(np.asarray(G.sum(axis=1)).ravel().tolist()).items())
        },
        "output_h5ad": str(outp),
        "output_bytes": outp.stat().st_size,
        "converter": str(Path(__file__).resolve()),
    }
    mpath = Path(args.manifest) if args.manifest else outp.with_suffix(".provenance.json")
    mpath.parent.mkdir(parents=True, exist_ok=True)
    mpath.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    log.info(
        "design: %d single-gene conditions, %d two-gene combinations (%d with both singles), "
        "%d control cells",
        len(singles), len(doubles), len(both), int((n_real == 0).sum()),
    )


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--raw", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--manifest")
    ap.add_argument("--workdir")
    ap.add_argument("--min-cells-per-gene", type=int, default=20)
    build(ap.parse_args(argv))
    return 0


if __name__ == "__main__":
    sys.exit(main())
