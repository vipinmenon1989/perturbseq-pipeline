#!/usr/bin/env python
"""Convert Norman et al. 2019 (GSE133344) into a pipeline-compatible ``.h5ad``.

    Norman TM, Horlbeck MA, Replogle JM, et al.
    Exploring genetic interaction manifolds constructed from rich single-cell
    phenotypes. Science 365:786-793 (2019). doi:10.1126/science.aax4438
    GEO: GSE133344.

What the data provide
---------------------
``GSE133344_filtered_matrix.mtx.gz``        genes x cells raw UMI counts
``GSE133344_filtered_genes.tsv.gz``         Ensembl id / symbol
``GSE133344_filtered_barcodes.tsv.gz``      cell barcodes
``GSE133344_filtered_cell_identities.csv.gz`` the published per-cell call

The identity string is ``<construct>__<construct>`` where ``<construct>`` is
``<token1>_<token2>`` and a ``NegCtrl*`` token is a non-targeting position (a
trailing ``_<n>`` on the second half marks an alternative sgRNA for the same
construct; both halves always reduce to the same token pair, which this script
asserts). So ``SET_KLF1`` perturbs two genes, ``ARID1A_NegCtrl0`` and
``NegCtrl0_BAK1`` perturb one, and ``NegCtrl10_NegCtrl0`` perturbs none.

**No UMI count, guide efficiency or dominance ratio is invented.** The published
call is written straight into the membership contract and read back with
``guides.assignment_mode: precomputed_membership``.

Cells are filtered exactly as the paper's own analysis filters them:
``good_coverage == True`` and ``number_of_cells == 1``.

Usage
-----
    python convert_norman2019.py --raw <raw/norman2019> --out <processed/norman2019.h5ad> \
        [--manifest <manifests/norman2019_provenance.json>] [--min-cells-per-gene 50]
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import logging
import re
import shutil
import subprocess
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
log = logging.getLogger("norman2019")

NTC_LABEL = "non-targeting"
CTRL_RE = re.compile(r"^NegCtrl")
VARIANT_RE = re.compile(r"_(\d+)$")

DOI = "10.1126/science.aax4438"
GEO = "GSE133344"
BASE_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE133nnn/GSE133344/suppl"


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 22), b""):
            h.update(block)
    return h.hexdigest()


def read_matrix(path: Path, workdir: Path) -> sparse.csr_matrix:
    """Read the gzipped MatrixMarket file (genes x cells) as CSC."""
    plain = workdir / "filtered_matrix.mtx"
    log.info("decompressing %s -> %s", path.name, plain)
    with gzip.open(path, "rb") as src, open(plain, "wb") as dst:
        shutil.copyfileobj(src, dst, length=1 << 24)
    log.info("reading MatrixMarket (%.1f GB)", plain.stat().st_size / 1e9)
    M = spio.mmread(plain)
    plain.unlink()
    log.info("matrix %s, %d stored values", M.shape, M.nnz)
    return sparse.csc_matrix(M)


def parse_identities(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path)
    n_all = len(df)
    good = df[(df["good_coverage"] == True) & (df["number_of_cells"] == 1)].copy()  # noqa: E712
    halves = good["guide_identity"].str.split("__", n=1, expand=True)
    base = halves.apply(lambda col: col.map(lambda v: VARIANT_RE.sub("", str(v))))
    mismatch = int((base[0] != base[1]).sum())
    if mismatch:
        raise ValueError(
            f"{mismatch} cells whose two identity halves name different constructs; the parser assumes they agree"
        )
    good["construct"] = base[0]
    tokens = good["construct"].str.split("_", n=1, expand=True)
    good["token_1"], good["token_2"] = tokens[0], tokens[1]
    good["is_ctrl_1"] = good["token_1"].str.match(CTRL_RE)
    good["is_ctrl_2"] = good["token_2"].str.match(CTRL_RE)
    good["n_targets"] = (~good["is_ctrl_1"]).astype(int) + (~good["is_ctrl_2"]).astype(int)
    log.info(
        "cell identities: %d rows -> %d after good_coverage & number_of_cells == 1 "
        "(%d two-gene, %d one-gene, %d control-only)",
        n_all,
        len(good),
        int((good["n_targets"] == 2).sum()),
        int((good["n_targets"] == 1).sum()),
        int((good["n_targets"] == 0).sum()),
    )
    return good


def build(args) -> None:
    raw = Path(args.raw)
    mtx = raw / "GSE133344_filtered_matrix.mtx.gz"
    genes_f = raw / "GSE133344_filtered_genes.tsv.gz"
    barcodes_f = raw / "GSE133344_filtered_barcodes.tsv.gz"
    ident_f = raw / "GSE133344_filtered_cell_identities.csv.gz"
    for f in (mtx, genes_f, barcodes_f, ident_f):
        if not f.is_file():
            raise FileNotFoundError(f)

    genes = pd.read_csv(genes_f, sep="\t", header=None, names=["ensembl_id", "symbol"])
    barcodes = pd.read_csv(barcodes_f, sep="\t", header=None, names=["cell_barcode"])["cell_barcode"].astype(str)
    ident = parse_identities(ident_f)

    pos = pd.Series(np.arange(len(barcodes)), index=barcodes.to_numpy())
    missing = ident.loc[~ident["cell_barcode"].isin(pos.index), "cell_barcode"]
    if len(missing):
        raise ValueError(f"{len(missing)} identity barcodes are not in the barcode list, e.g. {missing.iloc[0]}")
    keep_cols = pos.loc[ident["cell_barcode"].to_numpy()].to_numpy()

    with tempfile.TemporaryDirectory(dir=args.workdir or None) as tmp:
        C = read_matrix(mtx, Path(tmp))
        if C.shape != (len(genes), len(barcodes)):
            raise ValueError(f"matrix {C.shape} does not match {len(genes)} genes x {len(barcodes)} barcodes")
        log.info("selecting %d cells", keep_cols.size)
        X = sparse.csr_matrix(C[:, keep_cols].T)
        del C

    # --- gene filter -------------------------------------------------------
    detected = np.asarray((X > 0).sum(axis=0)).ravel()
    keep_genes = detected >= int(args.min_cells_per_gene)
    log.info(
        "genes: %d -> %d detected in >= %d cells", X.shape[1], int(keep_genes.sum()), args.min_cells_per_gene
    )
    X = sparse.csr_matrix(X[:, keep_genes])
    genes = genes.loc[keep_genes].reset_index(drop=True)
    # Duplicate symbols exist in the 10x reference; keep the Ensembl id as the
    # unique var name and the symbol as a column, then make symbols unique for
    # the var index the pipeline matches target names against.
    symbols = genes["symbol"].astype(str)
    var = pd.DataFrame({"ensembl_id": genes["ensembl_id"].to_numpy(), "gene_symbol": symbols.to_numpy()})
    var.index = pd.Index(ad.utils.make_index_unique(pd.Index(symbols)), name=None)

    # --- membership --------------------------------------------------------
    real_targets = sorted(
        set(ident.loc[~ident["is_ctrl_1"], "token_1"]) | set(ident.loc[~ident["is_ctrl_2"], "token_2"])
    )
    target_names = real_targets + [NTC_LABEL]
    tcol = {t: j for j, t in enumerate(real_targets)}
    ntc_col = len(real_targets)
    guide_names: list[str] = []
    gcol: dict[str, int] = {}
    guide_target: list[str] = []

    def guide_index(token: str, position: int) -> int:
        name = f"{token}@p{position}"
        if name not in gcol:
            gcol[name] = len(guide_names)
            guide_names.append(name)
            guide_target.append(NTC_LABEL if CTRL_RE.match(token) else token)
        return gcol[name]

    rows_t, cols_t, rows_g, cols_g = [], [], [], []
    for i, (t1, t2, c1, c2) in enumerate(
        zip(ident["token_1"], ident["token_2"], ident["is_ctrl_1"], ident["is_ctrl_2"])
    ):
        for token, ctrl, position in ((t1, c1, 1), (t2, c2, 2)):
            rows_g.append(i)
            cols_g.append(guide_index(token, position))
            rows_t.append(i)
            cols_t.append(ntc_col if ctrl else tcol[token])
    n_cells = len(ident)

    def binary(rows, cols, ncol):
        M = sparse.csr_matrix(
            (np.ones(len(rows), dtype=np.int8), (np.asarray(rows, np.int64), np.asarray(cols, np.int64))),
            shape=(n_cells, ncol),
            dtype=np.int8,
        )
        M.sum_duplicates()
        M.data[:] = 1
        return M

    T = binary(rows_t, cols_t, len(target_names))
    G = binary(rows_g, cols_g, len(guide_names))

    # --- obs ---------------------------------------------------------------
    n_real = np.asarray(T[:, :ntc_col].sum(axis=1)).ravel()
    primary = np.where(
        ~ident["is_ctrl_1"].to_numpy(), ident["token_1"].to_numpy(),
        np.where(~ident["is_ctrl_2"].to_numpy(), ident["token_2"].to_numpy(), NTC_LABEL),
    )
    obs = pd.DataFrame(
        {
            "cell_barcode": ident["cell_barcode"].to_numpy(),
            "lane_id": ident["gemgroup"].astype(str).to_numpy(),
            "gemgroup": ident["gemgroup"].astype(int).to_numpy(),
            "guide_identity": ident["guide_identity"].to_numpy(),
            "construct": ident["construct"].to_numpy(),
            "token_1": ident["token_1"].to_numpy(),
            "token_2": ident["token_2"].to_numpy(),
            "n_targets_designed": n_real.astype(int),
            "condition": np.where(
                n_real == 2, "double", np.where(n_real == 1, "single", "control")
            ),
            "target_gene": primary,
            "guide_id": ident["construct"].to_numpy(),
            "guide_umi_count": ident["UMI_count"].to_numpy(),
            "guide_read_count": ident["read_count"].to_numpy(),
        },
        index=pd.Index(ident["cell_barcode"].astype(str).to_numpy(), name=None),
    )
    # anndata refuses an obs index whose name is also a column name.
    obs = obs.drop(columns=["cell_barcode"])
    obs.index.name = None
    obs["total_counts"] = np.asarray(X.sum(axis=1)).ravel()
    obs["n_genes_by_counts"] = np.asarray((X > 0).sum(axis=1)).ravel()

    adata = ad.AnnData(X=X, obs=obs, var=var)
    adata.layers["counts"] = adata.X.copy()
    adata.obsm["perturbation_membership"] = T
    adata.obsm["guide_membership"] = G
    adata.uns["membership_targets"] = target_names
    adata.uns["membership_guides"] = guide_names
    adata.uns["membership_guide_targets"] = guide_target
    adata.uns["membership_ntc_guides"] = [g for g, t in zip(guide_names, guide_target) if t == NTC_LABEL]
    adata.uns["dataset"] = {
        "name": "Norman 2019",
        "doi": DOI,
        "geo": GEO,
        "modality": "CRISPRa (dCas9-SunTag), K562",
        "assignment": "published per-cell construct call; no UMI threshold re-applied",
        "cell_filter": "good_coverage == True and number_of_cells == 1",
        "batch_key": "lane_id (10x gemgroup 1-8; a lane, NOT an independent biological replicate)",
    }

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(out, compression="gzip")
    log.info("wrote %s (%.2f GB)", out, out.stat().st_size / 1e9)

    # --- provenance --------------------------------------------------------
    doubles = Counter(
        tuple(sorted((r.token_1, r.token_2)))
        for r in ident.itertuples()
        if r.n_targets == 2
    )
    singles = {
        (r.token_1 if not r.is_ctrl_1 else r.token_2)
        for r in ident.itertuples()
        if r.n_targets == 1
    }
    both = [p for p in doubles if p[0] in singles and p[1] in singles]
    manifest = {
        "dataset": "Norman et al. 2019",
        "publication_doi": DOI,
        "geo_accession": GEO,
        "download_base_url": BASE_URL,
        "files": {
            f.name: {"bytes": f.stat().st_size, "sha256": sha256(f)}
            for f in (mtx, genes_f, barcodes_f, ident_f)
        },
        "licence": "GEO public data; NCBI GEO terms. Cite the publication.",
        "original_matrix_shape_genes_x_cells": [int(len(pd.read_csv(genes_f, sep='\t', header=None))), int(len(barcodes))],
        "cells_before_filtering": int(len(pd.read_csv(ident_f))),
        "cells_after_filtering": int(n_cells),
        "cell_filter": "good_coverage == True and number_of_cells == 1",
        "genes_before_gene_filter": int(len(pd.read_csv(genes_f, sep="\t", header=None))),
        "genes_after_gene_filter": int(adata.n_vars),
        "gene_filter": f"detected in >= {args.min_cells_per_gene} cells",
        "gene_identifiers": "10x reference: Ensembl id + symbol; var index = unique symbol",
        "perturbation_modality": "CRISPRa",
        "assignment_representation": "binary cell x target and cell x guide membership (published call)",
        "guide_to_target_mapping": "identity token -> gene symbol; NegCtrl* -> non-targeting",
        "control_definition": f"cells whose both tokens are NegCtrl* ({int((ident['n_targets'] == 0).sum())} cells)",
        "n_distinct_targets": len(real_targets),
        "n_distinct_single_gene_conditions": len(singles),
        "n_distinct_two_gene_combinations": len(doubles),
        "n_two_gene_combinations_with_both_singles": len(both),
        "cells_per_two_gene_combination": {
            "min": int(min(doubles.values())),
            "median": int(np.median(list(doubles.values()))),
            "max": int(max(doubles.values())),
        },
        "batch_metadata": "gemgroup 1-8 (10x lanes). No independent biological replicate is documented.",
        "replicate_metadata": "none documented",
        "target_burden_distribution": {str(k): int(v) for k, v in Counter(n_real.tolist()).items()},
        "guide_burden_distribution": {
            str(k): int(v) for k, v in Counter(np.asarray(G.sum(axis=1)).ravel().tolist()).items()
        },
        "output_h5ad": str(out),
        "output_bytes": out.stat().st_size,
        "converter": str(Path(__file__).resolve()),
    }
    mpath = Path(args.manifest) if args.manifest else out.with_suffix(".provenance.json")
    mpath.parent.mkdir(parents=True, exist_ok=True)
    mpath.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    log.info("wrote %s", mpath)
    log.info(
        "design: %d single-gene conditions, %d two-gene combinations (%d with both singles measured)",
        len(singles),
        len(doubles),
        len(both),
    )


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--raw", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--manifest")
    ap.add_argument("--workdir", help="scratch for the decompressed matrix")
    ap.add_argument("--min-cells-per-gene", type=int, default=50)
    build(ap.parse_args(argv))
    return 0


if __name__ == "__main__":
    sys.exit(main())
