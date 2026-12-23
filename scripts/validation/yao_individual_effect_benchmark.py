#!/usr/bin/env python
"""Benchmark the existing membership regression on Yao et al. 2024.

Criterion Y1 of ``GENETIC_INTERACTION_VALIDATION_PROTOCOL.md``: before asking
whether a *pairwise* interaction is estimable in a high-MOI screen, check that
the machinery the interaction model extends recovers *individual* effects there.

Three estimates of the same quantity are compared on the targets and genes they
share:

``high_moi``     the pipeline's joint membership regression on the guide-pooled
                 high-MOI sample (GSM6858450);
``conventional`` the same regression on the conventional low-MOI sample
                 (GSM6858449) -- the reference for individual effects;
``fr_perturb``   the published FR-Perturb effect sizes for each sample.

Agreement here says nothing about pairwise interactions, and the script says so
in its own output.

Usage
-----
    python yao_individual_effect_benchmark.py \
        --high-moi  <results/yao2024_guide_pooled> \
        --conventional <results/yao2024_conventional> \
        --fr-high-moi <raw/.../GSM6858450_..._FRPerturb_effect_sizes.csv.gz> \
        --fr-conventional <raw/.../GSM6858449_..._FRPerturb_effect_sizes.csv.gz> \
        --outdir <results/yao2024_benchmark>
"""

from __future__ import annotations

import argparse
import json
import logging
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
log = logging.getLogger("yao-benchmark")


def load_regression(run_dir: Path) -> pd.DataFrame:
    """Long table of the membership-regression effects of one run."""
    path = Path(run_dir) / "tables" / "regression_effect_matrix.csv"
    if not path.is_file():
        raise FileNotFoundError(path)
    m = pd.read_csv(path, index_col=0)
    long = m.stack().rename("log2fc").reset_index()
    long.columns = ["target", "gene", "log2fc"]
    fdr_path = Path(run_dir) / "tables" / "regression_fdr.csv"
    if fdr_path.is_file():
        f = pd.read_csv(fdr_path, index_col=0).stack().rename("fdr").reset_index()
        f.columns = ["target", "gene", "fdr"]
        long = long.merge(f, on=["target", "gene"], how="left")
    return long


def load_fr(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path)
    df = df.rename(
        columns={
            "Perturbed_gene": "target",
            "Downstream_gene": "gene",
            "Log_fold_change": "fr_effect",
            "qvalue": "fr_qvalue",
        }
    )
    return df[["target", "gene", "fr_effect", "fr_qvalue"]]


def agreement(x: np.ndarray, y: np.ndarray) -> dict:
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    if x.size < 10:
        return {"n": int(x.size)}
    return {
        "n": int(x.size),
        "pearson_r": float(np.corrcoef(x, y)[0, 1]),
        "spearman_r": float(stats.spearmanr(x, y).statistic),
        "sign_concordance": float(np.mean(np.sign(x) == np.sign(y))),
        "slope": float(np.polyfit(x, y, 1)[0]),
    }


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--high-moi", required=True)
    ap.add_argument("--conventional", required=True)
    ap.add_argument("--fr-high-moi", required=True)
    ap.add_argument("--fr-conventional", required=True)
    ap.add_argument("--outdir", required=True)
    #: Restrict the comparison to the pairs each method calls, so the correlation
    #: is not dominated by the overwhelming majority of true zeros.
    ap.add_argument("--fdr", type=float, default=0.05)
    args = ap.parse_args(argv)
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)

    hm = load_regression(Path(args.high_moi)).rename(columns={"log2fc": "hm_log2fc", "fdr": "hm_fdr"})
    cv = load_regression(Path(args.conventional)).rename(columns={"log2fc": "cv_log2fc", "fdr": "cv_fdr"})
    fr_hm = load_fr(Path(args.fr_high_moi)).rename(columns={"fr_effect": "fr_hm", "fr_qvalue": "fr_hm_q"})
    fr_cv = load_fr(Path(args.fr_conventional)).rename(columns={"fr_effect": "fr_cv", "fr_qvalue": "fr_cv_q"})
    log.info("rows: high-MOI %d, conventional %d, FR high-MOI %d, FR conventional %d",
             len(hm), len(cv), len(fr_hm), len(fr_cv))

    joined = hm.merge(cv, on=["target", "gene"], how="inner")
    joined = joined.merge(fr_hm, on=["target", "gene"], how="left")
    joined = joined.merge(fr_cv, on=["target", "gene"], how="left")
    log.info("shared (target, gene) pairs: %d over %d targets", len(joined), joined["target"].nunique())
    joined.to_parquet(out / "yao_effect_comparison.parquet") if False else None

    rows = []
    masks = {
        "all_shared": np.ones(len(joined), dtype=bool),
        "called_by_conventional": (joined["cv_fdr"] < args.fdr).to_numpy(),
        "called_by_high_moi": (joined["hm_fdr"] < args.fdr).to_numpy(),
        "called_by_either": ((joined["cv_fdr"] < args.fdr) | (joined["hm_fdr"] < args.fdr)).to_numpy(),
    }
    comparisons = {
        "high_moi_vs_conventional": ("hm_log2fc", "cv_log2fc"),
        "high_moi_vs_fr_perturb_high_moi": ("hm_log2fc", "fr_hm"),
        "conventional_vs_fr_perturb_conventional": ("cv_log2fc", "fr_cv"),
        "fr_perturb_high_moi_vs_fr_perturb_conventional": ("fr_hm", "fr_cv"),
    }
    for mname, mask in masks.items():
        sub = joined[mask]
        for cname, (a, b) in comparisons.items():
            if a not in sub or b not in sub:
                continue
            stat = agreement(sub[a].to_numpy(dtype=float), sub[b].to_numpy(dtype=float))
            rows.append({"subset": mname, "comparison": cname, **stat})
    table = pd.DataFrame(rows)
    table.to_csv(out / "yao_individual_effect_agreement.csv", index=False)
    print(table.round(4).to_string(index=False))

    # --- own-gene knockdown: the most direct check -------------------------
    own = joined[joined["target"] == joined["gene"]].copy()
    own_rows = {
        "n_targets_with_own_gene_measured": int(len(own)),
        "high_moi_median_own_gene_log2fc": float(own["hm_log2fc"].median()) if len(own) else float("nan"),
        "conventional_median_own_gene_log2fc": float(own["cv_log2fc"].median()) if len(own) else float("nan"),
        "high_moi_frac_own_gene_down": float((own["hm_log2fc"] < 0).mean()) if len(own) else float("nan"),
        "conventional_frac_own_gene_down": float((own["cv_log2fc"] < 0).mean()) if len(own) else float("nan"),
        "high_moi_frac_own_gene_called_down": float(
            ((own["hm_fdr"] < args.fdr) & (own["hm_log2fc"] < 0)).mean()
        )
        if len(own)
        else float("nan"),
        "conventional_frac_own_gene_called_down": float(
            ((own["cv_fdr"] < args.fdr) & (own["cv_log2fc"] < 0)).mean()
        )
        if len(own)
        else float("nan"),
    }
    own.to_csv(out / "yao_own_gene_knockdown.csv", index=False)
    (out / "yao_benchmark_summary.json").write_text(
        json.dumps(
            {
                "fdr_alpha": args.fdr,
                "n_shared_target_gene_pairs": int(len(joined)),
                "n_shared_targets": int(joined["target"].nunique()),
                "own_gene": own_rows,
                "caveat": (
                    "Agreement on individual perturbation effects says nothing about whether pairwise "
                    "interactions are recoverable in this screen. The pairwise coverage is reported "
                    "separately in interaction_coverage.csv."
                ),
            },
            indent=2,
        )
        + "\n"
    )
    print(json.dumps(own_rows, indent=2))
    # a compact file for the figures
    keep = joined.sample(n=min(400_000, len(joined)), random_state=0) if len(joined) > 400_000 else joined
    keep.to_csv(out / "yao_effect_comparison_sample.csv.gz", index=False, compression="gzip")
    return 0


if __name__ == "__main__":
    sys.exit(main())
