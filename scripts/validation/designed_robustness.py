#!/usr/bin/env python
"""Robustness checks for a designed combinatorial run (protocol N4, N5, N6, W2).

Three questions, all answered on the processed object a pipeline run already
wrote, so nothing is re-normalised or re-clustered:

``contrast``  Does the covariate-adjusted model agree with the simplest
              defensible estimator -- the raw four-group difference of means?
``scale``     Does the conclusion survive changing the response scale from
              ``lognorm`` (multiplicative additivity of fold change) to
              ``normalized`` (additivity of expression difference)?
``split``     Split the experimental units (lanes, or the key given) into two
              halves and re-estimate in each. Agreement between halves is a
              reproducibility check **within** the screen; it is not biological
              replication and is labelled as such.

Optionally ``--replicate-key`` reruns the stage treating that obs column as a
biological replicate, as an explicitly labelled sensitivity analysis.

Usage
-----
    python designed_robustness.py --run <results/norman2019> --config <config.yaml> \
        --outdir <results/norman2019_robustness> [--split-key lane_id] [--replicate-key hto]
"""

from __future__ import annotations

import argparse
import json
import logging
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve()
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / "src"))

import anndata as ad  # noqa: E402

from perturbseq_pipeline import genetic_interactions as gi  # noqa: E402
from perturbseq_pipeline.config import Config  # noqa: E402

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
log = logging.getLogger("robustness")
logging.getLogger("perturbseq_pipeline.genetic_interactions").setLevel(logging.WARNING)


def agreement(x, y) -> dict:
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    if x.size < 10:
        return {"n": int(x.size)}
    from scipy import stats

    return {
        "n": int(x.size),
        "pearson_r": float(np.corrcoef(x, y)[0, 1]),
        "spearman_r": float(stats.spearmanr(x, y).statistic),
        "sign_concordance": float(np.mean(np.sign(x) == np.sign(y))),
        "median_abs_difference": float(np.median(np.abs(x - y))),
    }


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", required=True, help="a completed pipeline run directory")
    ap.add_argument("--config", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--split-key", default="lane_id")
    ap.add_argument("--replicate-key")
    ap.add_argument("--h5ad", help="processed .h5ad; default <run>/processed.h5ad")
    args = ap.parse_args(argv)
    run, out = Path(args.run), Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    cfg = Config.from_yaml(args.config)
    cfg.validate()

    results = {}

    # --- N4: model vs the raw four-group contrast --------------------------
    sig = pd.read_csv(run / "tables" / "interaction_significance.csv")
    raw = (
        sig["mean_ab_observed"] - sig["mean_a_only"] - sig["mean_b_only"] + sig["mean_reference"]
    ).to_numpy()
    results["model_vs_raw_four_group_contrast"] = {
        "all": agreement(sig["interaction_effect"], raw),
        "called_only": agreement(
            sig.loc[sig["significant"], "interaction_effect"], raw[sig["significant"].to_numpy(dtype=bool)]
        ),
    }
    pd.DataFrame(
        {
            "target_a": sig["target_a"], "target_b": sig["target_b"], "gene": sig["gene"],
            "model_estimate": sig["interaction_effect"], "raw_contrast": raw,
            "significant": sig["significant"],
        }
    ).to_csv(out / "model_vs_raw_contrast.csv.gz", index=False, compression="gzip")

    h5 = Path(args.h5ad) if args.h5ad else run / "processed.h5ad"
    if not h5.is_file():
        log.warning("%s not found; scale and split checks skipped", h5)
        (out / "robustness_summary.json").write_text(json.dumps(results, indent=2) + "\n")
        return 0
    log.info("reading %s", h5)
    adata = ad.read_h5ad(h5)

    base = pd.read_csv(run / "tables" / "interaction_effect_matrix.csv", index_col=0)

    # --- N5: response scale ------------------------------------------------
    cfg_lin = Config.from_yaml(args.config)
    cfg_lin.genetic_interactions.response_scale = "normalized"
    cfg_lin.validate()
    lin = gi.run_genetic_interactions(adata, cfg_lin)
    if lin is not None and not lin.effect_matrix.empty:
        shared = base.index.intersection(lin.effect_matrix.index)
        cols = base.columns.intersection(lin.effect_matrix.columns)
        a = base.loc[shared, cols].to_numpy().ravel()
        b = lin.effect_matrix.loc[shared, cols].to_numpy().ravel()
        results["response_scale_lognorm_vs_normalized"] = agreement(a, b)
        # the called genes are the ones a conclusion would rest on
        s = pd.read_csv(run / "tables" / "interaction_significance.csv")
        called = s[s["significant"]]
        key = list(zip(called["target_a"] + ":" + called["target_b"], called["gene"]))
        lm = lin.effect_matrix
        bvals, avals = [], []
        for pair, gene in key:
            if pair in lm.index and gene in lm.columns:
                avals.append(float(base.loc[pair, gene]))
                bvals.append(float(lm.loc[pair, gene]))
        results["response_scale_on_called_genes"] = agreement(avals, bvals)
        lin.effect_matrix.to_csv(out / "effect_matrix_normalized_scale.csv")

    # --- N6: split-half over the experimental units ------------------------
    key = args.split_key
    if key in adata.obs.columns:
        levels = sorted(set(adata.obs[key].astype(str)))
        half_a = set(levels[::2])
        mask = adata.obs[key].astype(str).isin(half_a).to_numpy()
        log.info("split on %s: %d vs %d cells (%s | %s)", key, int(mask.sum()), int((~mask).sum()),
                 ",".join(sorted(half_a)), ",".join(l for l in levels if l not in half_a))
        halves = {}
        for name, sel in (("half_1", mask), ("half_2", ~mask)):
            sub = adata[sel].copy()
            res = gi.run_genetic_interactions(sub, cfg)
            halves[name] = res.effect_matrix if res is not None else pd.DataFrame()
            if res is not None:
                res.effect_matrix.to_csv(out / f"effect_matrix_{name}.csv")
                res.coverage.to_csv(out / f"coverage_{name}.csv", index=False)
            del sub
        if all(not h.empty for h in halves.values()):
            idx = halves["half_1"].index.intersection(halves["half_2"].index)
            cols = halves["half_1"].columns.intersection(halves["half_2"].columns)
            a = halves["half_1"].loc[idx, cols].to_numpy().ravel()
            b = halves["half_2"].loc[idx, cols].to_numpy().ravel()
            results["split_half_reproducibility"] = {
                "split_key": key,
                "n_pairs_in_both_halves": int(len(idx)),
                **agreement(a, b),
                "note": (
                    "Agreement between halves of the same screen. This is a reproducibility check within "
                    "one experiment, NOT biological replication."
                ),
            }
            # per-pair, restricted to the genes called in the full run
            s = pd.read_csv(run / "tables" / "interaction_significance.csv")
            called = s[s["significant"]]
            rows = []
            for pair, grp in called.groupby(called["target_a"] + ":" + called["target_b"]):
                if pair not in idx:
                    continue
                g = [x for x in grp["gene"] if x in cols]
                if len(g) < 5:
                    continue
                rows.append({"pair": pair, "n_called_genes": len(g),
                             **agreement(halves["half_1"].loc[pair, g], halves["half_2"].loc[pair, g])})
            if rows:
                per_pair = pd.DataFrame(rows)
                per_pair.to_csv(out / "split_half_per_pair.csv", index=False)
                results["split_half_per_pair"] = {
                    "n_pairs": int(len(per_pair)),
                    "median_pearson_r": float(per_pair["pearson_r"].median()),
                    "median_sign_concordance": float(per_pair["sign_concordance"].median()),
                    "frac_pairs_r_above_0.5": float((per_pair["pearson_r"] > 0.5).mean()),
                }
    else:
        log.warning("split key %r not in obs", key)

    # --- optional: replicate-key sensitivity -------------------------------
    if args.replicate_key and args.replicate_key in adata.obs.columns:
        cfg_rep = Config.from_yaml(args.config)
        cfg_rep.genetic_interactions.replicate_key = args.replicate_key
        cfg_rep.validate()
        rep = gi.run_genetic_interactions(adata, cfg_rep)
        if rep is not None and not rep.summary.empty:
            rep.summary.to_csv(out / f"summary_replicate_key_{args.replicate_key}.csv", index=False)
            results["replicate_key_sensitivity"] = {
                "replicate_key": args.replicate_key,
                "n_pairs_fitted": int(len(rep.summary)),
                "inference_levels": rep.summary["inference_level"].value_counts().to_dict(),
                "n_pairs_with_calls": int(
                    ((rep.summary["n_significant_positive"] + rep.summary["n_significant_negative"]) > 0).sum()
                ),
                "note": (
                    f"obs[{args.replicate_key!r}] is NOT documented as an independent biological replicate "
                    "in the source study. This run is a labelled sensitivity analysis, not the primary result."
                ),
            }
    (out / "robustness_summary.json").write_text(json.dumps(results, indent=2) + "\n")
    print(json.dumps(results, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
