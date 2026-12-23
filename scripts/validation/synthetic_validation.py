#!/usr/bin/env python
"""Synthetic validation of the pairwise genetic interaction stage.

Runs the scenario x seed grid defined in
``GENETIC_INTERACTION_VALIDATION_PROTOCOL.md`` and writes tidy results. The
generator (``tests/make_synthetic_gi.py``) writes the response on the scale the
estimator models, so the interaction of every (pair, gene) is known exactly and
the metrics below are measured against that truth, not against another method.

Outputs
-------
``synthetic_runs.csv``        one row per (scenario, seed, pair): recovery metrics
``synthetic_genes.csv``       one row per (scenario, seed, pair, gene): estimate vs truth
``synthetic_coverage.csv``    one row per (scenario, seed, pair): feasibility and reason
``synthetic_summary.csv``     one row per scenario: the protocol's criteria
``synthetic_scaling.csv``     runtime / memory vs cells, pairs and genes

Usage
-----
    python synthetic_validation.py --outdir <results/synthetic> [--seeds 10] [--quick]
"""

from __future__ import annotations

import argparse
import json
import logging
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve()
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / "src"))
sys.path.insert(0, str(REPO / "tests"))

from make_synthetic_gi import NTC_LABEL, PairSpec, gi_config, make_gi_dataset  # noqa: E402

from perturbseq_pipeline import genetic_interactions as gi  # noqa: E402

logging.basicConfig(level=logging.WARNING, format="%(asctime)s %(levelname)s %(message)s")
log = logging.getLogger("synthetic")
logging.getLogger("perturbseq_pipeline").setLevel(logging.ERROR)

FDR_ALPHA = 0.05

#: scenario -> (generator kwargs, config overrides, what it is for)
SCENARIOS = {
    # --- recovery -------------------------------------------------------
    "additive_null": (
        dict(pairs=[PairSpec("A", "B", interaction=0.0, effect_a=1.2, effect_b=-1.0, n_effect_genes=60)]),
        {},
        "exactly additive joint response with strong individual effects",
    ),
    "negative_interaction": (
        dict(pairs=[PairSpec("A", "B", interaction=-0.6, n_interaction_genes=20)]),
        {},
        "joint response below the additive prediction",
    ),
    "positive_interaction": (
        dict(pairs=[PairSpec("A", "B", interaction=0.6, n_interaction_genes=20)]),
        {},
        "joint response above the additive prediction",
    ),
    "weak_interaction": (
        dict(pairs=[PairSpec("A", "B", interaction=0.2, n_interaction_genes=20)]),
        {},
        "a small departure, at the edge of detectability",
    ),
    "strong_main_effects_only": (
        dict(pairs=[PairSpec("A", "B", interaction=0.0, effect_a=1.5, effect_b=1.5, n_effect_genes=50)]),
        {},
        "large individual effects must not be read as an interaction",
    ),
    "mixed_pairs": (
        dict(
            pairs=[
                PairSpec("A", "B", interaction=-0.6, n_interaction_genes=20),
                PairSpec("C", "D", interaction=0.0),
                PairSpec("E", "F", interaction=0.5, n_interaction_genes=15),
            ]
        ),
        {},
        "several pairs of different kinds in one object",
    ),
    # --- coverage and design ---------------------------------------------
    "rare_combination": (
        dict(pairs=[PairSpec("A", "B", interaction=-0.6, n_ab=30, n_interaction_genes=20)]),
        {},
        "few double-perturbation cells",
    ),
    "unequal_representation": (
        dict(pairs=[PairSpec("A", "B", interaction=-0.6, n_a=400, n_b=60, n_ab=90, n_interaction_genes=20)]),
        {},
        "very different group sizes",
    ),
    "small_sample": (
        dict(pairs=[PairSpec("A", "B", interaction=-0.6, n_a=40, n_b=40, n_ab=40, n_interaction_genes=20)], n_reference=150),
        {},
        "every group small",
    ),
    "large_sample": (
        dict(pairs=[PairSpec("A", "B", interaction=-0.6, n_a=600, n_b=600, n_ab=600, n_interaction_genes=20)], n_reference=1200),
        {},
        "every group large",
    ),
    "batch_effects": (
        dict(pairs=[PairSpec("A", "B", interaction=-0.6, n_interaction_genes=20)], n_lanes=4, batch_shift=0.8),
        {},
        "strong per-lane shifts",
    ),
    "biological_replicates": (
        dict(
            pairs=[PairSpec("A", "B", interaction=-0.6, n_a=400, n_b=400, n_ab=400, n_interaction_genes=20)],
            n_replicates=4,
            n_reference=800,
        ),
        {"genetic_interactions.replicate_key": "replicate"},
        "replicate-level inference available",
    ),
    "variable_guide_burden": (
        dict(
            pairs=[PairSpec("A", "B", interaction=-0.6, n_a=250, n_b=250, n_ab=250, n_interaction_genes=20)],
            high_moi_background=5,
            n_reference=500,
            constant_guide_burden=False,
        ),
        {"genetic_interactions.method": "high_moi"},
        "guide count varies with the number of targets",
    ),
    "high_moi_background": (
        dict(
            pairs=[PairSpec("A", "B", interaction=-0.6, n_a=250, n_b=250, n_ab=250, n_interaction_genes=20)],
            high_moi_background=6,
            n_reference=600,
        ),
        {"genetic_interactions.method": "high_moi"},
        "random co-occurring perturbations in every cell",
    ),
    # --- refusal ----------------------------------------------------------
    "perfectly_cooccurring": (
        dict(pairs=[PairSpec("A", "B", interaction=0.6, perfectly_cooccurring=True)]),
        {},
        "A never occurs without B: structurally non-identifiable",
    ),
    "missing_controls": (
        dict(pairs=[PairSpec("A", "B", interaction=0.6)], n_reference=10),
        {},
        "almost no cells carrying neither target",
    ),
    "undercovered": (
        dict(pairs=[PairSpec("A", "B", interaction=0.6, n_ab=5)]),
        {},
        "too few double-perturbation cells",
    ),
    "confounded_burden": (
        dict(pairs=[PairSpec("A", "B", interaction=0.6)], constant_guide_burden=False),
        {},
        "guide burden tracks the product term exactly",
    ),
}


def _truth(data, a, b, genes):
    """Planted interaction per gene. A pair the generator never configured (a
    background high-MOI pair, say) has no planted interaction: its truth is 0,
    not missing."""
    t = data.truth
    sel = t[(t.target_a == a) & (t.target_b == b)].set_index("gene")["interaction"]
    return sel.reindex(genes).fillna(0.0).to_numpy()


def run_scenario(name, gen_kwargs, overrides, seed, n_resamples):
    cfg = gi_config(**{"genetic_interactions.n_resamples": n_resamples, **overrides})
    data = make_gi_dataset(seed=seed, **gen_kwargs)
    t0 = time.time()
    res = gi.run_genetic_interactions(data.adata, cfg)
    elapsed = time.time() - t0
    cov_rows, run_rows, gene_rows = [], [], []
    if res is None:
        return cov_rows, run_rows, gene_rows, elapsed
    cov = res.coverage
    cov = cov[~cov["is_negative_control_pair"]] if "is_negative_control_pair" in cov.columns else cov
    for _, r in cov.iterrows():
        cov_rows.append(
            {
                "scenario": name,
                "seed": seed,
                "target_a": r["target_a"],
                "target_b": r["target_b"],
                "feasibility": r["feasibility"],
                "reason": r["reason"],
                "fitted": bool(r["fitted"]),
                "n_cells_ab": r.get("n_cells_ab", np.nan),
                "in_effect_matrix": f"{r['target_a']}:{r['target_b']}" in set(res.effect_matrix.index),
            }
        )
    if res.effect_matrix.empty:
        return cov_rows, run_rows, gene_rows, elapsed
    sig = res.significance
    genes = list(res.effect_matrix.columns)
    for key, grp in sig.groupby(["target_a", "target_b"]):
        a, b = key
        truth = _truth(data, a, b, grp["gene"].to_numpy())
        est = grp["interaction_effect"].to_numpy()
        called = grp["significant"].to_numpy(dtype=bool)
        planted = truth != 0
        covered = (grp["ci_low"].to_numpy() <= truth) & (truth <= grp["ci_high"].to_numpy())
        summ = res.summary[(res.summary.target_a == a) & (res.summary.target_b == b)].iloc[0]
        run_rows.append(
            {
                "scenario": name,
                "seed": seed,
                "target_a": a,
                "target_b": b,
                "n_genes": len(grp),
                "n_planted": int(planted.sum()),
                "planted_effect": float(truth[planted][0]) if planted.any() else 0.0,
                "bias_planted": float(np.mean(est[planted] - truth[planted])) if planted.any() else np.nan,
                "bias_null": float(np.mean(est[~planted])) if (~planted).any() else np.nan,
                "rmse": float(np.sqrt(np.mean((est - truth) ** 2))),
                "pearson_r": float(np.corrcoef(est, truth)[0, 1]) if truth.std() > 0 else np.nan,
                "sign_concordance": float(np.mean(np.sign(est[planted]) == np.sign(truth[planted])))
                if planted.any()
                else np.nan,
                "power": float(np.mean(called[planted])) if planted.any() else np.nan,
                "false_calls": int((called & ~planted).sum()),
                "true_calls": int((called & planted).sum()),
                "n_calls": int(called.sum()),
                "frac_p_below_05_null": float(np.mean(grp["pval"].to_numpy()[~planted] < 0.05))
                if (~planted).any()
                else np.nan,
                "ci_coverage": float(np.mean(covered)),
                "pair_pvalue": float(summ["pair_pvalue_resample"]),
                "gc_lambda": float(summ["gc_lambda"]),
                "inference_level": summ["inference_level"],
                "n_resample_blocks": int(summ.get("n_resample_blocks", 0)),
                "feasibility": summ["feasibility"],
                "median_mde": float(summ.get("median_minimum_detectable_effect", np.nan)),
            }
        )
        for g, e, t_, c in zip(grp["gene"], est, truth, called):
            gene_rows.append(
                {"scenario": name, "seed": seed, "target_a": a, "target_b": b, "gene": g,
                 "estimate": float(e), "truth": float(t_), "called": bool(c)}
            )
    return cov_rows, run_rows, gene_rows, elapsed


def scaling_sweep(outdir: Path, n_resamples: int) -> pd.DataFrame:
    """Runtime and peak memory against cells, pairs and genes."""
    rows = []
    for label, kwargs, overrides in [
        ("cells_600", dict(pairs=[PairSpec("A", "B", interaction=-0.5, n_a=100, n_b=100, n_ab=100)], n_reference=300), {}),
        ("cells_2400", dict(pairs=[PairSpec("A", "B", interaction=-0.5, n_a=400, n_b=400, n_ab=400)], n_reference=1200), {}),
        ("cells_9600", dict(pairs=[PairSpec("A", "B", interaction=-0.5, n_a=1600, n_b=1600, n_ab=1600)], n_reference=4800), {}),
        ("genes_120", dict(pairs=[PairSpec("A", "B", interaction=-0.5)], n_genes=120), {}),
        ("genes_600", dict(pairs=[PairSpec("A", "B", interaction=-0.5)], n_genes=600), {}),
        ("genes_2000", dict(pairs=[PairSpec("A", "B", interaction=-0.5)], n_genes=2000), {}),
        (
            "pairs_1",
            dict(pairs=[PairSpec("A", "B", interaction=-0.5)]),
            {},
        ),
        (
            "pairs_6",
            dict(pairs=[PairSpec(f"T{i}", f"T{i}b", interaction=-0.5) for i in range(6)]),
            {},
        ),
        ("chunk_32", dict(pairs=[PairSpec("A", "B", interaction=-0.5)], n_genes=600), {"__chunk__": 32}),
        ("chunk_1024", dict(pairs=[PairSpec("A", "B", interaction=-0.5)], n_genes=600), {"__chunk__": 1024}),
    ]:
        chunk = overrides.pop("__chunk__", None)
        cfg = gi_config(**{"genetic_interactions.n_resamples": n_resamples, **overrides})
        if chunk:
            cfg.scaling.effect_gene_chunk = chunk
        data = make_gi_dataset(seed=0, **kwargs)
        t0 = time.time()
        res = gi.run_genetic_interactions(data.adata, cfg)
        rows.append(
            {
                "case": label,
                "n_cells": int(data.adata.n_obs),
                "n_genes": int(data.adata.n_vars),
                "n_candidate_pairs": int(res.info["n_candidate_pairs"]) if res else 0,
                "n_fitted_pairs": int(res.info["n_tested_pairs"]) if res else 0,
                "gene_chunk": int(cfg.scaling.effect_gene_chunk),
                "n_resamples": n_resamples,
                "seconds": round(time.time() - t0, 2),
                "peak_rss_mb": round(gi._peak_memory_mb(), 1),
            }
        )
        log.warning("scaling %s: %.2fs", label, rows[-1]["seconds"])
    return pd.DataFrame(rows)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--seeds", type=int, default=10)
    ap.add_argument("--n-resamples", type=int, default=200)
    ap.add_argument("--quick", action="store_true", help="3 seeds, 50 resamples")
    args = ap.parse_args(argv)
    if args.quick:
        args.seeds, args.n_resamples = 3, 50
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    cov_all, run_all, gene_all, timing = [], [], [], []
    for name, (gen_kwargs, overrides, purpose) in SCENARIOS.items():
        for seed in range(args.seeds):
            cov, run, genes, elapsed = run_scenario(name, gen_kwargs, overrides, seed, args.n_resamples)
            cov_all += cov
            run_all += run
            gene_all += genes
            timing.append({"scenario": name, "seed": seed, "seconds": round(elapsed, 2)})
        log.warning("scenario %s done (%d seeds)", name, args.seeds)

    cov_df = pd.DataFrame(cov_all)
    run_df = pd.DataFrame(run_all)
    gene_df = pd.DataFrame(gene_all)
    cov_df.to_csv(outdir / "synthetic_coverage.csv", index=False)
    run_df.to_csv(outdir / "synthetic_runs.csv", index=False)
    gene_df.to_csv(outdir / "synthetic_genes.csv", index=False)
    pd.DataFrame(timing).to_csv(outdir / "synthetic_timing.csv", index=False)

    # --- per-scenario summary, in the protocol's terms ---------------------
    rows = []
    for name, (_, _, purpose) in SCENARIOS.items():
        r = run_df[run_df.scenario == name]
        c = cov_df[cov_df.scenario == name]
        row = {
            "scenario": name,
            "purpose": purpose,
            "n_seeds": int(c["seed"].nunique()) if len(c) else 0,
            "n_pairs_fitted": int(r.shape[0]),
            "feasibility_statuses": ";".join(sorted(set(c["feasibility"]))) if len(c) else "",
            "any_refused_pair_in_effect_matrix": bool(
                ((~c["fitted"]) & c["in_effect_matrix"]).any()
            ) if len(c) else False,
        }
        if len(r):
            planted = r["n_planted"] > 0
            row.update(
                {
                    "mean_bias_planted": float(r.loc[planted, "bias_planted"].mean()) if planted.any() else np.nan,
                    "mean_bias_null": float(r["bias_null"].mean()),
                    "mean_rmse": float(r["rmse"].mean()),
                    "mean_pearson_r": float(r.loc[planted, "pearson_r"].mean()) if planted.any() else np.nan,
                    "mean_sign_concordance": float(r.loc[planted, "sign_concordance"].mean()) if planted.any() else np.nan,
                    "mean_power": float(r.loc[planted, "power"].mean()) if planted.any() else np.nan,
                    "type_I_error_null_genes": float(r["frac_p_below_05_null"].mean()),
                    "empirical_fdr": float(r["false_calls"].sum() / max(r["n_calls"].sum(), 1)),
                    "mean_ci_coverage": float(r["ci_coverage"].mean()),
                    "frac_pair_p_below_05": float((r["pair_pvalue"] < 0.05).mean()),
                    "median_gc_lambda": float(r["gc_lambda"].median()),
                    "median_mde": float(r["median_mde"].median()),
                    "inference_levels": ";".join(sorted(set(r["inference_level"]))),
                }
            )
        rows.append(row)
    summary = pd.DataFrame(rows)
    summary.to_csv(outdir / "synthetic_summary.csv", index=False)

    scaling = scaling_sweep(outdir, args.n_resamples)
    scaling.to_csv(outdir / "synthetic_scaling.csv", index=False)

    meta = {
        "seeds": args.seeds,
        "n_resamples": args.n_resamples,
        "fdr_alpha": FDR_ALPHA,
        "n_scenarios": len(SCENARIOS),
        "generated": time.strftime("%Y-%m-%dT%H:%M:%S"),
    }
    (outdir / "synthetic_run_meta.json").write_text(json.dumps(meta, indent=2) + "\n")
    print(summary.to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
