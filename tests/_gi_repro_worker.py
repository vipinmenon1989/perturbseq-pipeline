"""Run the genetic interaction stage once and dump its tables.

Used by ``test_genetic_interactions_reproducibility.py`` to execute the stage in
a *separate Python process*, which is the only way to exercise the per-process
hash salt that P1-6 was about. Not a test module itself.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from make_synthetic_gi import PairSpec, gi_config, make_gi_dataset  # noqa: E402

from perturbseq_pipeline import genetic_interactions as gi  # noqa: E402


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--config-seed", type=int, default=None)
    ap.add_argument("--data-seed", type=int, default=11)
    ap.add_argument("--swap-pair-order", action="store_true")
    ap.add_argument("--gene-chunk", type=int, default=None)
    ap.add_argument("--n-resamples", type=int, default=100)
    args = ap.parse_args(argv)

    a, b = ("B", "A") if args.swap_pair_order else ("A", "B")
    d = make_gi_dataset(
        [PairSpec("A", "B", interaction=0.5, n_interaction_genes=8)],
        seed=args.data_seed,
    )
    overrides = {
        "genetic_interactions.pairs": [[a, b]],
        "genetic_interactions.n_resamples": args.n_resamples,
    }
    if args.config_seed is not None:
        overrides["genetic_interactions.seed"] = args.config_seed
    cfg = gi_config(**overrides)
    if args.gene_chunk is not None:
        cfg.scaling.effect_gene_chunk = args.gene_chunk
    res = gi.run_genetic_interactions(d.adata, cfg)
    if res is None:
        raise SystemExit("stage returned None")

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    sig = res.significance.sort_values(["target_a", "target_b", "gene"], kind="mergesort")
    sig.to_csv(out / "significance.csv", index=False)
    res.coverage.to_csv(out / "coverage.csv", index=False)
    (out / "env.json").write_text(json.dumps({"pythonhashseed": __import__("os").environ.get("PYTHONHASHSEED")}))
    return 0


if __name__ == "__main__":
    sys.exit(main())
