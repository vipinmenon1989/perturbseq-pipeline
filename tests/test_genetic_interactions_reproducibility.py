"""Cross-process reproducibility of the genetic interaction stage (P1-6).

``test_execution_is_deterministic`` in ``test_genetic_interactions.py`` runs the
stage twice inside **one** interpreter, where ``hash()`` is stable for that
process's lifetime. That is why it passed while the bootstrap seed was derived
from ``hash()``: the defect only shows up across processes.

Every test here therefore runs the stage in a *subprocess*, and several of them
vary ``PYTHONHASHSEED`` explicitly, which is the knob the old derivation was
accidentally sensitive to.
"""
from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parent.parent
WORKER = Path(__file__).resolve().parent / "_gi_repro_worker.py"

# Columns that must be bit-identical no matter what.
_ESTIMATE_COLS = ("interaction_effect", "standard_error", "ci_low", "ci_high")
# Columns that come out of the resampling draw.
_RESAMPLE_COLS = ("pval", "fdr", "significant")


def _run(tmp_path: Path, tag: str, *, hashseed=None, **flags) -> dict:
    """Run the stage in a fresh interpreter and read back its tables."""
    out = tmp_path / tag
    env = dict(os.environ)
    env["PYTHONPATH"] = os.pathsep.join([str(ROOT / "src"), env.get("PYTHONPATH", "")])
    if hashseed is not None:
        env["PYTHONHASHSEED"] = str(hashseed)
    else:
        env.pop("PYTHONHASHSEED", None)
    cmd = [sys.executable, str(WORKER), "--out", str(out)]
    for key, value in flags.items():
        flag = "--" + key.replace("_", "-")
        if value is True:
            cmd.append(flag)
        elif value is not None and value is not False:
            cmd.extend([flag, str(value)])
    proc = subprocess.run(cmd, env=env, capture_output=True, text=True, timeout=900)
    assert proc.returncode == 0, f"worker failed:\n{proc.stdout}\n{proc.stderr}"
    return {
        "significance": pd.read_csv(out / "significance.csv"),
        "coverage": pd.read_csv(out / "coverage.csv"),
    }


#: Tolerance for comparisons that deliberately change the *execution order*.
#: Re-blocking a matrix product re-associates its floating-point additions, so
#: the last bits may move; this is the repository's existing convention for the
#: same comparison (see ``test_gene_chunking_does_not_change_the_result``).
#: Comparisons that hold the execution order fixed are checked bit-exactly, and
#: that is the distinction P1-6 turns on.
ORDER_ATOL = 1e-10


def _assert_cols_equal(a: pd.DataFrame, b: pd.DataFrame, cols, *, what: str, atol: float = 0.0) -> None:
    for c in cols:
        x, y = a[c].to_numpy(), b[c].to_numpy()
        if atol and np.issubdtype(x.dtype, np.floating):
            np.testing.assert_allclose(x, y, rtol=0, atol=atol, err_msg=f"{c} differs {what}")
        else:
            np.testing.assert_array_equal(x, y, err_msg=f"{c} differs {what}")


# ---------------------------------------------------------------------------
# The defect itself
# ---------------------------------------------------------------------------


def test_two_independent_processes_agree_completely(tmp_path):
    """The regression test for P1-6. Before the fix, the p-values differed here."""
    a = _run(tmp_path, "p1")
    b = _run(tmp_path, "p2")
    pd.testing.assert_frame_equal(a["significance"], b["significance"])
    pd.testing.assert_frame_equal(a["coverage"], b["coverage"])


@pytest.mark.parametrize("hashseed", ["0", "1", "12345", "random"])
def test_pythonhashseed_does_not_affect_any_result(tmp_path, hashseed):
    """``run.seed`` must be the only seed that matters, not the interpreter's salt."""
    base = _run(tmp_path, "base", hashseed=0)
    other = _run(tmp_path, f"hs{hashseed}", hashseed=hashseed)
    pd.testing.assert_frame_equal(base["significance"], other["significance"])
    pd.testing.assert_frame_equal(base["coverage"], other["coverage"])


def test_same_configured_seed_reproduces_the_resampling(tmp_path):
    a = _run(tmp_path, "s7a", config_seed=7, hashseed="random")
    b = _run(tmp_path, "s7b", config_seed=7, hashseed=0)
    _assert_cols_equal(a["significance"], b["significance"], _RESAMPLE_COLS, what="for one configured seed")


def test_changing_the_configured_seed_moves_the_resampling_but_not_the_estimates(tmp_path):
    """The seed must actually be in control: same estimates, a different draw."""
    a = _run(tmp_path, "seed7", config_seed=7)
    b = _run(tmp_path, "seed8", config_seed=8)
    _assert_cols_equal(a["significance"], b["significance"], _ESTIMATE_COLS, what="across configured seeds")
    assert not np.array_equal(
        a["significance"]["pval"].to_numpy(), b["significance"]["pval"].to_numpy()
    ), "a different configured seed produced an identical resampling draw - the seed is not wired through"


# ---------------------------------------------------------------------------
# Invariances that must survive the change
# ---------------------------------------------------------------------------


def test_pair_order_is_invariant_including_the_resampling(tmp_path):
    """A+B and B+A are one hypothesis, so they must share a bootstrap draw too.

    The pre-existing pair-order test only compares the effect matrix, which is
    deterministic and so could not have caught a per-order seed.
    """
    ab = _run(tmp_path, "ab")
    ba = _run(tmp_path, "ba", swap_pair_order=True)
    _assert_cols_equal(ab["significance"], ba["significance"], _ESTIMATE_COLS, what="under pair swap")
    _assert_cols_equal(ab["significance"], ba["significance"], _RESAMPLE_COLS, what="under pair swap")


def test_gene_chunking_does_not_change_anything_across_processes(tmp_path):
    """A different execution order over genes must not move any number materially.

    This is the one comparison here that is *not* bit-exact, and deliberately so:
    changing the chunk size re-blocks the matrix products, which re-associates
    their floating-point additions. Observed drift is ~3e-15 on a single element
    of 120. The call set must still be identical, and the estimates must agree to
    ``ORDER_ATOL``.
    """
    one = _run(tmp_path, "chunk_big", gene_chunk=10_000)
    many = _run(tmp_path, "chunk_small", gene_chunk=7)
    _assert_cols_equal(
        one["significance"], many["significance"], _ESTIMATE_COLS,
        what="across gene chunk sizes", atol=ORDER_ATOL,
    )
    _assert_cols_equal(
        one["significance"], many["significance"], ("pval", "fdr"),
        what="across gene chunk sizes", atol=ORDER_ATOL,
    )
    # the decision itself must not move at all
    _assert_cols_equal(
        one["significance"], many["significance"], ("significant",),
        what="across gene chunk sizes",
    )


def test_refusal_and_scope_are_unaffected_by_the_seeding(tmp_path):
    """Feasibility and interaction_scope are read off the design, never the draw."""
    a = _run(tmp_path, "scope_a", config_seed=7)
    b = _run(tmp_path, "scope_b", config_seed=8, hashseed="random")
    for col in ("feasibility", "fitted", "interaction_scope", "n_constructs_ab"):
        np.testing.assert_array_equal(
            a["coverage"][col].astype(str).to_numpy(),
            b["coverage"][col].astype(str).to_numpy(),
            err_msg=f"{col} moved with the seed",
        )
