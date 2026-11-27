"""The report must build with every new stage populated.

These tests exist because of a real defect: the context-scoring block reused the
local name ``res``, shadowing ``inputs.perturbation`` for the rest of
``build_report``. The stage's own unit tests all passed — they never built a
report — and the failure only appeared in a seven-minute run on real data.

So: assemble a ReportInputs with each new stage present and render the report.
Anything that shadows, misses an attribute or breaks a template reference fails
here in seconds instead.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).parent))

from make_synthetic_heterogeneous import (  # noqa: E402
    SyntheticSpec,
    make_synthetic_heterogeneous,
)

from perturbseq_pipeline.cell_type.context_workflow import run_context_score_stage  # noqa: E402
from perturbseq_pipeline.cell_type.metadata import (  # noqa: E402
    resolve_cell_types,
    resolve_experimental_units,
)
from perturbseq_pipeline.cell_type.replicate_workflow import run_replicate_stage  # noqa: E402
from perturbseq_pipeline.cell_type.workflow import run_cell_type_stage  # noqa: E402
from perturbseq_pipeline.config import Config  # noqa: E402
# Aliased: pytest would otherwise collect this imported function as a test.
from perturbseq_pipeline.perturbation import test_all_targets as run_all_targets  # noqa: E402
from perturbseq_pipeline.plots import FigureRegistry  # noqa: E402
from perturbseq_pipeline.report import ReportInputs, build_report  # noqa: E402
from perturbseq_pipeline.report_markdown import write_markdown_report  # noqa: E402


@pytest.fixture(scope="module")
def prepared(tmp_path_factory):
    """A small dataset with every new stage actually run on it."""
    adata = make_synthetic_heterogeneous(SyntheticSpec(seed=55, n_units=5, units_per_batch=5))
    cfg = Config()
    cfg.run.name = "report_modes"
    cfg.run.outdir = str(tmp_path_factory.mktemp("run"))
    cfg.cell_type.enabled = True
    cfg.cell_type.annotation.column = "cell_type_truth"
    cfg.replicate.enabled = True
    cfg.replicate.unit_column = "unit"
    cfg.replicate.max_genes = 80
    cfg.context_scores.enabled = True
    cfg.context_scores.n_permutations = 20
    cfg.context_scores.ps_score = False

    outdir = Path(cfg.run.outdir)
    registry = FigureRegistry(outdir=outdir, cfg=cfg)
    perturbation = run_all_targets(adata, cfg)

    ct = run_cell_type_stage(adata, cfg, registry, unit_fallback_columns=("unit",))
    rep = run_replicate_stage(
        adata, cfg, registry, ctx=ct.context, units=ct.units, cell_level=ct.results.differential
    )
    ctxs = run_context_score_stage(adata, cfg, registry, ctx=ct.context, units=ct.units)
    tables = {}
    for stage in (ct, rep, ctxs):
        tables.update({k: v for k, v in stage.tables.items() if v is not None and not v.empty})
    return cfg, registry, perturbation, ct, rep, ctxs, tables, outdir


def _inputs(prepared) -> ReportInputs:
    cfg, registry, perturbation, ct, rep, ctxs, tables, _ = prepared
    return ReportInputs(
        cfg=cfg,
        registry=registry,
        perturbation=perturbation,
        tables=tables,
        cell_type=ct,
        replicate=rep,
        context_scores=ctxs,
        module_status=pd.DataFrame([{"module": "cell_type", "status": "completed"}]),
        outputs={"Report": "report.html"},
    )


def test_every_new_stage_actually_ran(prepared):
    _, _, _, ct, rep, ctxs, _, _ = prepared
    assert ct.ran, "cell-type stage did not run; the rest of this file would be vacuous"
    assert rep.ran, "replicate stage did not run"
    assert ctxs.ran, "context-scoring stage did not run"


def test_html_report_builds_with_all_stages(prepared):
    """The regression that motivated this file."""
    _, _, _, _, _, _, _, outdir = prepared
    path = build_report(_inputs(prepared), outdir / "report.html")
    assert path.is_file()
    html = path.read_text()
    assert len(html) > 5000
    # Each new section reached the rendered page.
    assert 'id="cell_type"' in html
    assert 'id="replicate"' in html
    assert 'id="context_scores"' in html


def test_markdown_report_builds_with_all_stages(prepared):
    _, _, _, _, _, _, _, outdir = prepared
    path = write_markdown_report(_inputs(prepared), outdir / "report.md")
    assert path.is_file()
    text = path.read_text()
    assert "Cell-type-specific perturbation analysis" in text
    assert "Replicate-aware perturbation analysis" in text
    assert "Context-specific perturbation scoring" in text


def test_report_still_builds_with_no_new_stages(prepared):
    """Backward compatibility: the default report must not need any of them."""
    cfg, registry, perturbation, _, _, _, tables, outdir = prepared
    inputs = ReportInputs(
        cfg=cfg,
        registry=registry,
        perturbation=perturbation,
        tables=tables,
        module_status=pd.DataFrame([{"module": "perturbation", "status": "completed"}]),
        outputs={},
    )
    path = build_report(inputs, outdir / "report_default.html")
    html = path.read_text()
    assert path.is_file()
    assert 'id="cell_type"' not in html
    assert 'id="replicate"' not in html
    assert 'id="context_scores"' not in html


def test_perturbation_results_are_not_shadowed_by_a_stage(prepared):
    """`res` in build_report must still be the perturbation results at the end."""
    import inspect

    from perturbseq_pipeline import report as report_mod

    source = inspect.getsource(report_mod.build_report)
    # Only one assignment to the bare name `res` in the whole function.
    assignments = [l for l in source.splitlines() if l.strip().startswith("res = ")]
    assert assignments == ["    res = inputs.perturbation"], f"`res` is reassigned: {assignments}"
