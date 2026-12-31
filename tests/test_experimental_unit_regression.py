"""The declared experimental unit must govern replicate-level inference.

``replicate.unit_column`` is the researcher's statement about which samples are
independent. The pipeline uses that column or refuses the analysis and says why;
it never tests across another column instead.

These are integration tests. The cell-type stage and the replicate stage are
connected inside ``cli.run_pipeline``, so every scenario runs that driver on a
small ``.h5ad`` file. Only work that cannot influence the unit is replaced
(figures, clustering, the HTML report). Unit selection, the hand-over between the
stages, pseudobulk aggregation and the feasibility decision are the real code.

Every synthetic lane holds enough perturbed and control cells of each cell type,
so the number of units is the only thing that can make an analysis infeasible.
``test_named_lanes_are_accepted_as_declared`` verifies that premise.
"""

from __future__ import annotations

import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).parent))

from make_synthetic_heterogeneous import SyntheticSpec, make_synthetic_heterogeneous  # noqa: E402

from perturbseq_pipeline.config import Config  # noqa: E402
from perturbseq_pipeline.run_manifest import OPTIONAL_MODULES, STATUS_COMPLETED, STATUS_SKIPPED  # noqa: E402

MIN_REPLICATES = 3
MIN_CELLS = 20
CELLS_PER_GROUP = 30  # per lane, cell type and target; above every minimum used here
N_MISSING = 10

#: One (donor, pool) pair per sequencing lane.
ONE_DONOR_FOUR_LANES = [("donor1", f"pool{i}") for i in (1, 2, 3, 4)]
THREE_DONORS_SIX_LANES = [(f"donor{d}", f"pool{2 * d - 2 + k}") for d in (1, 2, 3) for k in (1, 2)]
ONE_DONOR_THREE_POOLS_SIX_LANES = [("donor1", f"pool{p}") for p in (1, 2, 3) for _ in (1, 2)]
FOUR_DONORS_FOUR_LANES = [(f"donor{i}", f"pool{i}") for i in (1, 2, 3, 4)]

both_modes = pytest.mark.parametrize("cell_types", [True, False], ids=["cell_types_on", "cell_types_off"])


@dataclass(repr=False)
class Outcome:
    """What one pipeline run did with the experimental unit."""

    replicate: object  # the ReplicateStage returned to the driver
    organoid: object  # the OrganoidStage returned to the driver, or None
    status: str
    modules: Dict[str, str]  # status of every stage of the run
    message: str  # status note plus the notes that reach the report
    tables: Path
    obs: pd.DataFrame  # the metadata written to the input file

    @property
    def column(self) -> str:
        return self.replicate.units.column

    @property
    def unit_ids(self) -> List[str]:
        return sorted(self.replicate.units.units.unique())

    def table(self, name: str) -> Optional[pd.DataFrame]:
        path = self.tables / f"{name}.csv"
        return pd.read_csv(path) if path.is_file() else None

    def __repr__(self) -> str:  # keeps failure messages readable
        return self.describe()

    def describe(self) -> str:
        return f"unit={self.column!r} ids={self.unit_ids} status={self.status!r} message={self.message!r}"


def _write_input(folder: Path, lanes: Sequence[Tuple[str, str]], drop: Sequence[str], missing: Optional[str]):
    """One lane per entry of ``lanes``; the biology is irrelevant, only the design matters."""
    adata = make_synthetic_heterogeneous(
        SyntheticSpec(
            seed=1,
            n_genes=150,
            n_effect_genes=15,
            cell_types=("progenitor", "neuron"),
            targets={"GLOBAL1": "global", "NULL1": "null"},
            n_units=len(lanes),
            n_cells_per_unit_per_type=CELLS_PER_GROUP,
            n_control_cells_per_unit=CELLS_PER_GROUP,
        )
    )
    index = adata.obs["unit"].astype(str).str.replace("unit", "").astype(int).to_numpy() - 1
    obs = pd.DataFrame(
        {
            "genotype": adata.obs["target_gene"].astype(str),
            "cell_type_truth": adata.obs["cell_type_truth"].astype(str),
            "lane_id": [f"lane{i + 1}" for i in index],
            "donor": [lanes[i][0] for i in index],
            "pool": [lanes[i][1] for i in index],
        },
        index=adata.obs_names,
    )
    if missing:
        obs.iloc[:N_MISSING, obs.columns.get_loc(missing)] = np.nan
    adata.obs = obs.drop(columns=list(drop))
    adata.uns.clear()
    adata.obsm.clear()
    del adata.layers["lognorm"]
    adata.write_h5ad(folder / "input.h5ad")
    return adata.obs.copy()


def _config(folder: Path, cell_types: bool, unit_column, pool_design: bool, organoid: bool, metadata: dict) -> Config:
    data = {name: {"enabled": False} for name in OPTIONAL_MODULES}
    data.update(
        {
            "run": {"name": "unit", "outdir": str(folder / "run"), "seed": 0},
            "input": {
                "mode": "h5ad",
                "h5ad": str(folder / "input.h5ad"),
                "guide_obs_column": "genotype",
                "counts_layer": "counts",
            },
            "metadata": {"require_for_multilane": False, **metadata},
            "qc": {"min_genes_per_cell": 10, "min_genes_final": 10, "max_pct_mt": 100},
            "perturbation": {"min_cells_per_target": 5, "top_n_report": 1},
            "compute": {"n_jobs": 1},
            "output": {"archive": False, "write_unfiltered_h5ad": False, "report_markdown_name": None},
            "cell_type": {
                "enabled": cell_types,
                "annotation": {"column": "cell_type_truth"},
                "min_cells_per_group": MIN_CELLS,
                "min_control_cells": MIN_CELLS,
            },
            "replicate": {
                "enabled": True,
                "unit_column": unit_column,
                "min_replicates": MIN_REPLICATES,
                "min_cells_per_sample": MIN_CELLS,
                "genes": "hvg",
            },
            "organoid": {"enabled": organoid, "design": {"pool_column": "pool" if pool_design else None}},
        }
    )
    return Config.from_dict(data)


def _stub_unrelated_work(mp: pytest.MonkeyPatch) -> None:
    """Replace slow work that has no influence on the experimental unit."""
    from perturbseq_pipeline import cluster, plots, report
    from perturbseq_pipeline.cell_type import plots as cell_type_plots
    from perturbseq_pipeline.cell_type import replicate_plots
    from perturbseq_pipeline.organoid import plots as organoid_plots

    def fake_clustering(expr, cfg):
        expr.obs[cluster.CLUSTER_KEY] = pd.Categorical(["0"] * expr.n_obs)
        expr.var["highly_variable"] = True
        return expr

    def fake_report(inputs, path):
        Path(path).write_text("report not built in this test")
        return Path(path)

    mp.setattr(cluster, "embed_and_cluster", fake_clustering)
    mp.setattr(report, "build_report", fake_report)
    for name in [n for n in vars(plots) if n.startswith("plot_")]:
        mp.setattr(plots, name, lambda *a, **k: None)
    for module in (cell_type_plots, replicate_plots, organoid_plots):
        mp.setattr(module, "make_all", lambda *a, **k: None)


@pytest.fixture(scope="module")
def pipeline(tmp_path_factory):
    """Run the real driver for a design, once per distinct set of arguments."""
    from perturbseq_pipeline.cell_type import replicate_workflow
    from perturbseq_pipeline.cli import run_pipeline
    from perturbseq_pipeline.organoid import workflow as organoid_workflow

    cache: Dict[tuple, Outcome] = {}
    returned: Dict[str, object] = {}

    def record(name, function):
        """Call the real stage and keep its return value."""

        def wrapper(*args, **kwargs):
            returned[name] = function(*args, **kwargs)
            return returned[name]

        return wrapper

    with pytest.MonkeyPatch.context() as mp:
        _stub_unrelated_work(mp)
        mp.setattr(
            replicate_workflow, "run_replicate_stage", record("replicate", replicate_workflow.run_replicate_stage)
        )
        mp.setattr(organoid_workflow, "run_organoid_stage", record("organoid", organoid_workflow.run_organoid_stage))

        def run(
            lanes,
            *,
            cell_types,
            unit_column,
            drop=(),
            missing=None,
            pool_design=False,
            organoid=False,
            lane_donors=None,
            key_column="lane_id",
        ) -> Outcome:
            key = (
                tuple(lanes), cell_types, unit_column, tuple(drop), missing, pool_design, organoid,
                tuple(lane_donors or ()), key_column,
            )  # fmt: skip
            if key not in cache:
                returned.clear()
                folder = tmp_path_factory.mktemp("unit_design")
                obs = _write_input(folder, lanes, drop, missing)
                metadata = {"key_column": key_column}
                if lane_donors:
                    rows = {key_column: [f"lane{i + 1}" for i in range(len(lanes))], "donor": lane_donors}
                    pd.DataFrame(rows).to_csv(folder / "samples.csv", index=False)
                    metadata["file"] = str(folder / "samples.csv")
                result = run_pipeline(_config(folder, cell_types, unit_column, pool_design, organoid, metadata))
                stage = returned["replicate"]
                modules = result.module_status.set_index("module")["status"].to_dict()
                cache[key] = Outcome(
                    replicate=stage,
                    organoid=returned.get("organoid"),
                    status=modules["replicate"],
                    modules=modules,
                    message=" | ".join([stage.status_note, *stage.notes]),
                    tables=Path(result.outdir) / "tables",
                    obs=obs,
                )
            return cache[key]

        yield run


def _assert_refused(outcome: Outcome) -> None:
    assert outcome.status == STATUS_SKIPPED, f"replicate analysis was not refused: {outcome.describe()}"
    assert outcome.table("replicate_differential") is None, "a refused analysis must not write test results"


def _assert_other_analyses_completed(outcome: Outcome) -> None:
    """Skipping replicate-level inference must not stop the rest of the run."""
    others = {name: status for name, status in outcome.modules.items() if name != "replicate" and status != "disabled"}
    assert {"perturbation", "report"} <= set(others)
    assert set(others.values()) == {STATUS_COMPLETED}, others


def _assert_refused_for_incomplete_ids(outcome: Outcome, column: str) -> None:
    """No partial analysis on the remaining units: skip, name the column, ask for complete metadata."""
    _assert_refused(outcome)
    assert column in outcome.message and "missing" in outcome.message
    assert "complete metadata" in outcome.message, "the user must be asked for complete metadata"
    _assert_other_analyses_completed(outcome)


def _assert_tested_across(outcome: Outcome, column: str, ids: Sequence[str]) -> None:
    """The analysis ran, and its units are exactly ``ids`` from ``column``."""
    assert (outcome.column, outcome.unit_ids) == (column, sorted(ids)), outcome.describe()
    assert outcome.status == STATUS_COMPLETED, outcome.describe()

    feasibility = outcome.table("replicate_feasibility")
    assert feasibility["testable"].all()
    assert (feasibility["n_units_usable"] == len(ids)).all()
    assert outcome.table("replicate_differential")["n_units"].max() == len(ids)

    # One pseudobulk sample per unit and group, holding every cell of that unit.
    samples = outcome.table("replicate_pseudobulk_samples")
    assert set(samples["experimental_unit"]) == set(ids)
    assert not samples.duplicated(["experimental_unit", "cell_type", "target_gene"]).any()
    cells_written = outcome.obs.groupby(column).size().to_dict()
    assert samples.groupby("experimental_unit")["n_cells"].sum().to_dict() == cells_written


# Premise: the fixture is feasible, so a refusal below can only come from the unit


@both_modes
def test_named_lanes_are_accepted_as_declared(pipeline, cell_types):
    """No column name is forbidden: a lane is a valid unit when the researcher names it."""
    outcome = pipeline(ONE_DONOR_FOUR_LANES, cell_types=cell_types, unit_column="lane_id")
    _assert_tested_across(outcome, "lane_id", ["lane1", "lane2", "lane3", "lane4"])


# Scenario A: one donor on several lanes


@both_modes
def test_a_one_donor_on_four_lanes_is_not_replication(pipeline, cell_types):
    outcome = pipeline(ONE_DONOR_FOUR_LANES, cell_types=cell_types, unit_column="donor")
    assert (outcome.column, outcome.unit_ids) == ("donor", ["donor1"]), outcome.describe()
    _assert_refused(outcome)
    assert "only one experimental unit" in outcome.message


# Scenario B: several donors, each on two lanes


@both_modes
def test_b_lanes_do_not_inflate_the_number_of_donors(pipeline, cell_types):
    outcome = pipeline(THREE_DONORS_SIX_LANES, cell_types=cell_types, unit_column="donor")
    _assert_tested_across(outcome, "donor", ["donor1", "donor2", "donor3"])


# Scenario C: the declared column does not exist


@both_modes
def test_c_missing_declared_column_is_refused_and_named(pipeline, cell_types):
    outcome = pipeline(THREE_DONORS_SIX_LANES, cell_types=cell_types, unit_column="donor", drop=["donor"])
    assert outcome.column in ("", "donor"), f"another column replaced the declared one: {outcome.describe()}"
    _assert_refused(outcome)
    assert "donor" in outcome.message, "the refusal must name the column that was requested"


# Scenario D: the declared column is incomplete (docs/replicate_analysis.md: "refused with a note")


@both_modes
def test_d_incomplete_declared_column_is_refused_and_named(pipeline, cell_types):
    outcome = pipeline(THREE_DONORS_SIX_LANES, cell_types=cell_types, unit_column="donor", missing="donor")
    assert outcome.column in ("", "donor"), f"another column replaced the declared one: {outcome.describe()}"
    _assert_refused_for_incomplete_ids(outcome, "donor")


def test_d_blank_id_in_the_sample_sheet_is_not_a_unit(pipeline):
    """The same rule when the ids come from metadata.file: a blank is not a donor called 'nan'."""
    outcome = pipeline(
        FOUR_DONORS_FOUR_LANES,
        cell_types=False,
        unit_column="donor",
        drop=["donor"],
        lane_donors=["donor1", "donor2", "donor3", None],
    )
    assert "nan" not in outcome.unit_ids, f"a missing id was counted as a unit: {outcome.describe()}"
    _assert_refused_for_incomplete_ids(outcome, "donor")


# Scenario E: organoid pools are the unit


def test_e_pool_design_with_organoid_analysis(pipeline):
    """CHOOSE-like: all pools come from one donor, and donor-level inference is not imposed."""
    outcome = pipeline(
        ONE_DONOR_THREE_POOLS_SIX_LANES, cell_types=True, unit_column="pool", pool_design=True, organoid=True
    )
    _assert_tested_across(outcome, "pool", ["pool1", "pool2", "pool3"])
    assert outcome.organoid.status == "completed"
    assert outcome.organoid.design.pool_column == "pool"
    assert outcome.organoid.design.n_pools == 3


@both_modes
def test_e_pool_declared_only_in_the_replicate_section(pipeline, cell_types):
    """Without organoid.design, replicate.unit_column alone must be enough."""
    outcome = pipeline(ONE_DONOR_THREE_POOLS_SIX_LANES, cell_types=cell_types, unit_column="pool")
    _assert_tested_across(outcome, "pool", ["pool1", "pool2", "pool3"])


def test_e_pool_is_also_the_lane_key(pipeline):
    """Layout of config/examples/choose_cell_type.yaml: one library per pool."""
    outcome = pipeline(
        FOUR_DONORS_FOUR_LANES, cell_types=True, unit_column="pool", drop=["lane_id"], key_column="pool"
    )
    _assert_tested_across(outcome, "pool", ["pool1", "pool2", "pool3", "pool4"])


# Scenario F: donor, pool and lane are all available


@both_modes
def test_f_declared_donor_wins_over_the_organoid_pool(pipeline, cell_types):
    """organoid.design describes the composition analysis, replicate.unit_column this one."""
    outcome = pipeline(
        THREE_DONORS_SIX_LANES,
        cell_types=cell_types,
        unit_column="donor",
        pool_design=True,
        organoid=cell_types,  # the composition analysis needs cell types
    )
    if cell_types:
        assert outcome.organoid.design.pool_column == "pool"  # keeps its own unit
        assert outcome.organoid.design.n_pools == 6
    _assert_tested_across(outcome, "donor", ["donor1", "donor2", "donor3"])


# Scenario G: cell-type analysis must not change the unit (every test above also runs in both modes)


@pytest.mark.parametrize("lanes", [ONE_DONOR_FOUR_LANES, THREE_DONORS_SIX_LANES], ids=["one_donor", "three_donors"])
def test_g_cell_type_analysis_does_not_change_the_unit(pipeline, lanes):
    on = pipeline(lanes, cell_types=True, unit_column="donor")
    off = pipeline(lanes, cell_types=False, unit_column="donor")
    assert (on.column, on.unit_ids) == (off.column, off.unit_ids)


# Scenario H: no unit declared in the replicate section


def test_h_declared_pool_is_used_when_unit_column_is_unset(pipeline):
    outcome = pipeline(ONE_DONOR_THREE_POOLS_SIX_LANES, cell_types=True, unit_column=None, pool_design=True)
    _assert_tested_across(outcome, "pool", ["pool1", "pool2", "pool3"])


@both_modes
def test_h_without_a_declared_unit_only_replicate_inference_is_skipped(pipeline, cell_types):
    """Nothing is declared, so lanes must not stand in; every other analysis still runs."""
    outcome = pipeline(ONE_DONOR_FOUR_LANES, cell_types=cell_types, unit_column=None)
    _assert_refused(outcome)
    assert "replicate.unit_column" in outcome.message, "the user must be told which setting to add"
    _assert_other_analyses_completed(outcome)


# Supporting checks: metadata ingestion, and stages that also receive a grouping of the cells


def test_blank_sample_sheet_entries_stay_missing(tmp_path):
    import anndata as ad

    from perturbseq_pipeline.io import LANE_KEY, attach_sample_metadata

    (tmp_path / "samples.csv").write_text("lane_id,donor,age,site\nL1,d1,30,x\nL2,,,y\nL3,d3,50,x\n")
    lanes = ["L3", "L1", "L2", "L1"]
    adata = ad.AnnData(np.zeros((4, 1), dtype="float32"), obs=pd.DataFrame({LANE_KEY: lanes}, index=list("abcd")))
    cfg = Config.from_dict({"metadata": {"file": str(tmp_path / "samples.csv"), "key_column": "lane_id"}})

    obs = attach_sample_metadata(adata, cfg, n_lanes=3).obs
    assert obs["donor"].isna().tolist() == obs["age"].isna().tolist() == [False, False, True, False]
    assert list(obs["donor"].cat.categories) == ["d1", "d3"]
    assert obs["donor"].dropna().tolist() == ["d3", "d1", "d1"]
    assert obs["age"].dropna().tolist() == [50, 30, 30]
    assert obs["site"].tolist() == ["x", "x", "y", "x"]


def test_harmony_accepts_cells_without_a_batch_id():
    """A blank batch entry forms its own group, as it did when it was stored as text."""
    pytest.importorskip("harmonypy")
    import anndata as ad

    from perturbseq_pipeline.cluster import _run_harmony

    labels = np.repeat(["b1", "b2", "nan"], 60)
    cfg = Config()
    cfg.cluster.batch_key = "batch"

    def corrected(batch):
        adata = ad.AnnData(np.zeros((180, 1), dtype="float32"))
        adata.obs["batch"] = pd.Categorical(batch)
        adata.obsm["X_pca"] = np.random.default_rng(0).normal(size=(180, 5))
        return adata.obsm[_run_harmony(adata, cfg)]

    blank = pd.Series(labels).where(labels != "nan")
    np.testing.assert_allclose(corrected(blank), corrected(labels))


@pytest.mark.parametrize(
    "unit_column, missing, expected",
    [(None, None, None), ("donor", "donor", None), ("donor", None, {"donor1", "donor2", "donor3"})],
    ids=["undeclared", "incomplete", "declared"],
)
def test_only_a_valid_declaration_gives_unit_level_trajectories(tmp_path, monkeypatch, unit_column, missing, expected):
    """Permutations stay restricted by lane; lanes never become replicates of a trajectory test."""
    from perturbseq_pipeline.cell_type import context_workflow
    from perturbseq_pipeline.cli import run_pipeline
    from perturbseq_pipeline.organoid import development_workflow

    received = {}

    def capture(name, result):
        def stage(*args, units=None, **kwargs):
            received[name] = units
            return result

        return stage

    _stub_unrelated_work(monkeypatch)
    monkeypatch.setattr(
        context_workflow, "run_context_score_stage", capture("scores", context_workflow.ContextScoreStage())
    )
    monkeypatch.setattr(
        development_workflow, "run_development_stage", capture("trajectory", development_workflow.DevelopmentStage())
    )
    _write_input(tmp_path, THREE_DONORS_SIX_LANES, (), missing)
    cfg = _config(tmp_path, True, unit_column, False, False, {"key_column": "lane_id"})
    cfg.replicate.enabled = False
    cfg.context_scores.enabled = cfg.trajectory.enabled = True
    run_pipeline(cfg)

    assert received["scores"].column == "lane_id"
    units = received["trajectory"]
    assert (None if units is None else set(units)) == expected


def test_unit_ids_are_required_only_for_analysed_cells():
    import anndata as ad

    from perturbseq_pipeline.cell_type import resolve_experimental_units, resolve_replicate_units
    from perturbseq_pipeline.perturbation import CLASS_NTC, CLASS_TARGETING, OBS_CLASS

    obs = pd.DataFrame(
        {
            "experimental_unit": ["d1", "d2", None],
            "lane_id": ["L1", "L2", "L2"],
            OBS_CLASS: [CLASS_TARGETING, CLASS_NTC, "unassigned"],
        },
        index=list("abc"),
    )
    adata = ad.AnnData(np.zeros((3, 1), dtype="float32"), obs=obs)
    cfg = Config.from_dict({"replicate": {"unit_column": "experimental_unit"}})

    resolve_experimental_units(adata, cfg, fallback_columns=("lane_id",))  # must not replace the user's column
    units = resolve_replicate_units(adata, cfg)
    assert (units.column, units.units.dropna().tolist()) == ("experimental_unit", ["d1", "d2"])

    adata.obs["experimental_unit"] = ["d1", " ", "d3"]  # now a control cell has a blank id
    assert "missing for 1 " in resolve_replicate_units(adata, cfg).refusal
