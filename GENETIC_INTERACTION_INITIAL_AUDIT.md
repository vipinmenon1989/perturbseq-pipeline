# Phase I — Initial audit of the existing pipeline

**Scope.** What already exists in `perturbseq-pipeline`, what it does and does
not estimate, and what a pairwise genetic-interaction (GI) stage must add. No
source file is modified by this document.

| Item | Value |
|---|---|
| Repository | `/local/projects-t3/lilab/vmenon/PertTF-Virtual-Challeng-Weilab/perturbseq-pipeline` |
| Remote | https://github.com/vipinmenon1989/perturbseq-pipeline |
| Base commit | `195fb8d7e6478dc9e79f0a9737951b0289113a2a` — *Merge pull request #16 from yangqi-su/feat/kd-non-carrier-baseline* (2026-10-19) |
| Base branch | `main` |
| Feature branch | `feature/pairwise-genetic-interactions` |
| Working tree | isolated `git worktree` at `…/perturbseq-pipeline-gi` |
| Audit date | 2026-12-22 |

### Preservation of existing work

The primary checkout carries three uncommitted, untracked files
(`config/Hanrui_fang_iteration_6.yaml`,
`config/Hanrui_fang_iteration_6_stage1_basic_qc.yaml`,
`dual_guide_full_changes.patch`). **Nothing was stashed, reset or discarded.**
All development happens in a separate `git worktree`
(`…/perturbseq-pipeline-gi`, branch `feature/pairwise-genetic-interactions`),
so the primary checkout and the five pre-existing worktrees
(`-iteration5`, `-iteration6`, `-organoid`, `-prbuild`, `-pristine`) are
untouched.

### Execution environment

The package is **not** installed into the default interpreter. The working
environment is the conda env `perturbseq-pipeline`:

```
/local/projects-t3/lilab/vmenon/anaconda3/envs/perturbseq-pipeline/bin/python
```

and in the worktree the sources are put ahead of the editable install with
`PYTHONPATH=<worktree>/src`. There is **no `.github/workflows` directory and no
CI configuration of any kind** in this repository; "existing CI/CD workflows"
amount to running `pytest tests/` by hand. This is recorded as gap **G-9**.

---

## 1 · Functionality inventory

### 1.1 Guide assignment — three modes, one downstream contract

| Mode (`guides.assignment_mode`) | Module | Primary label | Multi-target representation |
|---|---|---|---|
| `single_guide` (default) | `guides.py` | dominant guide's target | **none** — one target per cell |
| `dual_guide_pair` (alias `pair`) | `dual_guides.py` | the *pair* | slot columns `guide_A_target` / `guide_C_target`; `obs['pair_assignment']` |
| `high_moi` | `high_moi.py` | highest-UMI targeting guide | `obsm['perturbation_membership']` (cells × targets, CSR int8) |

All three write the same `obs['target_gene']`, `obs['guide_id']`,
`obs['perturbation_class']` contract, so every downstream stage runs unchanged.

### 1.2 Membership data structures (verified by reading `high_moi.py`)

* `obsm['perturbation_membership']` — cells × targets, `scipy.sparse.csr_matrix`,
  `int8`, 1 = the cell carries ≥ 1 guide of that target. Non-targeting guides
  collapse into **one** final column named `guides.ntc_label`.
* `obsm['guide_membership']` — cells × guides, CSR int8.
* `uns['membership_targets']` / `['membership_guides']` / `['membership_ntc_guides']`
  / `['membership_guide_targets']` — column names and the guide→target map.
* `obs['n_guides_assigned']`, `obs['n_targets_assigned']`, `obs['n_guides_called']`,
  `obs['is_ntc_only']`.
* `MembershipIndex` (`high_moi.py:475`) wraps these: `.targets`, `.indices(t)`,
  `.mask(t)`, `.other_mask(t)` (= `targeting_mask & ~mask(t)`), `.indicator(targets)`
  (targets × cells CSR), `.counts`, `.pseudo_targets` (each NTC **guide** as a
  negative-control pseudo-target, prefix `NTC:`), `.counts_by(...)`.
  `membership_index(expr, cfg)` returns `None` outside `high_moi` mode.

These are **directly reusable**: the GI stage needs exactly a cells × targets
indicator and a control definition, both of which this class already provides.

### 1.3 Joint membership regression (`regression.py`, 431 lines)

The closest existing relative of the proposed work. Per gene:

```
lognorm_g ~ 1 + membership(all targets) + n_guides + log(total_counts) + lane
```

* ridge penalty `regression.ridge_alpha` on the **membership block only**;
  intercept and covariates unpenalised;
* one dense (p × p) Cholesky factor per design, reused across
  `scaling.effect_gene_chunk` gene chunks — the cost is `XᵀY`, never a dense
  cells × genes matrix;
* variance uses the correct ridge sandwich
  `Var(β) = s²(A⁻¹ − αA⁻¹A⁻¹)` restricted to the reported rows, and an
  **effective** residual df `n − tr(H)`;
* inference by **global-null** permutation: membership rows (and `n_guides`)
  are shuffled across cells within `batch_key`. Used for (a) per-target
  genomic-control deflation `λ = max(1, median(null t²)/median(t²|H₀))`, and
  (b) an empirical FDR of the call set;
* BH over all (target, gene) pairs by default (`fdr_scope: global`).

**What it estimates:** the *average main effect* of carrying target *t*,
adjusted for every other target co-carried in the same cells and for guide
burden, depth and lane.

**What it does not estimate:** anything about the *joint* response of two
targets. The design has one column per target and no product column, so a
cell carrying A and B contributes `β_A + β_B` by construction. **Non-additivity
is structurally invisible to this model** — it is absorbed into the residual.
This is gap **G-1**, the central gap this PR fills.

### 1.4 Other statistical stages (all target-wise, none pairwise)

| Stage | Module | Estimand | Pairwise? |
|---|---|---|---|
| Perturbation strength | `perturbation.py` | own-gene knockdown, perturbed vs `ntc`/`other` | no |
| Cluster enrichment | `enrichment.py` | target × cluster Fisher / CMH (stratifiable by lane) | no |
| Co-functional modules / programs | `modules.py` | perturbation × gene log2FC matrix, bi-clustered | no |
| PS score | `ps_score.py` | per-cell perturbation score (PS_python) | no |
| lochNESS | `lochness.py` | per-cell neighbourhood enrichment | no |
| Energy distance / MMD | `distance.py` | target-vs-control phenotype magnitude | no |
| Meta table | `meta.py` | joins the above per target | no |
| Knockdown filter | `knockdown_filter.py` | per-cell KD efficiency mask | no |

Reusable pieces: `perturbation.benjamini_hochberg` (NaN-preserving BH),
`cluster.LOGNORM_LAYER`, `modules.select_genes` (adaptive downstream-gene
selection), `enrichment._cmh_test` (stratified 2×2), the `scaling` chunking
policy, `plots.FigureRegistry` sections, `run_manifest.ModuleStatusTracker`,
`cli._write_table` / `_write_indexed_matrix` / `_table_for_report`.

### 1.5 Orchestration, reporting, configuration

* `cli.run_pipeline` runs the stages in a fixed order; each optional stage is
  guarded by `cfg.<section>.enabled` and reports through
  `ModuleStatusTracker.start/mark` with `STATUS_COMPLETED | SKIPPED | DISABLED | FAILED`.
  Stage keys and report labels live in `run_manifest.STAGES`;
  `run_manifest.OPTIONAL_MODULES` lists the sections with an `enabled` switch.
* Entry point: `perturbseq-pipeline run -c config.yaml` (`cli.main`).
* Config: frozen-schema dataclasses in `config.py` (1,900 lines).
  `Config.from_dict` **rejects unknown keys**; `Config.validate()` holds every
  cross-field rule. A new section therefore needs a dataclass, a field on
  `Config`, and validation.
* Reports: `report.build_report` (Jinja2, `templates/report.html`) and
  `report_markdown.write_markdown_report`. Figures are registered into named
  sections (`plots.SECTION_*`) and pulled out with `registry.by_section(...)`.

### 1.6 Tests

26 test modules, 8,652 lines, no CI. Relevant anchors:

* `tests/test_low_moi_golden.py` + `tests/golden/low_moi_golden.json` — the
  golden reference for `single_guide`; must stay byte-identical.
* `tests/test_high_moi_assignment.py`, `test_high_moi_membership_stats.py`,
  `test_high_moi_cell_scores.py`, `test_high_moi_regression.py`.
* `tests/test_dual_guide_assignment.py`, `test_pair_mode_pipeline.py`.
* `tests/make_synthetic.py` — synthetic generator with known ground truth
  (`KDGENE*` really knocked down, `NULLGENE*` not). Reusable as the scaffold for
  synthetic GI data.

The baseline result is recorded in §6.

---

## 2 · Required distinctions (and how the current code treats each)

The brief asks for six cases to be distinguished explicitly. They are **not**
equivalent and the existing code conflates some of them.

| # | Case | Current representation | Is it a genetic interaction? |
|---|---|---|---|
| 1 | **Several guides, same gene** | `high_moi`: the target column is 1 if *any* of its guides is called — the several guides collapse. `dual_guide_pair`: `pair_targeting` (a designed same-target construct). | **No.** One gene is perturbed. Treating an A-guide-1 × A-guide-2 "pair" as an interaction is a category error; the GI module must refuse `A == B`. |
| 2 | **Several guides, different genes** | `high_moi`: ≥ 2 target columns set. `dual_guide_pair`: `dual_target_ambiguous` — **the cell is classed `ambiguous` and given no `target_gene`** (`dual_guides.py:539-548`). | **Potentially** — this is the raw material, but only if the combination is intended/represented well enough to be identified. |
| 3 | **Designed combinatorial perturbation** | `dual_guides.py` recognises a designed two-target construct (`construct_type = dual_target_construct`, `pair_resolution_detail = designed_two_target_construct`) and keeps the label in `obs['pair_assignment']` as `"A|B"` — **then excludes the cell from every downstream statistic.** | **Yes** — and the pipeline currently throws this signal away. Gap **G-2**. |
| 4 | **Random high-MOI co-perturbation** | `obsm['perturbation_membership']`, several targets per cell by chance. | **Only conditionally.** A and B co-occur at random, so a pair effect is estimable *if* enough cells happen to carry both and the pair is not collinear with anything else. |
| 5 | **Individual perturbation effect** | `regression.py` (adjusted) and `perturbation.py`/`modules.py` (unadjusted pseudobulk). | n/a — this is the baseline that must be **held fixed**, not re-estimated. |
| 6 | **Genuine interaction effect** | **nothing** | The new estimand. |

> **Explicitly recorded:** the existence of a `dual_guide_pair` assignment does
> **not** imply that two different genes were perturbed. In this codebase the
> overwhelmingly common dual-guide construct is *two guides against the same
> gene* (`pair_targeting`) or *target + NTC* (`pair_targeting_plus_ntc`); the
> two-different-genes case is a distinct, separately labelled status. The GI
> module must read the per-slot targets, never the pair label alone.

---

## 3 · Identified gaps

| ID | Gap | Affected area |
|---|---|---|
| **G-1** | No interaction term anywhere. The high-MOI design is strictly additive in the targets. | `regression.py` |
| **G-2** | Designed two-target cells are detected, labelled, and then discarded (`dual_target_ambiguous`). | `dual_guides.py` → downstream |
| **G-3** | No cells × targets membership for the non-`high_moi` modes, so there is no mode-independent way to ask "which targets does this cell carry". | `guides.py`, `dual_guides.py` |
| **G-4** | No feasibility/refusal framework. Every stage either tests a target or silently skips it; nothing distinguishes *not identifiable* from *not enough cells* from *not supported*. | all stages |
| **G-5** | The only null available is the **global** null (all targets null). It is invalid for an interaction test conditional on non-zero main effects. | `regression.py` |
| **G-6** | No replicate-level inference anywhere on `main`. `enrichment.stratify_by` (CMH) and `regression.batch_key` (lane dummy + permutation stratum) are the *only* replicate-adjacent machinery; `pair_guide_report.py:1222` states outright that lanes are **not** treated as biological replicates. | repository-wide |
| **G-7** | No standard-error/CI/precision reporting for effect sizes — only p/FDR. | `regression.py`, `modules.py` |
| **G-8** | No validated adapter for externally supplied binary perturbation assignments (the common public-data case). `input.guide_table` expects UMI counts; `io.RAW_GUIDE_LABEL` carries a **single** label per cell. | `io.py` |
| **G-9** | No CI configuration at all. | repository |

---

## 4 · Reuse decision

| Component | Decision |
|---|---|
| `high_moi.MembershipIndex`, membership `obsm`/`uns` contract | **Reuse unchanged.** |
| `regression._Design` factorisation pattern (Cholesky once, `XᵀY` per gene chunk) | **Reuse the pattern**, re-implemented for a per-pair design with an interaction column (the existing class hard-codes "membership block + covariates" and penalises the whole membership block). |
| `perturbation.benjamini_hochberg` | **Reuse unchanged.** |
| `modules.select_genes` | **Reuse unchanged** for `genes: modules`. |
| `cluster.LOGNORM_LAYER` | **Reuse unchanged** (response scale). |
| `scaling.effect_gene_chunk`, `report_preview_rows` | **Reuse unchanged.** |
| `plots.FigureRegistry` + a new `SECTION_GI` | **Extend** (additive). |
| `run_manifest.STAGES`, `OPTIONAL_MODULES`, `ModuleStatusTracker` | **Extend** (additive). |
| `cli._write_table`, `_write_indexed_matrix`, `_table_for_report` | **Reuse unchanged.** |
| Global-null membership permutation (`_within_group_permutation`) | **Do not reuse for interaction p-values** — see §5, R-3. |
| `enrichment._cmh_test`, organoid / cell-type code | **Do not touch.** |

---

## 5 · Proposed implementation

New module `src/perturbseq_pipeline/genetic_interactions.py`, stage key
`genetic_interactions`, config section of the same name, `enabled: false`.

**Unified membership layer.** A mode-independent builder returns a cells ×
targets indicator plus a reference (neither-target) mask:
`obsm[membership key]` when present, else the dual-guide slot targets, else the
single `obs['target_gene']` (which yields no co-occurring pairs and therefore
an honest refusal of every pair).

**Mode A — designed combinatorial.** Per candidate pair, over cells restricted
to the four design groups, one linear model per gene

```
Y_cg = β0 + β_A·1[A] + β_B·1[B] + β_AB·1[A]·1[B] + covariates + ε
```

so `β_AB = (Y_AB − Y_A) − (Y_B − Y_ref)`, exactly the required contrast.

**Mode B — random high-MOI.** The **same** estimator on the existing joint
membership design, extended with one product column `m_A ⊙ m_B`; every other
target keeps its main effect and its ridge penalty, the focal pair's three
columns are left unpenalised so the reported coefficient is not shrunk.
Hierarchy is structural: the product column is only ever added together with
both main effects.

**Inference (both modes).** Cluster-robust (HC/CR) sandwich SE for effect and
CI; p-values calibrated on a **restricted** resampling null that holds the
main effects fixed — fit the reduced model (no interaction), then
`Y* = Ŷ₀ + r ⊙ v` with Rademacher `v` drawn **per replicate cluster** (wild
cluster bootstrap), refit the full model, collect the null `t_AB`. Because
`X` is unchanged across resamples, the factorisation is computed once and each
resample costs one `XᵀY*`.

**Feasibility first.** Every candidate pair is classified before any expression
is touched: `TESTABLE`, `INSUFFICIENT_COVERAGE`, `NOT_IDENTIFIABLE`,
`CONFOUNDED`, `EXPLORATORY_ONLY`, `NO_VALID_REFERENCE`, `NOT_SUPPORTED`.
Candidate selection is **outcome-independent** (coverage, co-occurrence,
conditioning only), so no selective-inference correction is required.

**Outputs.** `tables/interaction_coverage.csv`,
`interaction_effect_matrix.csv`, `interaction_significance.csv`,
`interaction_summary.csv`, `interaction_qc.csv`; a new report section; no
change to any existing table.

---

## 6 · Statistical risks identified up front

| ID | Risk | Mitigation in the plan |
|---|---|---|
| **R-1** | **Scale.** Additivity on `log1p(CP10K)` is *multiplicative* additivity on counts; the brief's illustrative arithmetic (100/80/70 → expected 50) is additivity on a **linear** scale. The two give different answers and neither is "the" null. | The response scale is a documented config option (`response_scale: lognorm` default, `normalized` for linear-scale additivity); every output table carries the scale; the report states the null explicitly. |
| **R-2** | **Penalised coefficients have no valid OLS p-value.** | The focal pair's columns are unpenalised; p-values come from resampling, not from the OLS t-distribution; the ridge block is nuisance only. |
| **R-3** | **The existing global-null permutation is invalid here.** Shuffling membership rows destroys the main effects, so a pair with large main effects and zero interaction would be compared against a null in which A and B do nothing — anti-conservative. | A restricted null that preserves `β_A`, `β_B` and all other main effects (reduced-model wild bootstrap). Empirically calibrated on synthetic additive data and on negative-control pseudo-pairs. |
| **R-4** | **Guide burden ≈ membership row sum.** `n_guides` is nearly collinear with the targets, and the interaction column (two targets present) is *by construction* associated with a higher guide count. Adjusting for it may remove real signal; not adjusting may import a burden artefact. Including it changes the estimand. | Reported as a **sensitivity analysis**, not a silent default: every testable pair is estimated with and without the burden covariate, and `interaction_qc.csv` carries `corr(m_A⊙m_B, n_guides)` and the estimate shift. |
| **R-5** | **Structural non-identifiability hidden by ridge.** If A and B always co-occur, `β_A`, `β_B`, `β_AB` are not separable, and a ridge penalty will still return finite numbers. | Collinearity and rank diagnostics run **before** fitting; such pairs are `NOT_IDENTIFIABLE` and are **not** fitted. A refused pair is never written as a zero effect. |
| **R-6** | **Missing ≠ additive.** | Refused pairs appear only in `interaction_coverage.csv` with a reason; they are absent from the effect matrix (NA, not 0). Non-significance is never reported as evidence of additivity unless an explicit equivalence margin is configured. |
| **R-7** | **Multiplicity.** A pair declared "interacting" because 1 of 2,000 downstream genes passes an uncorrected p. | BH over the whole (pair × gene) family by default; pair-level significance is a separate, resampling-calibrated omnibus statistic, reported in its own column. |
| **R-8** | **No biological replicates** in most Perturb-seq screens (lanes are not replicates in this repository — `pair_guide_report.py:1222`). | Inference level is explicit per row (`cell` vs `replicate`); without replicates the stage reports `EXPLORATORY_ONLY` / within-screen inference and says so in the report. |
| **R-9** | **Interpretation.** Negative ≠ synergy, positive ≠ antagonism; statistical interaction ≠ physical interaction. | The summary table reports a *pattern* label derived from the main effects and the sign/magnitude of the departure (additive / negative-departure / positive-departure / buffering / enhancement / sign-change candidate), with the limitation text attached. |
| **R-10** | **Scalability.** All-by-all pairs is quadratic in targets and the effect matrix is pairs × genes. | Candidate selection is capped and coverage-driven; the effect matrix is written streamed, long-format significance only for tested pairs. |

---

## 7 · Baseline test results (before any change)

See `GENETIC_INTERACTION_FINAL_REPORT.md` for the post-change run; the
pre-change baseline is recorded here.

```
cd <worktree> && PYTHONPATH=$PWD/src \
  /local/projects-t3/lilab/vmenon/anaconda3/envs/perturbseq-pipeline/bin/python \
  -m pytest tests -q -p no:cacheprovider
```

```
1 failed, 353 passed, 287 warnings in 1178.47s (0:19:38)
FAILED tests/test_low_moi_golden.py::test_golden_file_is_current
```

**The one failure is pre-existing and environmental, not a code defect.** The
committed golden file records

```
python 3.12.3 · anndata 0.13.4 · scanpy 1.12.4 · numpy 2.5.3 · pandas 3.0.6
```

and this environment is

```
python 3.11.15 · anndata 0.12.19 · scanpy 1.11.5 · numpy 2.4.6 · pandas 2.3.3
```

Twelve digests differ (clustering-dependent tables, `obs`, the structure listing
and the Markdown report). The golden file was **not** regenerated: that would
hide exactly the kind of change it exists to catch. Instead the digests were
regenerated from the base commit *in this environment* and kept
(`golden_main_digests.json`), so the branch can be compared against the true
baseline rather than against a file written on a different stack. That
comparison is the backward-compatibility evidence reported in
`GENETIC_INTERACTION_FINAL_REPORT.md`.
