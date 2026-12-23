# Add statistically rigorous pairwise genetic interaction analysis for designed combinatorial and high-MOI Perturb-seq screens

Branch `feature/pairwise-genetic-interactions` → `main`. **Draft.**

---

## 1. Scientific motivation

Every statistical stage in this pipeline estimates what **one** perturbation
does: perturbation strength, cluster enrichment, co-functional modules, PS
score, lochNESS, energy distance, and the joint membership regression. None of
them can see what happens when two perturbations meet in the same cell.

That is the question a combinatorial screen is run to answer. Two genes in a
pathway may be redundant, so losing either alone does little and losing both is
severe. One may buffer the other. One may be epistatic to the other. Each is a
*departure from additivity*: the joint response is not what the two individual
responses predict. Without it, a multiplexed screen can only ever report
adjusted single-gene effects, and a designed A/B library is analysed as if the
double-perturbation cells were a nuisance.

## 2. What already exists, and the specific gap

`regression.py` fits all targets jointly, one linear model per gene, with a
ridge penalty on the membership block, so each effect is adjusted for the
targets co-carried in the same cells. Its design has **one column per target and
no product column**. A cell carrying A and B therefore contributes `β_A + β_B`
by construction, and non-additivity has nowhere to go except the residual.

Separately, `dual_guides.py` already *recognises* a designed two-gene construct
(`construct_type = dual_target_construct`) and keeps its label in
`obs['pair_assignment']` — and then classes the cell `dual_target_ambiguous`,
which removes it from every downstream statistic. The signal is detected and
discarded.

Full inventory, gap list and reuse decisions: `GENETIC_INTERACTION_INITIAL_AUDIT.md`.

## 3. Statistical formulation

For a pair `(A, B)` and a downstream gene `g`:

```
I_AB(g) = [ Y_AB(g) − Y_A(g) ] − [ Y_B(g) − Y_ref(g) ]
        =   Y_AB(g) − Y_A(g) − Y_B(g) + Y_ref(g)
```

estimated as `β_AB` in

```
Y_cg = β0 + β_A·1[A in c] + β_B·1[B in c] + β_AB·1[A in c]·1[B in c] + covariates + e
```

Model hierarchy is structural: the product column is built from the two
membership vectors and is never present without them.

**Response scale.** Default `lognorm` (`log1p` of normalised counts), where
additivity is multiplicative in fold change; `normalized` gives additivity of
expression differences. These are different null hypotheses, the choice is a
config option, and it is recorded in every output row and on every figure axis.

**Inference.** The global-null membership permutation of `regression.py` is
**not** reused: it removes every perturbation effect, so a pair with strong
individual effects and no interaction would be judged against a null in which
neither gene does anything. Instead the reduced model (no product term) is
fitted and its leverage-corrected residuals are re-weighted with mean-zero
Gaussian multipliers per resampling block, which preserves every main effect and
nulls only the interaction. That null calibrates the statistic (genomic control,
`gc_lambda`); standard errors are HC3-robust, optionally clustered. BH runs over
all (pair, gene) hypotheses by default; pair-level evidence is a separate
resampling omnibus with its own BH column.

Where a replicate key is given and all four groups are populated in enough
replicates, the model is fitted inside each replicate and combined with a
one-sample t test (`inference_level: replicate`). Otherwise inference is
explicitly within-screen.

## 4. Supported designs

| `method` | Design | Groups |
|---|---|---|
| `designed` | combinatorial library with four experimental conditions | cells restricted to neither / A / B / A+B; a third target means another condition |
| `high_moi` | random co-occurrence | membership states; "A only" = carries A, not B. The membership design gains an unpenalised product column; targets that co-occur with the pair are ridge-penalised nuisance; the rest enter a burden count |
| `auto` | resolved from the assignment mode and the observed targets per cell, and **raises** rather than guess |

## 5. New configuration

A new `genetic_interactions` section, `enabled: false`. Full list with the basis
for each default: `docs/genetic_interactions.md` §8.

Also new: `guides.assignment_mode: precomputed_membership` — an input adapter
for published per-cell calls. It writes the same membership contract the
high-MOI mode writes, re-thresholds nothing, and leaves the UMI-derived `obs`
columns `NaN` rather than inventing values.

## 6. Integration

* New stage key `genetic_interactions`, stage 5c, between the membership
  regression and cluster enrichment.
* Runs through the ordinary entry point: `perturbseq-pipeline run -c config.yaml`.
  There is no separate script.
* Wired into the module status table, the run manifest, config validation, the
  figure registry and both reports.
* Independent of PS score, lochNESS, energy distance, MMD, organoid and network
  stages; none of their results is replaced or adjusted.
* Five tables, a report section in HTML and Markdown, six figures.

## 7. Feasibility and refusal

Every candidate pair is classified **from the design alone, before any
expression value is read**: `TESTABLE`, `EXPLORATORY_ONLY`,
`INSUFFICIENT_COVERAGE`, `NOT_IDENTIFIABLE`, `CONFOUNDED`, `NO_VALID_REFERENCE`,
`NOT_SUPPORTED`, each with a reason.

* A refused pair is **absent** from the effect matrix, never written as zero.
* A ridge penalty is never used to make a non-identifiable pair finite.
* A non-significant interaction is never reported as additivity; confidence
  intervals and a minimum detectable effect are reported instead.
* Candidate selection uses coverage and conditioning only — never the expression
  outcome — so no selective-inference correction is required.

## 8. Validation datasets

Downloaded, checksummed and converted by `scripts/public_datasets/`; data are
not redistributed. Protocol fixed before analysis:
`GENETIC_INTERACTION_VALIDATION_PROTOCOL.md`.

| Dataset | Accession | Role |
|---|---|---|
| Norman et al. 2019, CRISPRa, K562 | GSE133344 | development + biological validation: 91,168 cells, 105 single-gene conditions, 131 two-gene combinations, 9,702 double-control cells |
| Yao et al. 2024, CRISPRi, K562 | GSE221321 (GSM6858449, GSM6858450) | individual-effect benchmark and a coverage case study; 2 biological replicates |
| Wessels et al. 2023, Cas13d, THP-1 | GSE213957 | **frozen** independent external validation: different modality and cell type |

## 9. Synthetic validation

18 scenarios × 12 seeds, ground truth known for every (pair, gene)
(`scripts/validation/synthetic_validation.py`):

| Criterion | Result |
|---|---|
| bias on planted genes | \|bias\| ≤ 0.006 |
| bias on null genes | \|bias\| ≤ 0.003 |
| RMSE | 0.026 – 0.099 |
| correlation with truth | 0.91 – 0.99 (effect 0.6) |
| sign concordance | 1.000 |
| type I error (nominal 0.05) | 0.029 – 0.050 |
| empirical FDR at BH 0.05 | 0.000 – 0.052 |
| 95 % CI coverage | 0.947 – 0.960 |
| power at effect 0.6 | 1.00 from 40 cells per group; 0.77 at effect 0.2 |
| refusal scenarios | exact status match; **no** refused pair ever in the effect matrix |

Three calibration defects were found by this grid and fixed before freezing
(Gaussian multipliers, control pseudo-targets excluded from the high-MOI
nuisance set, guide burden dropped above a VIF of 10). Each has a regression
test; details in `GENETIC_INTERACTION_INDEPENDENT_AUDIT.md` §1.

## 10. Real-data results

**Norman 2019** — all 131 designed pairs fitted (`EXPLORATORY_ONLY`: the 8
gemgroups are lanes, not replicates). The model agrees with the raw four-group
contrast at r = 0.976 (0.991 on called genes). The strongest pairs are
CEBPE+SET, CEBPE+KLF1, CEBPA+CEBPE, CEBPE+RUNX1T1 — the myeloid/erythroid
transcription-factor combinations the screen was built around. **Scope: all 131
are `CONSTRUCT_LEVEL`** — each double appears as exactly one construct, in one
gene order, so a construct-specific offset is algebraically indistinguishable
from the interaction. These are statements about reagents, not
construct-independent statements about the gene pairs.

**Wessels 2023** (frozen settings) — 142 of 158 pairs fitted, 16 refused for
coverage; 100 pairs carry at least one call and 42 none. The strongest are
within-complex pairs: MED16+MED24, MED22+MED24, MED19+MED24, MED14+MED22
(Mediator) and SUPT5H+SUPT6H, SUPT16H+SUPT5H (elongation/FACT) — exactly where
redundancy makes non-additivity expected. **Scope: 126 `CONSTRUCT_REPLICATED`,
16 `CONSTRUCT_LEVEL`** — but every one of the 126 is a *position swap* of the
same array, which is cross-position concordance, not independent guide-sequence
replication. No independent guide-sequence replication is established in any of
the three datasets; the deposited feature reference here carries capture
barcodes, not spacers.

**Yao 2024 guide-pooled** — of 59,839 co-occurring target pairs the most frequent
is seen in **8** cells; all 200 candidates are `INSUFFICIENT_COVERAGE` and zero
pairs are fitted. The stage returns a reason, not a number. The existing
membership regression runs unchanged on both samples and recovers on-target
knockdown (95.1 % / 95.9 % of own-gene effects negative, median log2FC
−0.152 / −0.146), agreeing at r = 0.82–0.87 on the effects each screen calls.
That is reported as a benchmark of the individual-effect machinery and
explicitly **not** as evidence that interactions are recoverable there; at
whole-transcriptome scale that screen's own permutation check gives an empirical
FDR of 0.95, which is itself worth raising with the owners of `regression.py`.

**Robustness** (both designed screens): sign agreement between the log and
linear scales is 0.998 / 1.000 on called genes (magnitudes are not comparable);
split-half agreement across lanes is 0.89 / 0.96 (median per pair, called genes)
and 0.59 / 0.21 pooled over every (pair, gene), where most cells carry no signal.
Both numbers are reported.

## 11. Backward compatibility

The stage is off by default. Output digests were regenerated from the base
commit `195fb8d` and from this branch **in the same environment** and compared:
every data table, every `obs` column and the output file structure are
identical. Two lines of the Markdown report differ — the new stage's row in the
module-status table and its name in the disabled-modules list — which is what
every other optional stage does.

Note: `tests/test_low_moi_golden.py::test_golden_file_is_current` **already
fails on `main`** in this environment, because the committed golden file was
generated with Python 3.12 / pandas 3.0 / anndata 0.13 / scanpy 1.12 and the
environment here is 3.11 / 2.3 / 0.12 / 1.11. It was deliberately **not**
regenerated: doing so would hide exactly the kind of change the file exists to
catch. It should be regenerated by whoever owns the reference environment.

Independently re-verified from detached worktrees at both commits, with both
digest sets regenerated rather than reused:

| | Baseline `195fb8d` | This branch |
|---|---|---|
| Tests | 1 failed, **353 passed** | 1 failed, **409 passed** |
| Newly failing | — | **none** |
| Pre-existing digest mismatches, failing at both | **12** | 12 |
| Mismatches introduced | — | **1** (`dual_guide_pair/report_md`) |
| Existing **data-table** digests changed | — | **0** |

The twelve pre-existing mismatches were confirmed at the baseline with no
branch code present. The golden JSON is byte-identical across the branch
(SHA-256 `12c29af2aec1c994…`) and `tests/test_low_moi_golden.py` is unchanged:
no golden reference was regenerated, and no unrelated pre-existing golden issue
was fixed here.

## 12. Tests

```
1 failed, 419 passed in 1407 s
```

420 collected tests, **66 new** against `main` (354 collected there). 64 of them
are the stage's own: `tests/test_genetic_interactions.py` and
`tests/test_genetic_interactions_reproducibility.py`, the latter running the
stage in separate interpreters to pin cross-process reproducibility.

The single failure, `test_golden_file_is_current`, is pre-existing on `main` —
see §11. No test was weakened, skipped or rewritten to obtain a pass, and no
golden output was regenerated to conceal a change.

20 required behaviours are covered, including: the contrast equals the
four-group difference; the worked numeric example on the linear scale; A+B and
B+A identical; several guides of one gene refused as the same target; negative
controls; refusal of under-covered and structurally non-identifiable pairs;
random high-MOI co-perturbation; strong main effects producing no interaction;
exact BH families; calibration under a realistic null; replicate-aware
inference; determinism; sparse and dense agreement; gene chunking; missing
metadata; orchestration; report generation; and the disabled stage leaving the
existing outputs unchanged.

## 13. Computational requirements

Cost is linear in cells and in genes; the per-pair design is factorised once and
reused across resamples, and gene chunks follow the existing
`scaling.effect_gene_chunk` policy, so no dense cells × genes matrix is built.
Measured on the real runs (from each run's `interaction_qc.csv`):

| Run | Cells | Pairs fitted | Genes | Stage seconds | Peak RSS |
|---|---|---|---|---|---|
| Norman 2019 | 91,147 | 131 | 1,248 | 440.1 | 23,743.5 MB |
| Wessels 2023 | 30,707 | 142 | 857 | 115.6 | 5,851.2 MB |
| Yao guide-pooled | 23,970 | 0 | 970 | 27.9 | 7,892.9 MB |
| Yao conventional | 64,923 | 0 | 1,047 | 136.1 | 19,475.1 MB |

Both columns are the `runtime_seconds` and `peak_memory_mb` rows of each run's
`interaction_qc.csv`, measured on a shared 16-core allocation. Peak RSS is the
whole pipeline process, not the stage alone. Wall-clock varies between identical
runs on a shared node (Norman: 502.0 s and 440.1 s), so treat these as orders of
magnitude.

**Reproducibility, end to end.** Re-running both designed screens from scratch
in a separate job reproduces `interaction_coverage.csv`,
`interaction_effect_matrix.csv`, `interaction_significance.csv` and
`interaction_summary.csv` **byte-identically** on both datasets. Only
`interaction_qc.csv` differs, in its two timing rows.

## 14. Known limitations

* Pairwise only; three-way and higher terms are out of scope.
* The null is additivity on one chosen scale.
* Without biological replicates, inference is within-screen — which is the case
  for two of the three validation datasets.
* The high-MOI *interaction* path is validated on synthetic data only: no real
  dataset in this validation had the pairwise coverage to exercise it.
* The negative-control pseudo-pairs are a clean null in a high-MOI library but
  **not** in a designed two-position library, where the control guide marks the
  single-perturbation condition. They are therefore **not null by construction**
  there, and their rejection rate is **not** a false-positive rate. Documented
  as P1-1.
* **Real-data false-positive calibration is unmeasured.** No valid null exists
  in either designed library: Norman fixes slot 2 to `NegCtrl0`, and Wessels'
  double-non-targeting combinations carry 7–28 cells. Calibration against known
  truth exists only on synthetic data (§9) and the two are reported separately.
  No substitute empirical number is offered.
* **A single-construct pair is identified only up to a construct-specific
  offset**, which enters the four-group contrast in the same column as the
  interaction. Every fitted pair carries an `interaction_scope` qualifier;
  Norman is `CONSTRUCT_LEVEL` for 131 of 131. This is a property of the
  available libraries, not of the estimator.
* Knockdown efficiency is not modelled.
* **The pair-level omnibus is decided by the draw rather than the data when a
  design has very few resampling blocks.** With 4 blocks the attainable
  p-values are quantised and the statistic can sit on the 0.05 boundary. The
  stage annotates `pair_test_note` below 10 blocks; read the per-gene results
  on such designs.

## 15. Reproduction

```bash
# 1. data
bash scripts/public_datasets/download_datasets.sh all <ws>
python scripts/public_datasets/convert_norman2019.py   --raw <ws>/raw/norman2019 --out <ws>/processed/norman2019.h5ad   --manifest <ws>/manifests/norman2019_provenance.json
python scripts/public_datasets/convert_wessels2023.py  --raw <ws>/raw/wessels2023 --out <ws>/processed/wessels2023_thp1.h5ad --manifest <ws>/manifests/wessels2023_provenance.json
python scripts/public_datasets/convert_yao2024.py      --raw <ws>/raw/yao2024 --outdir <ws>/processed --manifest-dir <ws>/manifests

# 2. pipeline runs
perturbseq-pipeline run -c config/example_genetic_interactions_designed.yaml
perturbseq-pipeline run -c config/example_genetic_interactions_high_moi.yaml

# 3. validation
python scripts/validation/synthetic_validation.py --outdir <ws>/results/synthetic --seeds 12
python scripts/validation/designed_robustness.py  --run <ws>/results/norman2019 --config <cfg> --outdir <ws>/results/norman2019_robustness
python scripts/validation/yao_individual_effect_benchmark.py ...
python scripts/validation/make_validation_figures.py --workspace <ws>
python scripts/validation/make_presentation.py --figures <ws>/figures --workspace <ws> --outdir <ws>/presentation

# 4. tests
PYTHONPATH=src python -m pytest tests -q
```

## 16. Deliberately excluded from this PR

Three-way and higher-order interactions; an interaction network; pathway
enrichment on interaction signatures; a modified PS score; any change to the
cell-type-specific or organoid methodology; transformers, pertTF changes,
agentic AI or predictive modelling. The output schema is long-format and keyed
on (pair, gene) so a later PR can consume it.

---

🤖 Generated with [Claude Code](https://claude.com/claude-code)
