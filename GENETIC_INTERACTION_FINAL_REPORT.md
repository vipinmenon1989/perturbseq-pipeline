# Final report — pairwise genetic interaction analysis

| | |
|---|---|
| Branch | `feature/pairwise-genetic-interactions` |
| Base commit | `195fb8d7e6478dc9e79f0a9737951b0289113a2a` (`main`) |
| Frozen for external validation | `7eccc7c65aaa66a999c1589f2c5cc24c21fd5bee` |
| Head commit | ``66753430b376702f8cc76ec16b17b2ec55285462`` |
| Working tree | isolated `git worktree` at `…/perturbseq-pipeline-gi`; the primary checkout and its three uncommitted files were never touched |
| Validation workspace | `/local/projects-t3/lilab/vmenon/PertTF-Virtual-Challeng-Weilab/GeneticInteractionValidation` |
| Interpreter | conda env `perturbseq-pipeline` (Python 3.11.15, anndata 0.12.19, scanpy 1.11.5, numpy 2.4.6, pandas 2.3.3) |
| Date | 2026-12-22 |

**Verdict: GO WITH MINOR CORRECTIONS.** Reasoning in §8.

---

## 1. What was built

One new optional stage, `genetic_interactions`, disabled by default. For a pair
of targets (A, B) and each downstream gene it estimates the departure of the
joint response from the additive prediction built from the two individual
responses,

```
I_AB(g) = Y_AB(g) − Y_A(g) − Y_B(g) + Y_ref(g)
```

as the product-term coefficient of a model that also carries both main effects,
the covariates and — in a random high-MOI screen — the main effects of the
targets that co-occur with the pair. Two experimental designs (`designed`,
`high_moi`) go through one estimator; `auto` resolves the design or raises
rather than guess.

Two statistical commitments distinguish it from a table of contrasts:

1. **The null keeps the main effects.** The global-null membership permutation
   of `regression.py` is not reused, because it removes every perturbation
   effect and would make any pair with strong individual effects look
   interacting. Instead the reduced model (no product term) is fitted and its
   leverage-corrected residuals are re-weighted with mean-zero Gaussian
   multipliers per resampling block.
2. **It refuses.** Every candidate pair is classified from the design alone,
   before any expression value is read. A refused pair is absent from the effect
   matrix, never written as a zero.

A second, smaller addition was needed to analyse public data honestly:
`guides.assignment_mode: precomputed_membership`, an input adapter that takes a
published per-cell call as given, re-thresholds nothing, and leaves the
UMI-derived columns `NaN` rather than inventing values.

## 2. Deliverables and exact paths

Repository (`…/perturbseq-pipeline-gi`, branch `feature/pairwise-genetic-interactions`):

| Deliverable | Path |
|---|---|
| Interaction module | `src/perturbseq_pipeline/genetic_interactions.py` |
| Input adapter | `src/perturbseq_pipeline/precomputed_membership.py` |
| Configuration | `src/perturbseq_pipeline/config.py` (`GeneticInteractionConfig`, `PrecomputedMembershipConfig`, `ASSIGNMENT_MODES`, validation) |
| Orchestration | `src/perturbseq_pipeline/cli.py` (stage 5c), `run_manifest.py` (stage registry, `status()`) |
| Figures | `src/perturbseq_pipeline/plots.py` (`SECTION_GI`, `plot_genetic_interactions` and five panels) |
| Reports | `report.py` (`interaction_context`), `templates/report.html` (section 3c), `report_markdown.py` |
| Tests | `tests/test_genetic_interactions.py`, `tests/make_synthetic_gi.py` |
| Example configs | `config/example_genetic_interactions_designed.yaml`, `config/example_genetic_interactions_high_moi.yaml`, regenerated `config/default.yaml` |
| Dataset converters | `scripts/public_datasets/{download_datasets.sh,convert_norman2019.py,convert_yao2024.py,convert_wessels2023.py}` |
| Validation scripts | `scripts/validation/{synthetic_validation.py,designed_robustness.py,yao_individual_effect_benchmark.py,make_validation_figures.py,make_presentation.py}` |
| Documentation | `docs/genetic_interactions.md`, README section 11 |
| Demonstration notebook | `notebooks/genetic_interactions_demo.ipynb` |
| Initial audit | `GENETIC_INTERACTION_INITIAL_AUDIT.md` |
| Validation protocol | `GENETIC_INTERACTION_VALIDATION_PROTOCOL.md` |
| Independent audit | `GENETIC_INTERACTION_INDEPENDENT_AUDIT.md` |
| PI question list | `GENETIC_INTERACTION_PI_QA.md` |
| PR description | `PULL_REQUEST.md` |
| This report | `GENETIC_INTERACTION_FINAL_REPORT.md` |

Validation workspace (`…/GeneticInteractionValidation`, outside version control):

| Deliverable | Path |
|---|---|
| Raw downloads + checksums | `raw/{norman2019,yao2024,wessels2023}`, `manifests/*_checksums.tsv` |
| Pipeline-compatible objects | `processed/{norman2019,wessels2023_thp1,yao2024_KD_conventional,yao2024_KD_guide_pooled}.h5ad` |
| Provenance manifests | `manifests/*_provenance.json` |
| Synthetic study | `results/synthetic/{synthetic_summary,synthetic_runs,synthetic_genes,synthetic_coverage,synthetic_scaling,synthetic_timing}.csv` |
| Real runs | `results/{norman2019,wessels2023_thp1,yao2024_guide_pooled,yao2024_conventional}/` (full pipeline outputs, reports and figures) |
| Robustness | `results/{norman2019,wessels2023}_robustness/robustness_summary.json` |
| Yao benchmark | `results/yao2024_benchmark/` |
| Scientific figures | `figures/*.png`, `figures/*.pdf` |
| Presentation | `presentation/Pairwise_Genetic_Interaction_Pipeline_Extension.{pptx,pdf}`, `presentation/layout_check.txt` |
| Job scripts and logs | `jobs/*.sbatch`, `jobs/*.yaml`, `logs/` |

## 3. Test results

```
cd …/perturbseq-pipeline-gi
PYTHONPATH=$PWD/src /local/.../envs/perturbseq-pipeline/bin/python -m pytest tests -q -p no:cacheprovider
```

```
1 failed, 419 passed, 291 warnings in 1406.76s (0:23:26)
FAILED tests/test_low_moi_golden.py::test_golden_file_is_current
```

420 collected tests, of which **66 are new** against `main` (354 collected
there). 64 belong to the stage: `tests/test_genetic_interactions.py` and
`tests/test_genetic_interactions_reproducibility.py`, plus the generator
`tests/make_synthetic_gi.py`. The reproducibility module runs the stage in
separate interpreters, including under four `PYTHONHASHSEED` settings, which is
the only way to exercise the defect P1-6 was about. The single failure is pre-existing; see below. An earlier run also failed
`test_default_yaml_matches_schema`, because `config/default.yaml` is a committed
snapshot of `Config()` and two fields (`se_type`, `max_burden_vif_r2`) were added
after the previous regeneration. The snapshot was regenerated — it is a
generated artefact, not a behavioural reference — and it now passes.

No test was weakened, skipped or rewritten to obtain a pass, and no golden
output was regenerated to conceal a change.

### The one pre-existing failure

`tests/test_low_moi_golden.py::test_golden_file_is_current` **fails on the base
commit as well**, before any change. The committed golden file records Python
3.12.3 / anndata 0.13.4 / scanpy 1.12.4 / numpy 2.5.3 / pandas 3.0.6; this
environment is 3.11.15 / 0.12.19 / 1.11.5 / 2.4.6 / 2.3.3. Twelve digests differ
on `main` itself.

It was **not** regenerated. Regenerating it would have made the suite green by
destroying the only artefact that can detect an unintended change to the legacy
modes. Instead the digests were regenerated from the base commit *in this
environment*, kept, and compared with the branch — see §4.

## 4. Backward compatibility

Digests regenerated from `195fb8d` and from the branch in the same environment,
and compared directly:

| Comparison | Result |
|---|---|
| `single_guide` and `dual_guide_pair`: every table, `obs`, structure listing | **identical** |
| `report_md` | differs |

The report difference is exactly two lines, confirmed by diffing two runs of the
same synthetic lane from both trees:

```
- | Modules disabled | regression, ps_score, lochness, distance, distance_space |
+ | Modules disabled | regression, genetic_interactions, ps_score, lochness, distance, distance_space |
+ | genetic_interactions | Pairwise genetic interactions | False | disabled | genetic_interactions.enabled: false | |
```

That is the new stage appearing in the module-status machinery, which is what
every optional stage does. Everything else differed only in paths, timestamps
and stage timings.

Three behavioural edits were made outside the new module, each guarded or
strictly additive:

1. `io.load_data` accepts `precomputed_membership` instead of demanding a guide
   matrix — reached only in that mode.
2. Three guide-UMI figures (`guide_umi_depth`, `guide_multiplicity`,
   `guide_dominance`) now skip when the column holds no finite value, instead of
   crashing the run. Behaviour with real UMIs is unchanged.
3. `ASSIGNMENT_MODES` became a module constant used by both the validator and
   the shipped-config test, which previously enumerated an incomplete set
   (it omitted `high_moi`).

### Independently verified

An independent reviewer re-ran both suites from scratch in this environment,
from a detached worktree at the base commit and a second at the frozen commit,
and regenerated both digest sets rather than accepting the ones above:

| Check | Baseline `195fb8d` | Frozen `0f999a4` |
|---|---|---|
| Tests | **1 failed, 353 passed** (996 s) | **1 failed, 403 passed** (1082 s) → **419 passed** after the P1 corrections and the P1-6 seed fix (1,407 s) |
| Failing test | `test_low_moi_golden.py::test_golden_file_is_current` | the same one |
| Newly failing tests | — | **none** |

| Digest comparison | Count |
|---|---|
| Pre-existing mismatches, failing at **both** commits | **12** |
| Mismatches fixed by the branch | 0 |
| Mismatches **introduced** by the branch | **1** — `dual_guide_pair/report_md` |
| Existing **data-table** digests changed | **0** |

The twelve pre-existing mismatches were confirmed at the baseline with no
branch code present, which is what makes the "stale on `main`" claim in §3 a
measurement rather than an assertion. They include `single_guide/obs`,
`single_guide/report_md`, `single_guide/tables/effect_matrix` and five
`dual_guide_pair/*` entries. The single introduced difference is report
Markdown — the module-status row — and no data table moved.

The golden JSON itself is **byte-identical across the whole branch**
(SHA-256 `12c29af2aec1c994…`), and `tests/test_low_moi_golden.py` is unchanged.
No golden reference was regenerated, and the pre-existing failure was left
failing rather than papered over.

## 5. Validation results

### 5.1 Synthetic — the only place ground truth exists

18 scenarios x 12 seeds. Full table: `results/synthetic/synthetic_summary.csv`.

| Protocol criterion | Threshold | Result | |
|---|---|---|---|
| S1 bias on planted genes | \|bias\| < 0.10 | 0.0004 – 0.0059 | pass |
| S2 bias on null genes | \|bias\| < 0.05 | 0.0000 – 0.0029 | pass |
| S3 RMSE | < 0.15 | 0.0257 – 0.0991 | pass |
| S4 correlation with truth | r > 0.85 | 0.914 – 0.994 at effect ≥ 0.5 (0.790 at effect 0.2, outside the stated range) | pass |
| S5 sign concordance | > 0.90 | 1.000 everywhere | pass |
| S6 type I error | 0.03 – 0.07 | 0.029 – 0.050 | pass (`large_sample` 0.029, marginally conservative) |
| S7 empirical FDR | < 0.10 | 0.0000 – 0.0515 | pass |
| S8 CI coverage | 0.90 – 0.98 | 0.9472 – 0.9597 | pass |
| S9 power | > 0.60 at effect 0.6, monotone | 1.00 at 0.6 from 40 cells/group; 0.767 at 0.2; MDE falls 0.286 → 0.075 as groups grow 40 → 600 | pass |
| S10 main effects do not leak | < 0.08 | 0.0011 with main effects of ±1.5 | pass |
| S11 refusal behaviour | exact status | `perfectly_cooccurring` → NOT_IDENTIFIABLE; `missing_controls` → NO_VALID_REFERENCE; `undercovered` → INSUFFICIENT_COVERAGE; `confounded_burden` → CONFOUNDED; **no refused pair ever in the effect matrix** | pass |
| S12 determinism | bit-identical | **pass, within a process and across processes** — the cross-process failure (P1-6) is fixed in `dc77449`; pinned by 10 tests that run the stage in separate interpreters under four `PYTHONHASHSEED` settings | pass |

**Three calibration defects were found by this grid**, each fixed before
freezing and each with a regression test: the Rademacher sign-flip collapsing
the pair-level omnibus null; control pseudo-targets leaking into the high-MOI
nuisance set; and the guide-burden covariate (type I 0.072 → 0.047, empirical
FDR 0.25 → 0.036 after the fix). Details: `GENETIC_INTERACTION_INDEPENDENT_AUDIT.md` §1.

### 5.2 Norman 2019 (GSE133344) — biological validation, development dataset

| | |
|---|---|
| Cells analysed | 91,147 after the pipeline's QC (91,168 after the paper's own `good_coverage & number_of_cells == 1`) |
| Design recovered | 105 single-gene conditions, 131 two-gene combinations (**all** with both singles measured), 9,700 double-non-targeting reference cells, 8 gemgroups |
| Guide burden | exactly 2 in every cell → the burden covariate is constant and dropped automatically |
| Feasibility | 131/131 fitted, all `EXPLORATORY_ONLY` (the gemgroups are lanes, not replicates) |
| **Scope** | **131/131 `CONSTRUCT_LEVEL`** — every double appears as exactly one construct, in one gene order |
| Genes | 1,248 → 163,488 hypotheses |
| Calls | 19,912 significant (pair, gene) at BH 0.05 (12.2 %); all 131 pairs carry ≥ 1 call. Against the pre-correction draw the net change is −52, but **236** hypotheses change status in one direction or the other — the churn is larger than the net, as resampling Monte Carlo error implies |
| Calibration | `gc_lambda` median 1.003, max 1.147 |
| Precision | median minimum detectable effect 0.127 |
| Cost | stage 5c: 440.1 s, peak 23,743.5 MB (`interaction_qc.csv`); whole pipeline 1,233 s on a shared 16-core allocation |

**N1 pass.** The converter reproduces the published groups exactly.
**N2 pass.** No complete design was thrown away by the refusal framework.
**N3 not evaluable — the criterion cannot be answered on this dataset.** The
protocol asked for an empirical false-positive rate from the negative-control
pseudo-pairs. The current run gives `negative_control_frac_p_below_0.05 = 0.1124`
in `interaction_qc.csv`, but **no such rate is a false-positive rate, in either
direction**, so it is not quoted as calibration anywhere in this report. It is a
descriptive diagnostic, and the stage's own wording now says so.
In a two-position library, carrying the NTC guide at position 2 *is* the event
"no second gene there", so for a pseudo-pair `(X, NTC@p2)` the "X only" arm is
made of cells carrying X **and some other gene**, whose real effects enter the
contrast. The pseudo-pair measures "X with a partner gene vs X with a control" —
a biological quantity. **It is not null by construction**, so no rate derived
from it is evidence of anti-conservatism, and the earlier reading of it as an
"N3 fail" is withdrawn.

No valid real-data negative control exists here: Norman fixes slot 2 to
`NegCtrl0`, so the library contains no NTC-by-NTC contrast across both slots.
**Real-data false-positive calibration is therefore unmeasured.** No substitute
number is offered. What *is* measured on this dataset is the genomic-control
factor (median 1.003), which says the resampling null agrees with the
parametric reference — a weaker and different statement. Calibration against
known truth exists only on synthetic data (§5.1), and the two must not be
conflated. Recorded as **P1-1**.
**N4 pass.** The covariate-adjusted model agrees with the raw four-group
difference of means at r = 0.976 over all 163,488 hypotheses and r = 0.991 with
sign concordance 0.9999 on the called genes.
**N5 pass, with the right caveat.** Between the `lognorm` and `normalized`
scales, Pearson r is only 0.28 — the units differ — but Spearman is 0.90 and
sign agreement is 0.924 overall and **0.998 on the called genes**. Direction
survives the scale; magnitude does not, and the report says so.
**N6 pass.** Split-half across gemgroups: median per-pair r = 0.889 on called
genes with sign concordance 1.000, and 99.2 % of pairs exceed r = 0.5. Pooled
over every (pair, gene) the figure is 0.588, because most cells carry no signal
and two noise vectors do not correlate; both numbers are reported.

Biologically, the strongest pairs are CEBPE+SET, CEBPE+KLF1, CEBPE+ZC3HAV1,
CEBPA+CEBPE, CEBPE+RUNX1T1 and MAP2K6+SPI1 — the myeloid/erythroid
transcription-factor combinations this screen was built around. **No claim is
made that this reproduces the published GI scores**, which are a different
statistic on a different normalisation; the comparison is to the simplest
defensible contrast (N4) and to the design (N1–N2).

### 5.3 Wessels 2023 (GSE213957) — frozen independent external validation

Analysed once, at commit `7eccc7c`, with no setting tuned on it.

| | |
|---|---|
| Design | Cas13d RNA targeting in THP-1: 30,707 cells, 28 single-gene conditions, 158 two-gene combinations (all with both singles), 424 double-non-targeting cells, 4 lanes |
| Feasibility | 142 fitted (`EXPLORATORY_ONLY`), 16 `INSUFFICIENT_COVERAGE` |
| Genes | 857 → 121,694 hypotheses |
| Calls | 477 significant; 100 pairs with ≥ 1 call, **42 with none** |
| Calibration | `gc_lambda` median 1.000, max 1.034. Pseudo-pair rejection rates are **not** a false-positive rate — see the N3 note in §5.2; the same slot confound applies, and the double-non-targeting combinations carry only 7–28 cells, far below the coverage a pair needs |
| **Scope** | 126 `CONSTRUCT_REPLICATED`, 16 `CONSTRUCT_LEVEL`. **All 126 are position swaps of the same array** — cross-position concordance, *not* independent guide-sequence replication |
| Precision | median minimum detectable effect 0.277 |
| Cost | stage 5c: 115.6 s, peak 5,851.2 MB (`interaction_qc.csv`); whole pipeline 383 s |

**W1 pass.** It ran end to end on a different modality and cell type without a
code change.
**W2 not evaluable — same reason as N3, and the earlier "pass" is withdrawn.**
The pre-registered criterion asked whether negative-control calibration here is
comparable to Norman. An earlier draft read a near-nominal pseudo-pair rate as a
pass. **That reading was wrong.** A contrast that is not null by
construction cannot supply evidence of calibration when its rate happens to sit
near nominal, any more than Norman's 0.111 supplies evidence of
anti-conservatism. The same slot confound applies in this library, and the
double-non-targeting combinations that would give a genuine null carry only 7–28
cells. The criterion cannot be answered on this dataset, and **real-data
false-positive calibration is unmeasured** here as well. What this dataset does
supply is `gc_lambda` median 1.000 — agreement between the resampling and
parametric nulls, which is a weaker and different statement.
**W3 pass.** 42 of 142 pairs produced no call and are reported as such.

The strongest pairs are MED16+MED24, MED22+MED24, MED19+MED24, MED14+MED22,
MED14+MED19 (Mediator complex), SUPT5H+SUPT6H and SUPT16H+SUPT5H
(elongation/FACT), and EP300+MED24 — within-complex pairs, where redundancy
makes non-additivity expected. That is encouraging face validity on a dataset
the method had never seen. It is **not** a mechanistic claim about any pair.

Robustness: model vs raw contrast r = 0.966 (0.997 on called genes); scale sign
agreement 0.910 overall and **1.000** on called genes; split-half median
per-pair r = 0.955 on called genes, 0.212 pooled over all (pair, gene), with
only 38 % of pairs above r = 0.5 — weaker than Norman, consistent with smaller
effects and fewer cells. A labelled sensitivity run treating the 8 HTO hashtags
as replicates gives replicate-level inference for 46 of 142 pairs and 59 pairs
with calls (against 100 at cell level): replicate-level inference is more
conservative, as it should be. The study does not document HTOs as biological
replicates, so this is not the primary result.

### 5.4 Yao 2024 (GSE221321) — high-MOI

Two samples, two questions, two answers. Converted with
`scripts/public_datasets/convert_yao2024.py`; `regression.genes: all` so the two
samples are compared on a common gene set rather than on their separately chosen
`modules` selections (which overlapped in only 58 genes — a converter-level
mistake caught and corrected before this report).

**Y1 — does the individual-effect machinery work here? Partly.**

| | Guide-pooled high-MOI (GSM6858450) | Conventional low-MOI (GSM6858449) |
|---|---|---|
| Cells fitted | 23,970 | 64,923 |
| Targets reported | 596 | 597 |
| Genes | 15,667 | 18,017 |
| Own gene measured | 533 targets | 533 targets |
| Own-gene effect negative | **95.1 %** | **95.9 %** |
| Own-gene median log2FC | −0.152 | −0.146 |
| Own gene called down at FDR 0.05 | 31.7 % | 38.1 % |

On-target knockdown is recovered in both, with near-identical magnitude — the
most direct check available, and it passes. Across the whole shared matrix of
9,336,340 (target, gene) pairs, the two samples agree at Pearson r = 0.824 on the
effects the conventional screen calls and r = 0.875 on those the high-MOI screen
calls; agreement with the published FR-Perturb estimates is r = 0.50–0.61, which
is what one expects of a different, shrinkage-based estimator.

The honest qualifier: at whole-transcriptome scale the **existing** regression
stage's own permutation check reports a high empirical FDR on this dataset —
0.951 for the guide-pooled sample and 0.807 for the conventional one. With the
narrower `modules` gene selection those figures were 0.205 and 0.003. So the
transcriptome-wide call sets from this screen should not be treated as reliable,
and the agreement above is carried by the strongest effects (Spearman is much
lower than Pearson, 0.38 vs 0.82, because the bulk of called effects are small
and noisy). This is a property of the dataset and of the pre-existing stage, not
of the new one.

**Y2 — is a pairwise interaction estimable here? No, and the stage says so.**

| | Guide-pooled high-MOI | Conventional low-MOI |
|---|---|---|
| Target pairs co-observed ≥ 1 time (run log) | 59,839 | 7,484 |
| Most co-observed pair | **8 cells** | 11 cells |
| Candidates assessed (most co-observed 200) | 200 | 200 |
| Feasibility | **200/200 `INSUFFICIENT_COVERAGE`** | **200/200 `INSUFFICIENT_COVERAGE`** |
| Pairs fitted | **0** | **0** |
| Runtime / peak RSS | 38 s / 7.9 GB | 124 s / 19.4 GB |

Zero interaction effects were produced, no effect matrix was written, and each
refusal carries its own reason (`n_cells_ab=5 < 25` and so on).

**Y3 — pass.** Recovery of individual effects is reported as exactly that. It is
stated in the benchmark's own output file, in the figure caption and here that
it is **not** evidence that interactions are recoverable in this screen.

### 5.5 Scalability

Measured, not asserted. Synthetic sweep (`results/synthetic/synthetic_scaling.csv`):
cost is linear in cells (0.03 s at 600 cells → 0.51 s at 9,600, 120 genes) and in
genes (0.04 s at 120 genes → 4.49 s at 2,000, 760 cells), per pair, at 200
resamples. The gene chunk changes the time by about 5x between 32 and 1,024
without changing a single number (tested).

Real runs, from each `interaction_qc.csv`:

| Run | Cells | Pairs fitted | Genes | Hypotheses | Seconds | Peak RSS |
|---|---|---|---|---|---|---|
| Norman 2019 | 91,147 | 131 | 1,248 | 163,488 | 440.1 | 23,743.5 MB |
| Wessels 2023 | 30,707 | 142 | 857 | 121,694 | 115.6 | 5,851.2 MB |
| Yao guide-pooled | 23,970 | 0 | — | 0 | 27.9 | 7,892.9 MB |
| Yao conventional | 64,923 | 0 | — | 0 | 136.1 | 19,475.1 MB |

`runtime_seconds` and `peak_memory_mb` are read from each run's
`interaction_qc.csv`. Peak RSS is the whole pipeline process, not the stage
alone, which is why it barely moves between a run that fits 131 pairs and one
that fits none. Wall-clock is not stable on a shared allocation: two runs of the
identical Norman job took 502.0 s and 440.1 s. Read these as the order of
magnitude, not as a benchmark.

## 6. Scientific findings

1. **The gap was real and the signal was already in the data.** `dual_guides.py`
   recognises a designed two-gene construct and then classes the cell
   `dual_target_ambiguous`, removing it from every statistic. Norman's 131
   combinations are exactly this case.
2. **Coverage, not method, is the binding constraint in high-MOI screens.** In
   the guide-pooled CRISPRi screen 59,839 target pairs co-occur and the most
   frequent is seen in 8 cells. A method that returns a number for those pairs
   is reporting noise.
3. **The choice of null matters more than the choice of estimator.** The
   adjusted model agrees with the raw four-group contrast at r ≈ 0.97. What the
   stage adds is a null that holds the main effects fixed, an interval, and a
   refusal rule.
4. **The response scale changes the number but not the conclusion.** Sign
   agreement between log and linear scales is 0.998 and 1.000 on called genes,
   while Pearson r between the magnitudes is 0.28 and 0.51.
5. **Guide burden is a genuine hazard in high-MOI designs**, as the brief
   anticipated: once the pair's co-occurring neighbours are modelled, the burden
   column is ~94 % explained by the rest of the design, and keeping it inflates
   the type I error by about 50 % and the empirical FDR fivefold.
6. **Within-complex pairs dominate the external validation.** Mediator and
   elongation-complex subunit pairs carry the strongest departures in a dataset
   the method had never seen. This is a statement about **constructs**, not a
   construct-independent statement about those gene pairs — see finding 7.
7. **What these screens license is narrower than "a genetic interaction between
   gene A and gene B", and the design decides it, not the fit.** With one
   construct behind the A+B group, a construct-specific offset — an off-target
   effect of that guide pair, a slot effect, a clone effect — enters the
   four-group contrast through the *same column* as the interaction. The two are
   algebraically indistinguishable, and more cells do not help: the standard
   error shrinks around the wrong quantity. Measured directly against the
   shipped estimator, a planted construct offset of 0.25 with a **true
   interaction of zero** is returned as 0.252 and called on 100 % of affected
   genes from 400 cells per group, while its standard error falls from 0.084 to
   0.022 as cells grow — precision increasing around a confounded quantity. This
   is structural non-identifiability, **not** an estimator defect, and the
   estimator behaves correctly in every other respect. Every fitted pair now
   carries an `interaction_scope` qualifier so the distinction travels with the
   numbers. In these datasets: **Norman is `CONSTRUCT_LEVEL` for 131 of 131**;
   Wessels reaches `CONSTRUCT_REPLICATED` for 126, but all of those are position
   swaps, giving cross-position concordance rather than guide-sequence
   replication. **Independent guide-sequence replication is established in none
   of the three datasets** — in Wessels the deposited feature reference carries
   capture barcodes, not spacers, so guide sequence cannot be verified from the
   deposited data at all.

## 7. Limitations and unresolved items

| | |
|---|---|
| **P1-1** | The negative-control pseudo-pairs are **not null by construction** in a designed two-position library, so their rejection rate is not a false-positive rate. **Real-data false-positive calibration is unmeasured**; synthetic calibration is reported separately and must not be conflated with it. Fix proposed (control pairs from two different NTC guides), deferred — it needs a validation re-run and settings were frozen. |
| **P1-5** | **Scope of inference.** A single-construct pair is identified only up to a construct-specific offset. Reported per pair as `interaction_scope`; Norman is `CONSTRUCT_LEVEL` for 131/131. Separating construct from gene effects needs a library with ≥ 2 reagent-distinct constructs per pair, which none of these datasets provides. |
| **P1-2** | Two of three validation datasets have no biological replicates, so their results are within-screen only. The label is on every row; nothing forces a reader to look at it. |
| **P1-3** | Cells are treated as independent. Real cell-state structure could make standard errors optimistic in a way neither the synthetic study nor the resampling null would reveal. |
| **P1-4** | The high-MOI *interaction* path has no real-data validation, because no real dataset had the coverage. It is validated on synthetic data only. |
| **P1-6** | **CLOSED in `dc77449`.** `_fit_pair` seeded the per-pair wild-bootstrap RNG from `abs(hash((a, b, seed)))`; Python randomises `hash()` of strings per process, so `run.seed` did **not** control the resampling. Point estimates, standard errors and intervals were unaffected and bit-identical; p-values, FDRs, `significant`, `gc_lambda`, `pair_pvalue_resample` and the `pattern` / `interpretation` labels were not — two runs of the **same** commit on Wessels gave 475 and 469 calls with **12 flipping**. Found by independent review *after* the freeze. Seeds now come from `compute.derive_seed` (SHA-256), keyed on the configured seed and the two target names sorted. The whole validation was re-run afterwards: deterministic quantities identical — bit-exact on every real-data effect, standard error and interval over 285,182 hypotheses, and to ~14 significant figures on a few synthetic summary statistics where threaded BLAS re-association moves the last bits — and every resampling-derived quantity inside one Monte Carlo standard error. |
| **P1-7** | **The pair-level omnibus is decided by the draw, not the data, when the design has very few resampling blocks.** In the `biological_replicates` scenario there are 4 blocks, the attainable p-values are quantised (10/201 = 0.0498, 11/201 = 0.0547, 15/201 = 0.0746). Before the correction 9 of 12 datasets sat at 0.0498 and 3 at 0.0547 — hence the 0.75; after it all 12 sit at 0.0746, so the fraction of pairs with pair-level p ≤ 0.05 went 0.75 → 0.00 while per-gene power stayed at 1.000. **A further reason the omnibus is weak here:** `_pair_seed` takes no dataset argument and the synthetic harness fixes `run.seed = 0`, so every dataset in a scenario draws the *same* multiplier matrix. With many blocks the residuals differ enough for that not to matter; with 4 blocks it is why all 12 land on exactly 15/201, and it means the pair-level rate in this scenario rests on one realisation of the draw rather than 12. Varying the seed with the dataset index would fix the validation harness; it is not a defect of the stage. The stage already annotates `pair_test_note` when blocks < 10. Read the per-gene results, not the omnibus, on such designs. |
| **P2-0** | **The per-gene negative-control p-values are computed and then discarded.** `run_genetic_interactions` builds a `control_significance` frame with its own BH family (`genetic_interactions.py:1654–1675`), but `cli.py` writes only the five documented tables, so the per-gene rows never reach disk. The *aggregate* rate does ship — `negative_control_frac_p_below_0.05` and friends are rows in `interaction_qc.csv` — so an earlier statement in this report that the rate "cannot be regenerated from shipped outputs" was **wrong and has been corrected**; only the per-gene detail is missing. The fix is one `_write_table` call plus a test and a doc line; it is deliberately **not** made here, because it adds a sixth output file and this phase is finalisation. On these two libraries the diagnostic is not a valid null anyway (P1-1), so persisting it would add provenance, not calibration evidence. |
| **P2-A** | **Three gaps in the reproducibility tests**, found by independent review. (a) The worker fits a single pair, so nothing pins that *different* pairs get *different* draws: if `_pair_seed` regressed to anything pair-independent, every pair in a screen would share one multiplier matrix and all ten tests would still pass. (b) The `gcfg.seed is None → cfg.run.seed` fallback is never exercised; every seed-varying test sets `genetic_interactions.seed` explicitly. (c) No test pins a literal seed value, so a change to `derive_seed`'s truncation or to NumPy's `SeedSequence`/`PCG64` would move every reported p-value with the suite green. Each is a few lines to close. Also, `test_pythonhashseed_does_not_affect_any_result[0]` compares hashseed 0 against hashseed 0 and is vacuous. |
| **P2-B** | **The seed identifier is delimiter-ambiguous**: `_pair_seed(cfg, "A\|B", "C")` equals `_pair_seed(cfg, "A", "B\|C")`, because the identifier is `"\|".join(sorted((a, b)))`. Gene symbols do not contain `\|`, but target names come from a user-supplied obs column. A length-prefixed join would close it. Verified by the reviewer, not merely conjectured. |
| **P2-1** | The repository's golden reference file is stale on `main` in this environment and should be regenerated by its owner, in its own environment. |
| **P2-2** | There is no CI configuration in the repository, so nothing runs these tests automatically. |
| Scope | Pairwise only; no interaction network, no enrichment on interaction signatures, no modified PS score — each deliberately excluded. |
| Not claimed | Any biological mechanism for a specific pair; reproduction of the published Norman GI scores; replicate-level generality from Norman or Wessels; construct-independent gene-level interactions from any of the three datasets; independent guide-sequence replication, which none of them establishes; any empirical false-positive rate on real data. |

## 8. Verdict

**GO WITH MINOR CORRECTIONS.**

Supported by the evidence:

* the estimator is unbiased (|bias| ≤ 0.006) and calibrated (type I 0.029–0.050
  against a nominal 0.05, CI coverage 0.947–0.960) **on synthetic data, the only
  place truth is known**, over 18 scenarios and 12 seeds — independently
  reproduced against the shipped code at type I 0.044–0.052 and CI coverage
  0.947–0.956, and re-reproduced after the seed correction with every
  deterministic quantity identical — bit-exact on the real-data estimates, to ~14
  significant figures on a few synthetic summaries;
* it agrees with the simplest defensible estimator on both real designed screens
  (r = 0.97–0.99) while adding a valid null, an interval and a refusal rule;
* it refuses what it should refuse, including all 200 candidates of a real
  high-MOI screen with no pairwise coverage, and never writes a refused pair as
  a zero;
* it ran unchanged on a frozen external dataset of a different modality and cell
  type, and its strongest findings there are within-complex pairs;
* with the stage disabled, every data output is byte-identical to the base
  commit in the same environment.

Not supported, and not claimed: any biological interaction mechanism;
replicate-level inference on screens without replicates; validation of the
high-MOI interaction path on real data; **construct-independent gene-level
interactions** from Norman or Wessels; **independent guide-sequence
replication**, which none of the three datasets establishes.

Explicitly unmeasured, not merely unreported: **real-data false-positive
calibration**. No valid null exists in either designed library — Norman fixes
slot 2 to `NegCtrl0`, and Wessels' double-non-targeting combinations carry 7–28
cells. Synthetic calibration is reported separately above and is not a
substitute for it.

**P1-6 is closed**: the seeding is fixed in `dc77449` and the full validation was
re-run against it, so every number in this report can be regenerated from the
configured seed. No P0 is open. Remaining, in order: **P1-1** (control
pairs from two non-targeting guides, with a validation re-run) and **P2-1**
(regenerate the golden reference in its own environment). **P1-5** is a property
of the available libraries, not a code defect: it is now labelled per pair and
is resolved only by a screen that delivers each pair with more than one
reagent-distinct construct.

## 9. Publishing status

Seven commits on `feature/pairwise-genetic-interactions`:

```
c359bdb  Add pairwise genetic interaction analysis stage
7eccc7c  genetic interactions: calibration fixes found by the synthetic study   <- frozen for Wessels
6675343  genetic interactions: validation on three public screens, docs and deliverables
3254a59  final report: record the branch commits
0f999a4  genetic interactions: show additive examples next to departures        <- tag phase12-frozen
65333b7  docs: record the verified test counts
2b6e2ed  Correct the scope, calibration and reproducibility claims              <- tag phase13-corrected
cf4edaf  Carry the scope and calibration corrections into the PI Q&A
dc77449  Fix cross-process reproducibility of genetic interaction bootstrap seeds
```

`0f999a4` is the commit the independent Phase XII validation was run against,
and it is tagged so the validated state stays addressable. `2b6e2ed` carries the
corrections that validation asked for, as a single separate commit, so the
estimator-unchanged claim can be checked by diffing those two tags. The review
package for `2b6e2ed` — rationale, full diff, the re-runnable proof that every
estimator function is byte-identical, and the real-data run comparison — is in
`GeneticInteractionReview/correction_review_package/`.

**End-to-end reproducibility, measured.** After the correction both designed
screens were run again from scratch, in a separate SLURM job on a separate day's
process. `interaction_coverage.csv`, `interaction_effect_matrix.csv`,
`interaction_significance.csv` and `interaction_summary.csv` came back
**byte-identical** on both datasets — 4 of 4 scientific tables, SHA-256 equal.
The only file that differs is `interaction_qc.csv`, in exactly three rows:
`runtime_seconds`, `peak_memory_mb`, and the negative-control note whose wording
was corrected in the meantime. That is the property P1-6 was about, demonstrated
at the level of a whole pipeline run rather than a unit test.

`dc77449` closes P1-6. Of 36 top-level definitions in the module, 35 are
byte-identical to `cf4edaf`; `_pair_seed` is new and `_fit_pair` differs only in
the line that constructs the `Generator`. The whole validation was then re-run
against it (SLURM `21680179`, `21680180`): the synthetic grid, all four real
screens, both robustness analyses, the Yao benchmark, and the independent
reviewer's own Phase XII protocol. Evidence in
`GeneticInteractionReview/validation/P14_SEED_CORRECTION_VALIDATION.md`;
superseded outputs are kept under
`GeneticInteractionValidation/results_pre_seedfix_cf4edaf/`.

No other branch was touched; `main` was not modified and nothing was merged. No `gh` CLI is available on this machine, so a pull request cannot be opened programmatically; `git push --dry-run origin feature/pairwise-genetic-interactions` succeeds, so the branch can be pushed. The PR body is ready in `PULL_REQUEST.md`.
