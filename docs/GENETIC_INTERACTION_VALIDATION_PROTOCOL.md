# Validation protocol — pairwise genetic interaction stage

Written **before** the real datasets were analysed. What had been inspected at
the time of writing is *design metadata only* (how many cells carry which
construct, how many lanes, whether replicates are recorded) — never expression,
never an effect estimate. Those counts are reported in §3 because they decide
which questions each dataset is able to answer at all, and that decision must
be made from the design, not from the answer.

Nothing in this file was revised after seeing a result. Where a criterion was
not met, §6 of `GENETIC_INTERACTION_FINAL_REPORT.md` says so.

---

## 1. What is being validated

The claim under test is narrow:

> For a pair of targets (A, B) and a downstream gene, the stage returns an
> unbiased estimate of the departure of the joint response from the additive
> prediction on the stated response scale, with calibrated uncertainty, and
> refuses the pairs its own design diagnostics say it cannot estimate.

It is **not** claimed that a departure from additivity implies a physical or
regulatory interaction, nor that a non-significant result implies additivity.

## 2. Success criteria, fixed in advance

### 2.1 Synthetic (Phase A) — the only place ground truth exists

| # | Criterion | Threshold |
|---|---|---|
| S1 | **Unbiasedness.** Mean estimate on genes with a planted interaction. | \|bias\| < 0.10 on a planted effect of 0.3–0.9 |
| S2 | **Null genes unbiased.** Mean estimate on genes with no planted interaction. | \|bias\| < 0.05 |
| S3 | **RMSE.** Over all genes. | < 0.15 at the default coverage (120 cells per group) |
| S4 | **Correlation.** Estimated vs planted, over genes, when a signal exists. | Pearson r > 0.85 |
| S5 | **Sign concordance** on planted genes. | > 0.90 |
| S6 | **Type I error.** Fraction of gene-level p < 0.05 under a true additive null *with strong main effects*, pooled over seeds. | 0.03–0.07 |
| S7 | **Empirical FDR.** False calls / total calls at BH 0.05, pooled over seeds. | < 0.10 |
| S8 | **Confidence-interval coverage** of the planted value at 95 %. | 0.90–0.98 |
| S9 | **Power.** Fraction of planted genes called at BH 0.05, effect 0.6, 120 cells per group. | > 0.60, and monotone increasing in effect size and in cell count |
| S10 | **Main effects do not leak.** Mean \|estimate\| with main effects of ±1.5 and no planted interaction. | < 0.08 |
| S11 | **Refusal behaviour.** Each refusal scenario returns its specific status and the pair is **absent** from the effect matrix. | exact status match |
| S12 | **Determinism.** Two runs on one object. | bit-identical tables |

Every statistical criterion is evaluated over **at least 10 seeds** and the
distribution is reported, not a single run.

### 2.2 Norman 2019 (Phase B) — biological validation, development dataset

| # | Criterion |
|---|---|
| N1 | The converter reproduces the published experimental groups: 105 single-gene conditions, 131 two-gene combinations, 9,702 double-control cells, 91,168 cells after the paper's own filter. |
| N2 | Every one of the 131 combinations is classified `TESTABLE` or `EXPLORATORY_ONLY` — i.e. the refusal framework does not throw away a design that is in fact complete. |
| N3 | Negative-control pseudo-pairs (a real target with a non-targeting guide) show a p-value distribution close to uniform: fraction p < 0.05 below 0.10, and few or no BH calls in their own family. |
| N4 | Pairs the paper describes as strongly non-additive are recovered as non-additive, and pairs it describes as near-additive are not called strongly non-additive. Direction is compared, not magnitude: the published statistic is a different estimator on a different scale, and our numbers are **not** tuned to match it. |
| N5 | The gene-level interaction estimate is stable to the response scale in *sign* for the strongest calls (`lognorm` vs `normalized`), and any disagreement is reported rather than hidden. |
| N6 | Results are reported as within-screen: the 8 gemgroups are 10x lanes, so no replicate-level claim is made. A gemgroup-split robustness check is reported separately and labelled as such. |

Any comparison to the published GI scores is **descriptive**. Agreement is not
a success criterion, because the published method (a different regression on a
different normalisation, summarised by a correlation-based GI score) does not
estimate the same quantity.

### 2.3 Yao 2024 (Phase C) — high-MOI

| # | Criterion |
|---|---|
| Y1 | The existing membership regression, run unchanged on the guide-pooled high-MOI sample, recovers target-own-gene knockdown and correlates positively with the conventional low-MOI effects and with the published FR-Perturb effect sizes. This validates the *individual* effect machinery the interaction model extends. |
| Y2 | The stage reports, per pair, whether a pairwise interaction is testable, and the **proportion** of candidate pairs that are. This is the primary Yao result. |
| Y3 | If the proportion is near zero, that is reported as the finding. **Recovery of individual effects is not evidence that interactions are recoverable** and will not be presented as such. |

### 2.4 Wessels 2023 (Phase D) — frozen external validation

The implementation and **all** analysis settings are frozen before this dataset
is analysed; the frozen commit hash is recorded in the final report. No
threshold is tuned on it. Criteria:

| # | Criterion |
|---|---|
| W1 | The stage runs end to end on a different modality (Cas13d RNA targeting) and cell type (THP-1) without code changes. |
| W2 | Calibration on negative-control pseudo-pairs is comparable to Norman. |
| W3 | Positive, negative and inconclusive outcomes are reported with equal prominence. |

### 2.5 Scalability (Phase E)

Runtime, peak RSS, cells, candidate pairs, genes, and the effect of the gene
chunk are recorded for every real run from `interaction_qc.csv`, plus a
controlled scaling sweep on synthetic data.

## 3. Dataset suitability, decided from design metadata only

| Dataset | Four-group structure | Decision |
|---|---|---|
| Norman 2019, GSE133344 | 105 singles, 131 doubles (all with both singles), 9,702 double-control cells, 46–1,005 cells per double, 8 lanes, no documented biological replicate | **Primary development and biological validation.** |
| Yao 2024 guide-pooled, GSM6858450 | 600 targets, 24,192 cells, mean 2.5 targets/cell; 59,839 co-occurring target pairs in the analysed cells (60,100 gene pairs in the unfiltered object), the most frequent seen in 8 cells, **none** with 10 or more | **Individual-effect benchmark and a coverage/refusal case study.** Pairwise interaction estimation is not expected to be supportable; the stage must say so per pair rather than return numbers. |
| Yao 2024 conventional, GSM6858449 | low-MOI, 66,283 cells | **Reference for individual effects only.** It is not a ground truth for interactions. |
| Wessels 2023 THP-1, GSE213957 | 31 single-gene conditions, 161 two-gene combinations (all with both singles), 29–773 cells per double, 424 double-non-targeting control cells, 4 lanes | **Frozen independent external validation** (different modality and cell type). |

## 4. Analysis plan

1. Synthetic study: scenario x seed grid, metrics as in §2.1, one tidy CSV plus figures.
2. Norman: full pipeline run (`perturbseq-pipeline run -c config.yaml`) with the
   stage enabled; then the comparisons of §2.2.
3. Yao: membership regression benchmark on the guide-pooled sample against the
   conventional sample and the published FR-Perturb table; then the interaction
   stage for its coverage verdict.
4. Wessels: full pipeline run at the frozen settings.
5. Scalability sweep.
6. Independent critical review (`GENETIC_INTERACTION_INDEPENDENT_AUDIT.md`).

## 5. Rules that bind the analysis

* No threshold, default or model choice is changed after seeing a real-data
  result. If a change proves necessary, it is made, **the whole validation is
  re-run**, and the change and its reason are recorded in the final report.
* The Wessels dataset is used **once**, at frozen settings.
* Negative results are reported with the same prominence as positive ones.
* No golden reference output is regenerated to make a test pass; backward
  compatibility is shown by comparing output digests between the base commit
  and the branch in the *same* environment.
* Where the evidence does not support a claim, the final verdict says so.
