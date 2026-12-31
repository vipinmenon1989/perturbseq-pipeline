# Independent critical review — pairwise genetic interaction stage

Reviewed as if by someone who did not write it and would rather not merge it.
Branch `feature/pairwise-genetic-interactions`, frozen at `7eccc7c`.

Severity: **P0** invalidates a scientific conclusion or breaks existing
functionality · **P1** important methodological or implementation issue · **P2**
documentation or usability.

**Summary: no P0 remains open. Four P1 and five P2 are open and documented
below.** Three defects found during the review were fixed before freezing and
are recorded in §1 because the reader is entitled to know what the first version
got wrong.

---

## 1. Defects found and fixed during the review

These were found by the synthetic scenario grid, not by inspection. Each now has
a regression test.

| # | Defect | Evidence | Fix |
|---|---|---|---|
| F-1 | **The pair-level omnibus null collapsed.** With Rademacher sign-flips every `v² = 1`, so the diagonal of the sum-of-squares statistic was identical in every resample. Under a true null the omnibus p-value sat at its floor in 4 of 8 seeds. | `test_gaussian_multipliers_give_the_omnibus_null_its_dispersion`: at 12 blocks the Gaussian null's relative spread is 0.45 against 0.18 for Rademacher. | Gaussian multipliers by default; `resample_weights` kept as an option for the gene-level test. |
| F-2 | **Control pseudo-targets leaked into the high-MOI nuisance set.** They are appended to the same membership matrix as real targets, so they were eligible as nuisance columns and entered the burden count. In a screen where control guides sit only in the reference cells, the burden column became a reference-group indicator and changed the estimand. | type I error 0.0515 vs 0.0484 after the fix; `test_control_pseudo_targets_never_enter_a_real_pair_model`. | A `pseudo_mask` on the membership object; real targets only in the nuisance set and the burden count. |
| F-3 | **The guide-burden covariate degraded calibration.** Once the pair's targets and their co-occurring neighbours are modelled, `n_guides_assigned` is ~94 % explained by the rest of the design. Keeping it gave type I 0.072 against a nominal 0.05 and an empirical FDR of 0.25. | `test_guide_burden_is_dropped_when_the_design_already_explains_it`; the synthetic `variable_guide_burden` scenario. | Per-pair `R²` of the burden column on the rest of the design; above `max_burden_vif_r2` (0.9, a VIF of 10) it is dropped and the drop recorded. Calibration returns to 0.047 / 0.036. |

The second and third would have been invisible without ground truth. That is the
argument for building the synthetic harness before touching real data, and it is
also a warning: the same class of defect could still be present in a regime the
grid does not cover.

---

## 2. Open issues

### P1-1 · The negative-control pseudo-pairs are not a clean null in a designed two-position library

**The claim under review.** Pairing each real target with a non-targeting guide
is described as a construction with a real main effect and, by construction, no
interaction, and its call rate is reported as the stage's empirical
false-positive check.

**Why it does not hold in `designed` mode.** In a library with two fixed
positions — Norman's `<token>_<token>` constructs — carrying the NTC guide at
position 2 is the *same event* as not carrying a second gene there. For a
pseudo-pair `(X, NTC:NegCtrl0@p2)` the "X only" group is therefore made of cells
carrying X **and some other gene**, whose real effects enter the contrast. The
pseudo-pair is measuring "X with a partner gene vs X with a control", which is a
biological quantity, not a null.

**Measured consequence.** On Norman the pseudo-pairs give
`frac p < 0.05 = 0.111` and `frac p < 0.01 = 0.048`, with 143 calls in their own
BH family; on Wessels, 0.067 and 0.018. **These are not false-positive rates and
must not be compared with the nominal level in either direction.** The contrast
is not null by construction, so a rate above nominal is not evidence of
anti-conservatism and a rate near nominal would not be evidence of calibration.
An earlier draft described 0.111 as "about twice nominal"; that reading is
withdrawn. The high-MOI case, where NTC guides really are distributed
independently of the targets, is the one the construction was designed for.

**What follows: real-data calibration is unmeasured.** Neither designed library
contains a valid null for a *pair*. Norman fixes slot 2 to `NegCtrl0`, so there
is no NTC-by-NTC contrast across both slots; in Wessels the double-non-targeting
combinations carry 7–28 cells, far below the coverage a pair needs. So the
stage's empirical false-positive rate **on real data has not been measured**,
and no substitute number is offered. Calibration against known truth exists only
on synthetic data, and synthetic and real-data calibration are reported
separately and are not interchangeable.

**What it does and does not invalidate.** It does **not** invalidate the real
pairs: their genomic-control factors are 1.007 (Norman, median) and 1.000
(Wessels), i.e. the restricted resampling null agrees with the parametric
reference, and the synthetic study calibrates the estimator directly against
known truth. It does invalidate reading either pseudo-pair rate as a
false-positive rate, and the final report now says so instead of quoting it as
calibration evidence.

**Proposed fix (not applied: settings were frozen before the external dataset).**
In `designed` mode, build the control pairs from **two different non-targeting
guides** (`NTC:g_i × NTC:g_j`) rather than target × NTC. Those cells are the
double-control condition and the contrast has no gene effect on any arm. The
change is about fifteen lines in `_control_pairs`, and it must be followed by a
full re-run of the validation, which is why it is not in this PR.

### P1-2 · "Within-screen" inference is the rule, not the exception

Two of the three validation datasets, and the lab's own dual-guide screens, have
no documented biological replicate. Every pair from them is reported
`EXPLORATORY_ONLY` with `inference_level: cell`. That is the correct label, but
it means the headline Norman and Wessels results do not support a claim that
would generalise to a repeat experiment. The replicate-level path is exercised
only on synthetic data (12 seeds, 4 replicates) and is *available* but unused on
the real screens. A reader who skims the effect matrix and not the status column
will over-read the result.

**Mitigation in place:** the status is in every table, the report says it in
prose, and the summary row's `interpretation` text repeats it. **Not mitigated:**
nothing prevents a downstream consumer from ignoring it.

### P1-3 · Cells are treated as independent units

The default resampling blocks are an arbitrary partition of cells, and the robust
standard error is cell-level unless `se_cluster_key` is set. Real Perturb-seq
cells share cell-cycle and cell-state structure, and a gene's residuals are
correlated across cells in the same state. The wild bootstrap preserves whatever
heteroscedasticity is in the residuals but not that correlation, so standard
errors could be optimistic in a way neither the synthetic study (independent
noise by construction) nor the genomic-control factor (computed from the same
null) would reveal.

The split-half reproducibility check across lanes is the only evidence bearing on
this, and it is a weak one. A proper answer needs either a cell-state cluster as
`se_cluster_key` or a dataset with real replicates at the relevant level.

### P1-4 · The high-MOI nuisance set is a modelling choice with no validation on real data

In `high_moi` mode, only the targets that co-occur with the pair in at least
`nuisance_min_cooccurrence` cells get their own main effect; the rest enter a
burden count. The argument — a target a pair never meets cannot confound it — is
sound, but the cut-off (10 cells, at most 50 columns) was set for tractability,
and its effect on the estimate has been checked only on synthetic data with at
most six background targets. No real dataset in this validation exercised
high-MOI *interaction* estimation at all, because none had the coverage, so this
path's real-data behaviour is untested end to end.

---

### P1-5 · A single-construct pair identifies a reagent, not a gene pair

**The confound.** With exactly one construct behind the A+B group, a
construct-specific offset — an off-target effect of that guide pair, a slot
effect, a clone effect — enters the four-group contrast through the *same
column* as the interaction. The two are algebraically indistinguishable.

**Measured against the shipped estimator.** With a true interaction of **zero**
and a construct offset of δ = 0.25 planted on the A+B group:

| cells / group | offset genes called | median \|effect\| | median SE | pair p |
|---|---|---|---|---|
| 60 | 0.488 | 0.244 | 0.0836 | 0.0056 |
| 150 | 0.975 | 0.254 | 0.0536 | 0.0050 |
| 400 | **1.000** | 0.254 | 0.0328 | 0.0050 |
| 900 | **1.000** | 0.252 | **0.0219** | 0.0050 |

The estimate does not move toward zero and the standard error keeps shrinking:
precision increasing around a confounded quantity. At δ = 0 the same harness
calls nothing at any size, so this is **structural non-identifiability, not an
estimator defect** — and no estimator fitted to this design could do better.

**Mitigation in place:** every fitted pair now carries `interaction_scope`
(`CONSTRUCT_LEVEL`, `CONSTRUCT_REPLICATED`, `INDEPENDENT_COOCCURRENCE`,
`NOT_SEPARABLE`), derived from identifiability rather than from a construct-count
threshold, and the datasets are labelled: Norman **131/131 `CONSTRUCT_LEVEL`**;
Wessels 126 `CONSTRUCT_REPLICATED`, all of which are *position swaps* and so give
cross-position concordance rather than guide-sequence replication. **Not
mitigated:** no label makes a single-construct design answer a gene-level
question. That needs a screen with reagent-distinct constructs per pair.

## 3. Issues examined and found not to be problems

| Challenge | Verdict |
|---|---|
| **Are estimated interactions distinguishable from individual effects?** | Yes. The scenario with main effects of ±1.5 and no planted interaction gives a mean absolute estimate of 0.0011 and makes no calls over 12 seeds. The product column is structurally separate and the null preserves the main effects. |
| **Is the null appropriate?** | Yes, and the obvious wrong choice was explicitly rejected. §3.1 of the docs explains why the global-null permutation of `regression.py` is anti-conservative here. |
| **Is significance calibrated?** | On known truth, yes: type I 0.029–0.050, empirical FDR 0.000–0.052, CI coverage 0.947–0.960 across 18 scenarios and 12 seeds. On real data, partially — see P1-1 and P1-3. |
| **Do co-occurring perturbations bias the estimate?** | The `high_moi_background` scenario (six random background targets per cell) gives bias 0.0009 on planted genes and −0.0007 on null genes, with type I 0.049. |
| **Does guide burden confound?** | It can, it was measured, and it is now handled — see F-3. The sensitivity estimate is reported for every fitted pair. |
| **Does candidate selection bias inference?** | No. Selection uses co-occurrence, group sizes and conditioning only; the expression matrix is not read until after the candidate list is fixed. This is enforced by the call order in `run_genetic_interactions` and visible in the code. |
| **Is replication handled properly?** | The machinery is correct and tested; the datasets mostly lack replicates — see P1-2. |
| **Are the scalability claims supported?** | Yes, by measurement rather than assertion: a synthetic sweep over cells, genes, pairs and chunk size, plus the runtime and peak RSS of all four real runs recorded in their own `interaction_qc.csv` (38–456 s for the stage). |
| **Does the individual-effect machinery work in a high-MOI screen?** | Partly, and the qualifier is reported. On-target knockdown is recovered in both Yao samples (95.1 % / 95.9 % of own-gene effects negative, median log2FC −0.152 / −0.146), and the two samples agree at r = 0.82–0.87 on the effects each calls. But see P2-7: at whole-transcriptome scale that screen's call sets are largely indistinguishable from its own permutation null. |
| **Was the existing pipeline modified?** | Only additively. Output digests were regenerated from the base commit and from the branch in the same environment: every data table, `obs` and the file structure are identical; two lines of the Markdown report differ, both of them the new stage's entry in the module-status machinery. The three behavioural edits outside the new module (`io.load_data` accepting the adapter, three guide-UMI figures skipping when there are no UMIs, `ASSIGNMENT_MODES` as a single source) are each guarded or strictly additive. |
| **Does the presentation reflect the results?** | Every data panel is generated from a results file by `make_validation_figures.py`; the only hand-drawn panels are labelled "Schematic" or "Illustrative numbers" on the slide. |

---

## 4. Things a reviewer should push back on

1. **The call rate on Norman is high** — 19,964 significant (pair, gene)
   hypotheses out of 163,488, about 12 %. With 91,168 cells and a median of 249
   double-perturbation cells per pair the power is genuinely high, and Norman's
   screen was selected for transcription factors expected to interact, so a high
   rate is not by itself implausible. But P1-1 means the strongest *independent*
   check on that number is weaker than it looks, and the honest statement is that
   the rate is consistent with the design and the calibration evidence available,
   not that it has been independently confirmed.
2. **Norman is both the development dataset and a validation dataset.** No
   threshold was tuned on it — the defaults come from the synthetic study and
   from statistical argument — but the designed-mode path was exercised on it
   first. Wessels is the genuinely independent test and should carry the weight.
3. **One external dataset is one external dataset.** Cas13d in THP-1 is a real
   change of modality and cell type, but it is still a single screen with the
   same two-position library structure.
4. **The effect matrix is a wide table of numbers.** Nothing in the file format
   forces a reader to look at `feasibility` or `inference_level` first. A
   downstream consumer that joins on `(pair, gene)` and ignores the rest will
   over-claim.

---

## 5. P2 items (documentation and usability)

| # | Item |
|---|---|
| P2-1 | The repository's golden reference file is stale **on the base commit** in this environment (generated with Python 3.12 / pandas 3.0 / anndata 0.13 / scanpy 1.12 against 3.11 / 2.3 / 0.12 / 1.11 here). It was deliberately not regenerated. It should be regenerated by whoever owns the reference environment, in that environment. |
| P2-2 | There is no CI configuration in the repository at all, so nothing runs these 48 new tests automatically. |
| P2-3 | `significance_table: all` writes one row per (fitted pair, gene): 163,488 rows for Norman. The default is convenient for analysis and inconvenient for a 200-pair, 5,000-gene run; the size implication is documented but not enforced. |
| P2-4 | The `interpretation` and `limitations` text is repeated on every summary row. It travels with the numbers on purpose, at the cost of a repetitive column. |
| P2-6 | For an extremely strong departure the two-sided tail underflows and `pval` / `fdr` are written as exactly `0.0` (seen on Norman: CEBPE+SET on LST1, effect −1.149, SE 0.042). They should be read as "below double precision", i.e. < 1e-300. Flooring them is a one-line display change, deliberately **not** made after the settings were frozen, because the rule is that any change triggers a full re-run. |
| P2-7 | On the Yao screens at whole-transcriptome scale (`regression.genes: all`), the **pre-existing** membership regression's own permutation check reports an empirical FDR of 0.951 (guide-pooled) and 0.807 (conventional); with the narrower `modules` selection the same runs give 0.205 and 0.003. That is a property of that stage and that dataset, not of the new one, but it means the Y1 agreement figures are carried by the strongest effects and the transcriptome-wide call sets from this screen should not be treated as reliable. Worth raising with the owners of `regression.py`. |
| P2-5 | `perturbation strength` reports almost no effective targets on Norman, because that stage calls a target effective only at `log2FC < 0` and Norman is a **CRISPRa** screen. This is pre-existing and correct for its own purpose, but it makes the Norman report's section 3 look like a failure. Worth a note in that stage's documentation. |

---

## 6. Recommendation

**GO WITH MINOR CORRECTIONS.**

The estimator is unbiased and calibrated where truth is known, refuses what it
should refuse on three real screens of three different designs, runs through the
ordinary entry point, and leaves every existing output unchanged when disabled.

Before merge: nothing — no P0 is open.

Immediately after merge, in a follow-up: **P1-1** (control pairs from two
non-targeting guides in designed mode, with a full validation re-run) and
**P2-1** (regenerate the golden reference in its own environment).

What should **not** be claimed on this evidence: any biological mechanism for a
specific pair; replicate-level generality from Norman or Wessels; or that the
high-MOI interaction path has been validated on real data, which it has not,
because no real dataset had the coverage to exercise it.

---

## Addendum — 2026-12-22, after the Phase XIV seed correction

This audit is a **frozen record**: its numbers are those produced at the commit
it was written against, with the pre-correction bootstrap seeding, and they have
deliberately not been edited.

One defect found after it was written, **P1-6** (per-pair bootstrap seeds derived
from Python's per-process-salted `hash()`), is fixed in `dc77449`. Point
estimates, standard errors and intervals were never affected and are bit-identical
across the change; p-values, FDRs and call sets moved by the Monte Carlo error
that was always present. The call counts quoted above — 19,964 on Norman, 481 on
Wessels — are therefore one valid draw; the current run gives 19,912 and 477.

The pseudo-pair rejection rates quoted above (0.111 on Norman, 0.067 on Wessels)
are **not** false-positive rates, for the structural reason given in §P1-1, and
they are no longer quoted as calibration in the current deliverables. They do
still ship, as `negative_control_frac_p_below_0.05` in `interaction_qc.csv`
(current run: 0.1124 and 0.0681); the stage's own wording now states that the
number is a descriptive diagnostic rather than a null. An earlier version of this
addendum said the figures could not be regenerated from shipped outputs; that was
wrong — only the per-gene control p-values are unshipped.

Current numbers are in `GENETIC_INTERACTION_FINAL_REPORT.md`; the re-validation
evidence is in
`GeneticInteractionReview/validation/P14_SEED_CORRECTION_VALIDATION.md`.
