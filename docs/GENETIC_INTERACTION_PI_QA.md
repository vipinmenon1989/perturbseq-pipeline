# Anticipated questions — pairwise genetic interaction stage

Written for the discussion after the presentation. Each answer says plainly what
the evidence supports and where it stops.

---

## A. Is this actually new, or a rename of the membership regression?

**Q1. We already fit all targets jointly. Why is this not the same thing?**

The membership regression has one column per target and no product column. A
cell carrying A and B contributes `β_A + β_B` *by construction* — the model has
no parameter that can represent a joint response different from the sum. Any
non-additivity is absorbed into the residual, where it is indistinguishable from
noise. Adding the product column is not a cosmetic change: it adds the only
parameter that can carry the quantity of interest.

**Q2. Could you not just subtract the two single-gene effect vectors from the
double-gene effect vector?**

That is the estimator, when the four groups are balanced and there are no
covariates — the model reduces to exactly that contrast, and a test checks it
numerically. The model form buys three things the subtraction does not: adjusted
estimates when the groups differ in batch or depth composition, a standard error
and interval, and — in a high-MOI screen — adjustment for the other
perturbations the cells happen to carry.

**Q3. Why one model per pair rather than one global model with all product
terms?**

Identifiability and honesty. A global model forces every pair into one design
whose conditioning is dominated by the worst pair, and a pair with no
double-perturbation cells would still receive a (shrunk, meaningless) number. A
per-pair design lets each pair be judged on its own coverage and conditioning,
and refused on its own terms. The cost is linear in the number of pairs and the
designs are small.

---

## B. Statistics

**Q4. Why not use the existing permutation null?**

Because it is the wrong null. Shuffling membership across cells removes *every*
perturbation effect. An interaction test conditions on the main effects being
what they are; comparing against a null in which neither gene does anything
means a pair with strong individual effects and exactly zero interaction looks
significant. The null used here fits the reduced model — both main effects, the
co-occurring targets, the covariates, no product term — and re-weights its
residuals, so every main effect is preserved exactly and only the interaction is
nulled.

**Q5. You penalise some coefficients. A ridge coefficient has no valid t-test.**

Agreed, which is why the pair's own three columns are **unpenalised**. The ridge
applies only to the nuisance main effects of co-occurring targets, which are
never reported. And the p-value does not come from the OLS t-distribution
anyway: the resampling null calibrates the statistic, and the calibration factor
(`gc_lambda`) is reported per pair so you can see how far from nominal the
parametric reference was.

**Q6. Why calibrate rather than use an empirical p-value directly?**

An empirical p cannot go below `1 / (resamples + 1)`. With 200 resamples the
floor is 0.005, which caps the BH q-value of a genuinely strong hit at roughly
1/200 — so a real effect could never clear a stringent threshold no matter how
large it was. Calibrating the statistic and then using the parametric tail is
the same device `regression.py` already uses, which also keeps the two stages'
conventions consistent. The empirical FDR of the final call set is reported
separately.

**Q7. How do I know the test is calibrated and not just plausible?**

**On synthetic data only, and that distinction matters.** (i) Synthetic
scenarios with known truth: type I error 0.029–0.050 against a nominal 0.05 over
12 seeds, empirical FDR 0.000–0.052 at BH 0.05, 95 % interval coverage
0.947–0.960 — independently reproduced against the shipped code at 0.045–0.052
and 0.947–0.956. (ii) The scenario with strong main effects and exactly zero
interaction, the case that would break a naive null, makes essentially no calls.

**What is *not* available: calibration on real data.** An earlier draft of this
answer offered the negative-control pseudo-pairs — each real target paired with a
non-targeting guide — as a third line of evidence, on the grounds that they have
a main effect and no interaction by construction. **That is wrong in a designed
two-position library**, where carrying the NTC guide at position 2 *is* the event
"no second gene there", so the "X only" arm is made of cells carrying X and some
other gene. The contrast is a biological quantity, not a null, and its rejection
rate is not a false-positive rate. Neither public library contains a valid null
for a pair, so **real-data false-positive calibration is unmeasured** and no
substitute number is offered. See §G and P1-1.

What the real screens *do* supply is `gc_lambda` (Norman median 1.003, Wessels
1.000): the resampling null agrees with the parametric reference. That is a
weaker and different claim than a false-positive rate, and it is worth keeping
the two apart.

**Q8. Gaussian multipliers — why not the usual Rademacher signs?**

Because the pair-level statistic is a sum of squares. With Rademacher weights
`v² = 1` exactly, so the diagonal of that sum is identical in every resample and
the null distribution collapses; the omnibus p-value sat at its floor in about
half of true-null runs. This was found by the synthetic study, is documented,
and has its own regression test. Rademacher remains available for the gene-level
test, where the issue does not arise.

**Q9. HC3 rather than HC1?**

The product column of an unbalanced pair puts high leverage on the few
double-perturbation cells, exactly where HC1 underestimates. HC3 divides each
residual by `1 − h_i` before squaring. The point estimate is unchanged; the
interval is slightly wider and better covered.

**Q10. What is the multiple-testing family?**

By default, BH across **all (pair, gene) hypotheses of all fitted pairs**, stated
explicitly in `interaction_qc.csv`. A per-pair family is available but does not
control false calls across pairs, and the documentation says so. Gene-level and
pair-level significance are reported separately: a pair is not "interacting"
because one of a thousand genes passed, and the pair-level column is a separate
resampling omnibus with its own BH.

---

## C. Confounding and design

**Q11. Guide burden. A cell with two targets has more guides — are you not just
measuring that?**

This is the sharpest question and the answer has three parts.

1. It is measured, not assumed away: `corr(A·B, guide burden)` is reported per
   pair, and above `max_burden_collinearity` the pair is refused as `CONFOUNDED`.
2. Including the covariate changes the estimand to "the interaction at fixed
   guide burden", so every fitted pair is also estimated **without** it and the
   shift is reported per gene and summarised per pair.
3. The validation found that in a high-MOI design the burden column is ~94 %
   explained by the membership once the pair's co-occurring neighbours are in the
   model. Keeping it then adds no information and measurably degrades
   calibration — type I error 0.072 against a nominal 0.05, empirical FDR 0.25.
   Above a variance-inflation factor of 10 the column is now dropped, the drop is
   recorded per pair, and calibration returns to 0.047 / 0.036.

In a designed library where every cell carries the same number of guides —
Norman, where it is exactly two — burden is constant and is dropped
automatically.

**Q12. In a high-MOI screen the "A only" cells still carry other perturbations.
Is the contrast meaningful?**

It is meaningful but different, and the output says which. "A only" means
*carries A, not B*; the other perturbations present are adjusted for through the
main effects of the targets that actually co-occur with the pair, plus a burden
count for the rest. A target the pair never meets cannot confound it. The
reference group is "carries neither of these two", not "carries nothing", and
`interaction_qc.csv` records the reference definition that was used.

**Q13. Does selecting which pairs to test bias the results?**

No, by construction. Candidates are ranked by co-occurrence and filtered on
coverage and conditioning — quantities that never touch the expression matrix.
Because the selection is independent of the response, the tested set carries no
selection bias and no selective-inference correction is required. An explicit
`pairs:` list bypasses the ranking but not the feasibility check.

**Q14. What if a pair is simply missing from the output?**

Then it was refused, and `interaction_coverage.csv` holds the status and a
sentence saying why. It is deliberately **not** written into the effect matrix as
zero. Missing is not additive.

---

## D. Biology and interpretation

**Q15. Does a significant interaction mean the two gene products interact?**

No. It means the joint transcriptional response departs from the additive
prediction on the stated scale. That can arise from a physical complex, from
pathway redundancy, from a shared rate-limiting step, from saturation of the
measured response, or from different knockdown efficiencies of the two
constructs. The stage attaches that limitation sentence to every pair in the
summary table so it travels with the numbers.

**Q16. Is a negative departure "synergy"?**

Not on its own. Whether a departure is synergy, buffering, masking, epistasis or
rescue depends on the direction and size of the *individual* effects as well as
the departure. The per-gene table carries both main effects next to the
interaction so the pattern can be read; the pair-level label is deliberately
descriptive (`negative_departure`, `positive_departure`, `mixed_departure`) and
not mechanistic.

**Q17. Additivity on which scale?**

A choice, stated everywhere. The default is `log1p` of normalised counts, where
additivity means the joint fold change equals the product of the individual fold
changes. `response_scale: normalized` tests additivity of expression
differences, which is the scale of the familiar "100 / 80 / 70 / expected 50"
arithmetic. A pair can be additive on one scale and not the other; neither is
privileged, and the scale appears in every output row and on every figure axis.

**Q18. A pair has no significant genes. Are those two genes additive?**

That is not what the result says, and the stage will not say it. Non-significance
is not evidence of additivity. The confidence interval and the minimum detectable
effect are reported for exactly this reason: a pair with 30 double-perturbation
cells cannot detect a departure of 0.1, and the output lets you see that. If an
equivalence claim is wanted, it needs an explicit equivalence margin and a test
against it, which this stage does not do.

---

## E. Replication and generalisability

**Q19. Are lanes replicates?**

No, and this repository already says so in the dual-guide reporting code. There
is no default `replicate_key`. Where a study documents genuine biological
replicates — the Yao screens have `Run_1` and `Run_2` — the stage fits the model
inside each replicate and combines the per-replicate coefficients with a
one-sample t test; those rows are marked `inference_level: replicate`. Everything
else is `inference_level: cell`, flagged `within_screen_inference`, and reported
as `EXPLORATORY_ONLY`. Neither Norman nor Wessels has a documented biological
replicate, so neither produces a replicate-level claim.

**Q20. Does it generalise beyond the dataset it was developed on?**

The external test was Wessels 2023: a different perturbation modality (Cas13d,
RNA rather than DNA), a different cell type (THP-1), a different library format.
The implementation and every analysis setting were frozen at commit `7eccc7c`
before that dataset was analysed, and the commit is recorded. Nothing was tuned
on it. That is one external dataset, not a survey; the claim is that the method
ran unchanged and behaved consistently, not that it has been tested across all
designs.

**Q20b. If a pair comes from a single construct, are you measuring the genes or
the reagent?**

The reagent. This is the sharpest limitation in the work and it is now labelled
on every row as `interaction_scope`.

With one construct behind the A+B group, a construct-specific offset — an
off-target effect of that particular guide pair, a slot effect, a clone effect —
enters the four-group contrast through the *same column* as the interaction.
They are algebraically indistinguishable, and this is not a power problem: when
a construct offset of 0.25 is planted with a **true interaction of zero**, the
shipped estimator returns 0.252, calls it on 100 % of affected genes from 400
cells per group, and its standard error falls from 0.084 to 0.022 as cells
accumulate. Precision increases around the wrong quantity. The estimator is
behaving correctly; the design cannot answer the question.

**Norman is `CONSTRUCT_LEVEL` for 131 of 131 pairs.** Every double appears as
exactly one construct in one gene order. So the CEBPE+SET-type findings are
statements about those reagents, and a construct-independent gene-level claim is
not supported by this dataset. Resolving it needs a library that delivers each
pair with more than one reagent-distinct construct — not a threshold, a
different screen.

**Q20c. Wessels has two arrays per pair. Isn't that guide replication?**

No. All 126 two-construct pairs there are **position swaps**: the same two
guides with the slots exchanged. That is cross-position concordance, which
controls for slot but not for sequence. Independent guide-sequence replication
means distinct spacers against the same gene, and it is established in **none**
of the three datasets. In Wessels the deposited feature reference carries
capture barcodes rather than spacers, so guide sequence cannot be verified from
the deposited data at all. Six things are easy to conflate and the coverage
table now keeps them apart: construct-level estimate, gene-level evidence,
independent guide-sequence replication, cross-position concordance, technical
replication (lanes) and biological replication (`inference_level`).

**Q21. You used Norman for development. Is the validation circular?**

Partly, and the report says which parts. Norman drove no threshold and no model
choice — the defaults were set from the synthetic study and from statistical
reasoning before Norman was analysed — but it is the dataset the designed-mode
path was exercised on, so its results are described as biological validation on
the development dataset, not as an independent test. Wessels is the independent
test.

---

## F. Engineering

**Q22. What happens to our existing results?**

Nothing. The stage is off by default. With it off, every data table, every `obs`
column and the output file structure are byte-identical to the base commit —
verified by regenerating output digests from both commits in the same
environment. The only difference anywhere is two lines of the Markdown report:
the new stage's row in the module status table and its name in the
disabled-modules list, which is what every optional stage does.

**Q23. The golden reference test fails. Did you break it?**

It fails on the **base commit** too, before any change. The committed golden file
was generated with Python 3.12 / pandas 3.0 / anndata 0.13 / scanpy 1.12; the
environment here is 3.11 / 2.3 / 0.12 / 1.11. I did not regenerate it to make
anything pass — that would hide exactly the kind of change the file exists to
catch. Instead the digests were regenerated from both commits in this
environment and compared directly. That comparison is the backward-compatibility
evidence, and the stale golden file is recorded as a pre-existing issue.

**Q24. What does it cost to run?**

Linear in cells and in genes, with the design factorised once per pair and
reused across resamples. The measured runtime and peak memory of every real run
are in each run's `interaction_qc.csv` and summarised in the final report. The
candidate list is capped by configuration, so the quadratic growth of all-by-all
pairing cannot run away.

**Q25. How do I use a public dataset that ships calls instead of UMI counts?**

`guides.assignment_mode: precomputed_membership`. It takes the published
per-cell call as given and writes the same membership contract the high-MOI mode
writes, so every downstream stage runs unchanged. Nothing is re-thresholded, and
the UMI-derived columns are left `NaN` rather than filled with an invented
number, so a reader can tell which stages had real counts behind them. Three
worked converters are in `scripts/public_datasets/`.

---

**Q25b. If I re-run this next month, do I get the same numbers?**

Yes — everything, given the same `seed`. That was **not** true until recently,
and the defect is worth describing because of how it was found.

Point estimates, standard errors and confidence intervals were always
bit-identical across runs; this was checked by running the same commit twice on
Wessels and comparing all 121,694 hypotheses. But the per-pair bootstrap RNG was
seeded from `abs(hash((target_a, target_b, seed)))`, and Python randomises the
hash of strings **per process**, so `run.seed` did not control the resampling.
The two runs gave 475 and 469 calls, with 12 flipping — about 2 % of the call
set. The estimator was never in question; *provenance* was, because a number
quoted in a figure could not be regenerated.

It is fixed (P1-6, commit `dc77449`). Seeds now come from `compute.derive_seed`,
the SHA-256 derivation the rest of the repository already uses, keyed on the
configured seed and the two target names sorted so that A+B and B+A share a
draw. Because the fix moves every p-value, the whole validation was re-run
against it rather than assumed: every deterministic quantity came back identical
to the last digit, and every resampling-derived one moved by less than one Monte
Carlo standard error.

It is worth saying how this was found: not by the test suite.
`test_execution_is_deterministic` calls the stage twice in **one process**,
where `hash()` is stable for that process's lifetime, so it passes. The defect
only appears across processes, and only surfaced because the correction round
re-ran the whole pipeline from two separate checkouts and diffed the tables.

## G. The honest limits

* Pairwise only. Three-way and higher terms are out of scope here.
* The null is additivity on one chosen scale; there is no scale-free notion of a
  genetic interaction in this framework.
* Without biological replicates, inference is within-screen.
* Knockdown efficiency is not modelled: two targets with different knockdown
  strength can depart from additivity for that reason alone.
* The negative-control pseudo-pairs calibrate the *test*; they cannot validate
  the biological interpretation. In a **designed** two-position library they are
  not null by construction at all, so their rejection rate is not a
  false-positive rate.
* **Real-data false-positive calibration is unmeasured.** No valid null exists
  in either designed library — Norman fixes slot 2 to `NegCtrl0`, and Wessels'
  double-non-targeting combinations carry 7–28 cells. Calibration against known
  truth exists only on synthetic data. The two are reported separately and no
  substitute empirical number is offered.
* **A single-construct pair measures a reagent, not a gene pair.** Read
  `interaction_scope` before any biological claim.
* **The pair-level omnibus is uninformative when a design has very few
  resampling blocks** (fewer than 10; the stage says so in `pair_test_note`).
  Read the per-gene results there.
* One external dataset is one external dataset.
