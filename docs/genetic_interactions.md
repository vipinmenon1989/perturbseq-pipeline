# Pairwise genetic interaction analysis

`genetic_interactions.enabled: true` — optional, off by default. When it is off
the pipeline is byte-for-byte what it was before, apart from one row in the
module-status table.

---

## 1. The biological objective

Every other statistical stage in this pipeline answers *what does one
perturbation do*. Perturbation strength asks whether the target was knocked
down, cluster enrichment where its cells go, the membership regression what its
adjusted effect on each gene is. None of them can see what happens when two
perturbations meet.

That is the question a combinatorial screen is run to answer. Two genes in the
same pathway may be redundant, so losing either alone does little and losing
both is catastrophic. One may buffer the other, so the double looks like the
single. One may be epistatic to the other, so the double looks like one of
them. Each of these is a *departure from additivity*: the joint response is not
the sum of the individual responses. This stage quantifies that departure, per
gene, with a feasibility judgement and an uncertainty, and refuses the pairs it
cannot estimate.

## 2. Mathematical formulation

### 2.1 The contrast

For a pair of targets `(A, B)` and a downstream gene `g`, write `Y_S(g)` for the
expected response of cells whose perturbation state is `S`. The interaction is

```
I_AB(g) = [ Y_AB(g) - Y_A(g) ] - [ Y_B(g) - Y_ref(g) ]
        =   Y_AB(g) - Y_A(g) - Y_B(g) + Y_ref(g)
```

the difference between what B does in the presence of A and what B does on its
own. It is symmetric: swapping A and B gives the same number, which is why the
stage stores one row per unordered pair.

### 2.2 The model

`I_AB(g)` is estimated as the coefficient `beta_AB` of the product term in a
linear model fitted over the cells, one model per gene:

```
Y_cg = beta_0
     + beta_A  · 1[c carries A]
     + beta_B  · 1[c carries B]
     + beta_AB · 1[c carries A] · 1[c carries B]
     + covariates_c
     + e_cg
```

Model hierarchy is structural, not a convention: the product column is built
from the two membership vectors and is never added without them.

Covariates, each optional and each recorded in `interaction_qc.csv`:
`log(total_counts)` (depth), dummies for `batch_key`, and
`n_guides_assigned` (guide burden — see §7).

### 2.3 Response scale — read this before interpreting a sign

`Y` is **`layers['lognorm']`** by default: `log1p` of library-size-normalised
counts. On that scale `I_AB = 0` means the joint *fold change* is the product of
the two individual fold changes. This is multiplicative additivity on counts.

With `response_scale: normalized` the response is `expm1(lognorm)`, i.e.
normalised counts, and `I_AB = 0` means the joint *difference* is the sum of the
two individual differences. This is the scale on which the familiar arithmetic

| group | expression |
|---|---|
| neither | 100 |
| A only | 80 |
| B only | 70 |
| additive prediction | 80 + 70 − 100 = 50 |
| observed A+B | 20 |
| **interaction** | 20 − 50 = **−30** |

is the additive prediction.

**These are two different null hypotheses, not two estimates of one.** A pair can
be additive on one scale and not on the other, and neither scale is "the" truth.
The chosen scale appears in every output row (`response_scale`), in the report
and in the figure axes. Choose it deliberately and state it in any write-up.

### 2.4 Mode A — designed combinatorial screens (`method: designed`)

The four groups are experimental conditions. Cells are restricted to those four:
a cell carrying a *third* target belongs to a different condition and is
excluded. The reference group is the explicit negative control (cells carrying
only non-targeting guides) where one exists; `interaction_qc.csv` records which
definition was used.

### 2.5 Mode B — random high-MOI screens (`method: high_moi`)

Here "A only" means *carries A, not B*; other perturbations may be present and
usually are. The model therefore extends the design of
[`regression.py`](high_moi_assignment.md) rather than replacing it:

* the focal pair's three columns (`A`, `B`, `A·B`) are **unpenalised**, so the
  reported coefficient is not shrunk and its standard error is the usual one;
* every target that actually co-occurs with the pair in at least
  `nuisance_min_cooccurrence` cells enters as a **ridge-penalised** main effect
  (up to `max_nuisance_targets`), so the estimate is adjusted for the company
  the pair keeps;
* everything else the cell carries enters as a single burden count, so a cell
  with many unmodelled perturbations is not treated like a reference cell.

Targets a pair never meets cannot confound it, and carrying all of them would
make every pair's design as wide as the whole screen.

### 2.6 `method: auto`

| Situation | Resolution |
|---|---|
| `guides.assignment_mode` is `dual_guide_pair` / `pair` | `designed` |
| at most two targets in any cell | `designed` |
| `high_moi` assignment with more than two targets in some cell | `high_moi` |
| anything else | **raises**, asking for an explicit `method` |

Auto never guesses silently; the rule it applied is written to the log and to
`interaction_qc.csv`.

## 3. Inference

### 3.1 Why the existing permutation null is not reused

`regression.py` tests a main effect against a **global null** built by shuffling
the membership rows across cells. That null removes *every* perturbation effect.
Used for an interaction it would be badly anti-conservative: a pair with large,
real individual effects and exactly zero interaction would be compared against a
null in which neither target does anything, and the real main effects alone
would push the statistic past it.

### 3.2 The restricted null that is used

The null must keep the main effects and remove only the interaction:

1. fit the **reduced** model — main effects, nuisance targets and covariates,
   no product term — giving fitted values `Y0` and residuals `r`;
2. build resampled responses `Y* = Y0 + r · v` where `v` is a mean-zero,
   unit-variance multiplier drawn **once per resampling block** (a wild
   bootstrap under H0);
3. refit the full model on each `Y*` and collect the product-term statistic.

Every main effect is preserved exactly; only the interaction is nulled.

Because the design matrix does not change across resamples, it is factorised
once and the per-block sums are formed once, so a resample costs one small
matrix product rather than a refit. This is what makes a few hundred resamples
per pair affordable.

**Multipliers are Gaussian by default.** With Rademacher signs every `v² = 1`
exactly, which leaves the diagonal of a sum-of-squares statistic identical in
every resample; the pair-level null then has almost no variance and its p-value
sits at its floor about half the time under a true null. This was observed
during development and is why `resample_weights: gaussian` is the default;
`rademacher` remains available for the gene-level test.

### 3.3 From the null to a p-value

A purely empirical p-value cannot go below `1 / (n_resamples + 1)`, which would
cap the BH q-value of a real hit. So, exactly as the membership regression does,
the resampling **calibrates** the statistic instead of replacing its
distribution:

```
lambda = max(1, median(null t²) / median(t² under the model null))
p      = 2 · sf(|t| / sqrt(lambda), residual df)
```

`lambda` is reported per pair as `gc_lambda`. The same calls made on each
resampled data set give the empirical FDR of the call set
(`empirical_fdr_of_calls`).

Standard errors and confidence intervals are heteroscedasticity-robust (HC1),
optionally clustered on `se_cluster_key`.

### 3.3a The bootstrap seed, and why it is derived the way it is

A reported p-value has to be regenerable, so the resampling draw must be a
function of the pair and the configured seed, and of nothing else. Each pair
gets its own stream:

```
base       = genetic_interactions.seed, or run.seed when that is unset
identifier = "|".join(sorted((target_a, target_b)))
seed       = int(sha256(f"{base}_{identifier}").hexdigest()[:8], 16) % (2**31 - 1)
```

This reuses `compute.derive_seed`, the derivation the rest of the repository
already uses for the same purpose.

**Python's built-in `hash()` must not be used here.** String hashing is salted
per process (PEP 456), so a seed derived from it changes on every run and
`run.seed` controls nothing. That was a real defect in this stage (P1-6): point
estimates and standard errors were unaffected, but p-values, FDRs and the call
set moved between runs of identical code — on Wessels, 12 of 475 calls. It is
fixed, and `tests/test_genetic_interactions_reproducibility.py` pins it by
running the stage in **separate processes**, including under several
`PYTHONHASHSEED` values. An in-process determinism test cannot catch this class
of bug, because the salt is fixed for a process's lifetime.

The identifier is sorted so that A+B and B+A derive the same seed: they are one
hypothesis, so pair-order invariance has to cover the resampling and not only
the point estimate.

Changing `seed` changes the draw and therefore the Monte Carlo realisation of
every p-value, by an amount of order `sqrt(p(1-p)/n_resamples)`. It does not
change the estimates, the intervals, or the null distribution being sampled.

### 3.4 Replicate-level inference

When `replicate_key` names an obs column with at least `min_replicates` levels in
which **all four groups** are populated, the same model is fitted inside each
replicate and the per-replicate interaction coefficients are combined with a
one-sample t test on `n_replicates − 1` degrees of freedom. Those rows carry
`inference_level: replicate`.

Everything else carries `inference_level: cell`: the cells are the units, the
evidence is **within-screen**, and it does not license a claim about a new
experiment. Lanes are not replicates; `replicate_key` has no default for that
reason.

### 3.5 Multiple testing

`fdr_scope: global` (default) applies BH across **all (pair, gene) hypotheses of
all fitted pairs** — the family is stated in `interaction_qc.csv`.
`fdr_scope: pair` applies BH within each pair and does **not** control false
calls across pairs.

Gene-level and pair-level significance are different claims and are reported
separately. A pair is not "an interacting pair" because one of two thousand
genes passed; `interaction_summary.csv` carries a separate pair-level
`pair_pvalue_resample` (a resampling omnibus over the genes) with its own BH
column. When the number of resampling blocks is small — a handful of replicates
— that omnibus is coarse and conservative, and `pair_test_note` says so.

How coarse is worth seeing concretely. With 4 blocks the attainable two-sided
p-values are `(1 + k)/201`, so the statistic steps through 0.0498, 0.0547,
0.0746 and cannot land between them; a design in that regime can sit on the
0.05 boundary and be moved across it by the resampling draw alone. In the
`biological_replicates` validation scenario that is exactly what happened: 9 of
12 datasets sat at 0.0498 and 3 at 0.0547 before the seed correction, and all 12
sit at 0.0746 after it, taking the fraction of pairs with pair-level p ≤ 0.05
from 0.75 to 0.00 while per-gene power stayed at 1.000. (All 12 land on the same
value because the seed depends on the pair and the configured seed, not on the
dataset, so a scenario's datasets share one multiplier matrix — immaterial at
190+ blocks, decisive at 4.) **On such designs read the per-gene results, not the
omnibus.**

## 4. Feasibility and refusal

Every candidate pair is classified **from the design alone, before any
expression value is read**. The status, the group counts and the reason go into
`interaction_coverage.csv`.

| Status | Meaning |
|---|---|
| `TESTABLE` | enough coverage, identifiable, and replicate-level inference available (or not required) |
| `EXPLORATORY_ONLY` | fitted, but the evidence is within-screen: no usable biological replicate structure |
| `INSUFFICIENT_COVERAGE` | a group is below its minimum cell count |
| `NOT_IDENTIFIABLE` | an empty group, near-perfect co-occurrence, or a rank-deficient / ill-conditioned design |
| `CONFOUNDED` | the product term is not separable from batch or from guide burden |
| `NO_VALID_REFERENCE` | too few cells carrying neither target |
| `NOT_SUPPORTED` | outside the estimand: the same target twice, a control pseudo-target, an order above two |

Three rules follow from this and are enforced:

* **A refused pair is absent from the effect matrix.** It is never written as a
  zero interaction. Missing is not additive.
* **A ridge penalty is never used to make a non-identifiable pair finite.** The
  collinearity and conditioning checks run before the fit, and the focal three
  columns are never dropped to resolve a rank deficiency — a redundant *nuisance*
  column is dropped and the drop is logged, but if the focal columns themselves
  are dependent the pair is refused.
* **A non-significant interaction is not evidence of additivity.** Confidence
  intervals and a minimum detectable effect are reported so the absence of a
  call can be read for what it is. If equivalence to additivity is to be
  claimed, an explicit equivalence margin and a test against it are required;
  this stage does not make that claim.

### Candidate selection

Candidates come from co-occurrence and the design only — never from the
expression outcome — so the tested set is independent of the response and no
selective-inference correction is needed. Pairs are ranked by how often the two
targets are seen together and capped at `max_pairs`; `candidate_min_cooccurrence`
is deliberately below `min_cells_joint` so that under-covered pairs are
*reported as refused* rather than silently never considered. An explicit
`pairs:` list bypasses the ranking but not the feasibility check.

## 5. Required inputs

| Requirement | Where it comes from |
|---|---|
| a cells x targets assignment | `obsm['perturbation_membership']` + `uns['membership_targets']` (`high_moi` or `precomputed_membership`), else the dual-guide slot targets, else `obs['target_gene']` |
| normalised expression | `layers['lognorm']` (written by the clustering stage) |
| `obs['total_counts']` | QC stage, when `depth_covariate` is on |
| `obs[batch_key]` | optional; `lane_id` by default |
| `obs[replicate_key]` | optional; no default |
| negative-control guides | `uns['membership_ntc_guides']` + `obsm['guide_membership']`, for the negative-control pseudo-pairs |

A `single_guide` object has one target per cell, so no pair can co-occur; the
stage says so and stops rather than inventing a pairing.

### Published assignments without UMI counts

Public Perturb-seq data usually ship a *call*, not guide UMIs.
`guides.assignment_mode: precomputed_membership` takes that call as given and
writes the same membership contract the high-MOI mode writes. Nothing is
re-thresholded; the UMI-derived `obs` columns are left `NaN` rather than filled
with an invented number, and `obs['guide_assignment_mode']` records the adapter
so a reader can tell which stages had real counts behind them. See
`scripts/public_datasets/` for three worked converters.

## 6. Statistical assumptions

1. **Linearity and additivity of the covariates** on the chosen response scale.
2. **Independent cells**, conditional on the covariates. When a replicate key is
   given the resampling blocks are the replicates, which preserves within-replicate
   correlation; otherwise blocks are an arbitrary partition and cells are assumed
   independent.
3. **The reference group is a valid baseline** for both targets. In a designed
   screen that is the explicit double-control; in high-MOI it is "carries neither
   of these two", which still carries other perturbations.
4. **Membership is correct.** A mis-assigned cell is a measurement error in the
   design matrix, and the stage cannot detect it.
5. **Candidate selection is outcome-independent**, which the implementation
   enforces.

## 7. Guide burden: a sensitivity analysis, not an assumption

A cell carrying two targets carries, other things equal, more guides than a cell
carrying one. So `n_guides_assigned` is associated with the product term *by
construction*. Including it changes what is estimated — the interaction *at
fixed guide burden* — and excluding it risks attributing a generic burden
response to the pair. Neither choice is automatically right.

The stage therefore:

* reports `corr(A·B, n_guides)` per pair (`burden_corr`), and refuses the pair as
  `CONFOUNDED` above `max_burden_collinearity`;
* estimates every fitted pair **with and without** the burden covariate and
  writes `effect_without_guide_burden` per gene plus the maximum shift per pair,
  flagging `burden_sensitive` above `burden_shift_warn`;
* summarises the shift across pairs in `interaction_qc.csv`.

In a designed library where every cell carries the same number of guides, burden
is constant and is dropped automatically — the ideal case.

## 8. Configuration

```yaml
genetic_interactions:
  enabled: false
  method: auto              # auto | designed | high_moi
  max_order: 2              # only pairwise is implemented
  fdr_alpha: 0.05
  ci_alpha: 0.05
  response_scale: lognorm   # lognorm | normalized
  genes: modules            # modules | hvg | all
  pairs: null               # explicit [[A, B], ...]; still feasibility-checked
  max_pairs: 200
  candidate_min_cooccurrence: 1

  min_cells_single: 25
  min_cells_joint: 25
  min_cells_reference: 50
  min_residual_df: 20
  max_pair_collinearity: 0.9
  max_condition_number: 1.0e6
  max_burden_collinearity: 0.9

  replicate_key: null
  min_replicates: 2
  require_replicates: false
  min_cells_single_replicate: 10
  min_cells_joint_replicate: 10

  batch_key: lane_id
  depth_covariate: true
  n_guides_covariate: true
  burden_sensitivity: true
  burden_shift_warn: 0.1
  ridge_alpha: 1.0
  nuisance_min_cooccurrence: 10
  max_nuisance_targets: 50
  se_cluster_key: null

  inference: auto           # auto | replicate | resample
  n_resamples: 200
  n_resample_blocks: 200
  min_resample_blocks: 10
  resample_weights: gaussian
  fdr_scope: global         # global | pair
  min_abs_effect: 0.0
  significance_table: all   # all | significant_only

  negative_control_pairs: true
  max_control_pairs: 20
  seed: null                # defaults to run.seed
```

Where each default comes from:

| Option | Default | Basis |
|---|---|---|
| `min_cells_single`, `min_cells_joint` | 25 | below ~25 cells a pseudobulk group mean of a sparse gene is dominated by sampling noise; the joint group is the scarcest of the four and carries the contrast |
| `min_cells_reference` | 50 | the reference enters all three contrasts, so it is held to a higher bar |
| `max_pair_collinearity` | 0.9 | leaves the shared-variance fraction below ~80 % |
| `max_condition_number` | 1e6 | a decade of headroom below double-precision loss for a design of this size |
| `max_burden_collinearity` | 0.9 | same reasoning as the pair collinearity |
| `n_resamples` | 200 | enough null values per gene for a stable `lambda` and a pair-level p-value with 0.005 resolution |
| `n_resample_blocks` | 200 | more blocks bring the block variance estimate closer to the cell-level one and give the omnibus more degrees of freedom; the cost is linear |
| `ridge_alpha` | 1.0 | matches `regression.ridge_alpha`; it applies only to nuisance main effects |
| `max_nuisance_targets` | 50 | keeps the per-pair design small enough to factorise per pair |
| `max_pairs` | 200 | all-by-all is quadratic in targets |

## 9. Outputs

| File | One row per | Key columns |
|---|---|---|
| `tables/interaction_coverage.csv` | candidate pair | group counts, replicate / batch / guide representation, `n_constructs_ab`, `interaction_scope`, `phi_ab`, `burden_corr`, `condition_number`, `design_rank`, `feasibility`, `reason`, `fitted` |
| `tables/interaction_effect_matrix.csv` | fitted pair x gene | the interaction effect on `response_scale` |
| `tables/interaction_significance.csv` | (fitted pair, gene) | effect, SE, CI, p, BH q, `inference_method`, `inference_level`, the four group means, the additive prediction, `effect_without_guide_burden`, flags |
| `tables/interaction_summary.csv` | fitted pair | magnitude, significant up/down counts, `pair_pvalue_resample` + BH, `gc_lambda`, `empirical_fdr_of_calls`, `median_minimum_detectable_effect`, `pattern`, `interpretation`, `limitations` |
| `tables/interaction_qc.csv` | metric | design, calibration, negative-control behaviour, burden sensitivity, runtime, peak memory, model-fit failures |

Figures (`figures/genetic_interactions/`): feasibility bar, effect heatmap,
volcano, observed-vs-additive panels, negative-control calibration curve,
coverage scatter.

### Reading the result

`pattern` is a description of the called genes, not a mechanism:

* `no_detected_departure_from_additivity` — nothing was called. Read the CI and
  the minimum detectable effect before concluding anything.
* `negative_departure` / `positive_departure` — the joint response is below /
  above the additive prediction on the called genes.
* `mixed_departure` — both directions; the pair has no single interaction sign.

**Do not translate a sign into "synergy" or "antagonism" on its own.** Those
words describe a relationship between the departure and the *direction and size
of the individual effects*, which are in the per-gene table. And a statistical
interaction is not a physical interaction: it is not evidence of a protein
complex, a direct regulatory link, or a causal mechanism.

### What the estimate is about: `interaction_scope`

A pair can be estimated precisely and still license no statement about the *gene
pair*. How far a number generalises is a property of the design, not of the fit,
so `tables/interaction_coverage.csv` carries an explicit qualifier.

| `interaction_scope` | When | What it licenses |
|---|---|---|
| `CONSTRUCT_LEVEL` | designed mode; exactly one construct delivers A+B | A statement about **that construct**. Not about the gene pair. |
| `CONSTRUCT_REPLICATED` | designed mode; two or more distinct constructs deliver A+B | A construct offset is no longer collinear with the interaction. Gene-level reading needs **concordance across those constructs**, which you must check. |
| `INDEPENDENT_COOCCURRENCE` | high-MOI mode | A and B meet through independently delivered guides, so no one construct is confounded with the pair. |
| `NOT_SEPARABLE` | pair not fitted, or no construct annotation | Unanswered. Do not assume either way. |

**Why one construct is a hard boundary.** With a single construct behind the
A+B group, a construct-specific offset — an off-target effect of that particular
guide pair, a slot effect, a clone effect — enters the four-group contrast
through the *same column* as the interaction. The two are algebraically
indistinguishable: no amount of data separates them, and the standard error
shrinks around the wrong quantity as cells accumulate. The one/many boundary is
therefore identifiability, not a quality threshold, and no other count is used.

**`CONSTRUCT_REPLICATED` is not guide-sequence replication.** The label counts
*distinct constructs*; it says nothing about what differs between them. Two
constructs that swap the same two spacers between position 1 and position 2 are
counted here, and that is **cross-position concordance**, not independent
guide-sequence replication. Only the library annotation can tell the two apart,
and the pipeline does not have it. Six different things are easy to conflate:

* **Construct-level estimate** — the effect of one specific reagent.
* **Gene-level evidence** — concordance across constructs that differ in reagent.
* **Independent guide-sequence replication** — distinct spacers against the same
  gene. Requires a library annotation mapping construct → spacer.
* **Cross-position concordance** — the same spacers in swapped slots. Controls
  for slot, not for sequence.
* **Technical replication** — the same library across lanes or captures. This is
  the `lane` / batch axis, not this column.
* **Biological replication** — independent transductions or donors. This is the
  `replicate` axis, and it is what `inference_level` reports.

**A label is never inferred from a label.** `n_constructs_ab` counts distinct
values of `pair_assignment`, or of `guide_id` when the former is absent. If a
value seen on the A+B cells also appears on a single-target arm, it is naming a
*guide* rather than the construct that delivers the pair; counting those would
manufacture replication that is not there, so the scope is reported as
`NOT_SEPARABLE` instead.

**In the validation datasets.** Norman 2019: **131 of 131** fitted gene pairs are
`CONSTRUCT_LEVEL` — every double appears as exactly one construct, in one gene
order, so none of those estimates is construct-independent evidence about the
gene pair. Wessels 2023: 126 `CONSTRUCT_REPLICATED` and 16 `CONSTRUCT_LEVEL`,
but every one of the two-construct pairs is a **position swap** of the same
array, so they give cross-position concordance and not guide-sequence
replication.

## 10. Limitations

* Pairwise only. Three-way and higher terms are deliberately out of scope.
* The null is additivity on one chosen scale. There is no scale-free notion of a
  genetic interaction here.
* Without biological replicates, inference is within-screen. Most published
  Perturb-seq screens, including two of the three validation datasets, have none.
* The reference group in high-MOI mode still carries other perturbations.
* Non-significance is not additivity.
* The negative-control pseudo-pairs calibrate the *test*; they cannot validate
  the biological interpretation. In a **designed** two-position library they are
  not even a valid null — see §4 of `GENETIC_INTERACTION_FINAL_REPORT.md`. Real-data
  false-positive calibration is **unmeasured** in the three validation datasets.
* A single-construct pair is a statement about a reagent, not about a gene pair.
  Read `interaction_scope` before any biological claim; 131 of 131 Norman pairs
  are `CONSTRUCT_LEVEL`.
* Knockdown efficiency is not modelled: a pair whose two targets differ in
  knockdown strength can depart from additivity for that reason alone.
* The resampling is a Monte Carlo procedure: at `n_resamples: 200` a p-value
  carries a Monte Carlo error of order `sqrt(p(1-p)/200)`. It is reproducible —
  the draw is a deterministic function of the pair and the configured seed
  (§3.3a) — but changing `seed` moves it, and two different seeds are two
  equally valid realisations rather than a disagreement.
* For a very strong departure the two-sided tail underflows and `pval` / `fdr`
  are written as exactly `0.0`. Read those as "below double precision"
  (< 1e-300), not as a literal zero.

## 11. Reproducible examples

Two shipped configurations:

* `config/example_genetic_interactions_designed.yaml` — Norman et al. 2019
  (GSE133344), a designed four-group CRISPRa screen.
* `config/example_genetic_interactions_high_moi.yaml` — Yao et al. 2024
  guide-pooled CRISPRi (GSM6858450), a random high-MOI screen with two
  biological replicates.

Both run through the ordinary entry point:

```bash
perturbseq-pipeline run -c config/example_genetic_interactions_designed.yaml
```

The data are not redistributed here. Fetch and convert them with:

```bash
bash scripts/public_datasets/download_datasets.sh norman
python scripts/public_datasets/convert_norman2019.py \
    --raw  <workspace>/raw/norman2019 \
    --out  <workspace>/processed/norman2019.h5ad \
    --manifest <workspace>/manifests/norman2019_provenance.json
```

Each converter writes a provenance manifest (URLs, byte sizes, SHA-256,
download date, matrix dimensions, cell and gene counts before and after
filtering, control definition, burden distributions, licence).

A small end-to-end demonstration that needs no download is in
`notebooks/genetic_interactions_demo.ipynb`.
