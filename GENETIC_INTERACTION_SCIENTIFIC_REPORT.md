# Pairwise genetic interactions in Perturb-seq: what the pipeline now asks, and what the answer means

A reader's report. It assumes no knowledge of the implementation, and it is
written to be checkable: every number in it comes from a file named in §8.

> **Note on provenance.** A prompt file named
> `High_MOI_Genetic_Interaction_Scientific_Report_Claude_Prompt.md` was
> referenced as the specification for this document but was never supplied and
> does not exist on this filesystem. This report was therefore written to the
> brief's description — the original pipeline, the existing high-MOI
> functionality, the new interaction analysis, and the biological questions the
> extension enables — prioritising biological understanding, simplicity and
> scientific accuracy. If the missing prompt asked for something different, say
> so and it will be rewritten.

---

## 1. The question the pipeline could not previously ask

Every analysis stage in this pipeline, from differential expression through the
PS score, lochNESS, energy distance and the module analysis, asks a question of
the form: **what does perturbing gene A do to the transcriptome?** The answer is
a vector of effects, one per downstream gene, relative to control cells.

That question is complete for a single-gene screen. It is incomplete the moment
a cell carries two perturbations, because two genes acting on the same process
need not act independently. The biology that matters most — redundancy, epistasis,
buffering, synthetic interaction — lives precisely in the gap between what two
perturbations do separately and what they do together.

Before this extension, a Perturb-seq run containing double perturbations could
report each target's individual effect, and nothing about the pair as a pair.

## 2. What was already there: the high-MOI membership regression

An earlier extension taught the pipeline to handle **high multiplicity of
infection** — screens where a cell receives several guides at once, by design or
by accident.

The idea is a membership matrix: for each cell, which targets does it carry?
A joint regression then fits every target's effect simultaneously,

```
expression(gene) ~ 1 + membership(all targets) + guide burden + depth + lane
```

so that a cell carrying A and B contributes to the estimate for A *and* the
estimate for B, with each target's effect adjusted for the others present. This
is what makes high-MOI data usable at all: without it, a cell carrying four
guides would have to be assigned to one target and the rest discarded.

This machinery works. On the Yao 2024 screen the pipeline recovers on-target
knockdown in **95.1 %** of 533 targets measured in the guide-pooled sample
(median log2 fold change −0.152) and **95.9 %** in the conventional sample
(−0.146), and the two samples agree at r = 0.82–0.87 on the effects each calls.

But it still answers the §1 question, one target at a time. The membership model
gives each target a main effect. It has no term for *the pair*.

## 3. What the new stage adds

One term, and the discipline that goes with it.

For a pair (A, B) and each downstream gene *g*, the stage estimates

```
I = [ Y(A and B) − Y(A alone) ] − [ Y(B alone) − Y(reference) ]
  =   Y(A and B) − Y(A) − Y(B) + Y(reference)
```

the **departure from additivity**: how much the double differs from what the two
singles predict. It is estimated as the coefficient of a product term in a model
that also carries both main effects, the covariates, and — in a high-MOI screen —
the main effects of whichever other targets co-occur with the pair.

Three properties make this a statistical statement rather than a table of
numbers.

**The scale is stated.** On the default `lognorm` response, "additive" means
*multiplicative in fold change*: if A halves a gene and B halves it, additivity
predicts a quarter. On the `normalized` response, "additive" means additive in
expression differences: 100 → 80 under A, 100 → 70 under B, additivity predicts
50. These are different hypotheses about the same biology, and a departure from
one is not a departure from the other. Every output row records which was used.
Across both designed screens, on the genes actually called, the *sign* of the
effect agrees between scales (0.998 on Norman, 1.000 on Wessels) while the
magnitudes do not (Pearson 0.30 and 0.67; 0.28 and 0.51 over all genes) — which
is the expected behaviour, not a problem.

**The null keeps the individual effects.** The obvious null — shuffle the
perturbation labels — removes *all* perturbation effect, so a pair with two
strong individual effects and no interaction whatever would look dramatically
"interacting". Instead the stage fits the reduced model without the product
term, and re-weights its residuals to build a null in which A and B still act,
and only their interaction is absent. This is the difference between asking
"does anything happen here?" and asking "is what happens more than the sum of
its parts?".

**It refuses.** Before any expression value is read, every candidate pair is
classified from the design alone: `TESTABLE`, `EXPLORATORY_ONLY`,
`INSUFFICIENT_COVERAGE`, `NOT_IDENTIFIABLE`, `CONFOUNDED`, `NO_VALID_REFERENCE`,
`NOT_SUPPORTED`. A refused pair is **absent** from the results, never written as
a zero interaction. This matters more than it sounds: a zero and a refusal look
identical in a heatmap and mean opposite things.

## 4. The biological questions this enables

**Is the pair redundant?** Two genes in the same complex or pathway often buffer
each other: losing one is tolerated, losing both is not. That shows up as a
departure from additivity in a specific direction, on the genes the pathway
controls.

On Wessels 2023 — an independent screen, a different modality, frozen settings —
the strongest departures are **within-complex pairs**: MED16+MED24, MED22+MED24,
MED19+MED24, MED14+MED22 (Mediator) and SUPT5H+SUPT6H, SUPT16H+SUPT5H
(elongation/FACT). That is where redundancy should be, and the method was not
tuned on that dataset.

**Does one gene mask the other?** When the double resembles one single rather
than the sum, the masking gene is epistatic to the other — classical ordering
evidence, now available per downstream gene rather than per phenotype.

**Which downstream genes carry the interaction?** This is the part a bulk
screen cannot give. The stage returns the interaction per gene, so a pair can be
additive across most of the transcriptome and strongly non-additive on one
programme. On Norman 2019, 19,912 of 163,488 (pair, gene) hypotheses are called
at BH 0.05 — 12 %, concentrated rather than diffuse.

**Which pairs are worth a follow-up experiment?** The refusal framework and the
minimum detectable effect answer the design question directly: on Norman the
median MDE is 0.127, on Wessels 0.277, and on Yao no pair is estimable at all.
That is a number to take into a screen-design meeting.

## 5. What it does not license you to say

This is the part a reader should carry away most firmly.

**It is not a physical interaction.** A statistical departure from additivity
says the joint response differs from the additive prediction. It does not say
the proteins touch, that one regulates the other, or that any mechanism is
shared.

**On these datasets it is a statement about a reagent, not a gene pair.** If a
pair is delivered by exactly one construct, any construct-specific effect —
an off-target, a cassette-position effect, a cloning artefact — enters the
contrast through the *same arithmetic* as the interaction, and no estimator on a
four-group design can separate them. This is structural, not a shortcoming of
the method, and it was measured: with a construct offset of 0.25 and no true
interaction, the stage recovers "an interaction" of 0.252 and calls 100 % of the
affected genes. Every pair therefore carries an `interaction_scope` label.
**On Norman, 131 of 131 pairs are `CONSTRUCT_LEVEL`.** On Wessels, 126 of 142
are `CONSTRUCT_REPLICATED` — but all of those are *position swaps of the same
array*, which is cross-position concordance, not independent guide-sequence
replication. **No dataset here establishes independent guide-sequence
replication.** That is a property of the public data, not of the method.

**Non-significant is not additive.** A pair that produces no call may be
additive, or may be underpowered. The minimum detectable effect distinguishes
these, and it is reported per pair.

**Real-data false-positive calibration is unmeasured.** Calibration against
known truth exists only on synthetic data, where it is good (Type I 0.029–0.050
against nominal 0.05, CI coverage 0.947–0.960 over 18 scenarios × 12 seeds).
Neither designed library contains a valid negative control *for a pair*: Norman
fixes the second slot to a fixed non-targeting guide, so two distinct controls
never co-occur, and Wessels' double-non-targeting combinations carry 7–28 cells.
A rate computed from target-plus-control pseudo-pairs is **not** a false-positive
rate — in such a library, carrying the control guide at position 2 *is* the event
"no second gene there", so the contrast measures a biological quantity. Synthetic
calibration and real-data calibration are different claims and must not be
conflated.

## 6. What the three public screens each established

| Screen | Design | What it shows | What it cannot show |
|---|---|---|---|
| **Norman 2019** (GSE133344, CRISPRa, K562) | 105 singles, 131 doubles, 9,700 double-control cells | The estimator works end-to-end on a real designed library: 131/131 fitted, calibration factor median 1.003, strongest pairs are the myeloid/erythroid TF combinations the screen was built around | Gene-level attribution — one construct per pair. Also the development dataset, so it is not independent evidence |
| **Yao 2024** (GSE221321, high-MOI) | 600 targets, mean 2.5 per cell | That **refusal works on real data**: of 59,839 co-occurring target pairs the most frequent appears in 8 cells; all 200 candidates refused, zero numbers returned. Separately, the existing membership regression recovers individual knockdown well | Anything about interactions. Not one pair is estimable |
| **Wessels 2023** (GSE213957, different modality and cell type) | 28 singles, 158 doubles | Independent external behaviour at frozen settings: 142/158 fitted, 16 refused for coverage, 100 pairs with calls and 42 with none, and the strongest results are within-complex | Independent guide-sequence replication; the deposited files carry capture barcodes, not spacers |

The honest summary: **the method is validated; the biology is suggestive.**
Norman is where it was developed, Wessels is one external dataset, and Yao
contributes a refusal rather than a result.

## 7. Practical notes

The stage is **off by default** and changes nothing when off — with it disabled,
every data output is byte-identical to the base commit in the same environment,
and the only difference anywhere is a `disabled` row in the report's module
status table.

Results are **reproducible**: the resampling draw is a deterministic function of
the configured seed and the pair, so a reported p-value can be regenerated in
another process on another day. (This was not true until recently; the defect and
its fix are documented as P1-6.)

Cost is linear in cells and in genes: stage 5c took 502 s on Norman's 91,147
cells × 1,248 genes × 131 pairs.

## 8. Where every number here comes from

| Claim | Source |
|---|---|
| Synthetic calibration, power, bias, refusal | `GeneticInteractionValidation/results/synthetic/synthetic_summary.csv` |
| Norman results | `GeneticInteractionValidation/results/norman2019/tables/` |
| Wessels results | `GeneticInteractionValidation/results/wessels2023_thp1/tables/` |
| Yao coverage and refusal | `GeneticInteractionValidation/results/yao2024_*/tables/interaction_coverage.csv` |
| Yao individual-effect benchmark | `GeneticInteractionValidation/results/yao2024_benchmark/yao_benchmark_summary.json` |
| Scale and split-half robustness | `GeneticInteractionValidation/results/*_robustness/robustness_summary.json` |
| Construct-offset experiment | `GeneticInteractionReview/validation/p14_construct_confounding.csv` |
| Full methodological audit | `GENETIC_INTERACTION_INDEPENDENT_AUDIT.md` |
| Verdict, criteria, limitations | `GENETIC_INTERACTION_FINAL_REPORT.md` |

Method detail: [`docs/genetic_interactions.md`](docs/genetic_interactions.md).
Worked demonstration needing no download:
[`notebooks/genetic_interactions_demo.ipynb`](notebooks/genetic_interactions_demo.ipynb).
