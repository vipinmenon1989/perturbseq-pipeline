#!/usr/bin/env python
"""Build the PI presentation (16:9 PPTX + matching PDF) from the validation results.

One slide specification drives both files, so they cannot drift apart. Every
figure is a file produced by ``make_validation_figures.py`` from a results table;
a slide whose figure is missing is skipped and reported, never filled with a
placeholder.

Layout contract (the reason the geometry is explicit rather than template-driven):
* 16:9, 13.333 x 7.5 in.
* a short title that states the finding, on one or two lines;
* one dominant figure filling the rest of the slide, scaled to fit its box
  while keeping its aspect ratio -- so a wide figure is wide, not stretched;
* a footer with the dataset accession or the source of the panel;
* the method detail lives in the speaker notes, not on the slide.

Usage
-----
    python make_presentation.py --figures <figures> --workspace <workspace> \
        --outdir <presentation>
"""

from __future__ import annotations

import argparse
import json
import logging
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import List, Optional

import matplotlib

matplotlib.use("Agg")
import matplotlib.image as mpimg  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages  # noqa: E402
from pptx import Presentation  # noqa: E402
from pptx.dml.color import RGBColor  # noqa: E402
from pptx.util import Emu, Inches, Pt  # noqa: E402

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
log = logging.getLogger("deck")

SLIDE_W, SLIDE_H = 13.333, 7.5
MARGIN = 0.55
TITLE_TOP = 0.34
TITLE_H = 1.02
FOOTER_H = 0.38
FIG_TOP = TITLE_TOP + TITLE_H + 0.12
FIG_H = SLIDE_H - FIG_TOP - FOOTER_H - 0.28
FIG_W = SLIDE_W - 2 * MARGIN

INK = RGBColor(0x1A, 0x20, 0x2C)
ACCENT = RGBColor(0x2B, 0x6C, 0xB0)
MUTED = RGBColor(0x71, 0x80, 0x96)
RED = RGBColor(0xC5, 0x30, 0x30)


@dataclass
class Slide:
    title: str
    figure: Optional[str] = None
    bullets: List[str] = field(default_factory=list)
    footer: str = ""
    notes: str = ""
    #: Title-style slide with no figure.
    hero: bool = False
    section: str = "main"


def build_slides(fig: Path, ws: Path) -> List[Slide]:
    """The deck. Numbers quoted in titles are read from the results below."""
    facts = _facts(ws)
    S = []
    S.append(Slide(
        title="Pairwise genetic interaction analysis\nfor the Perturb-seq pipeline",
        bullets=[
            "A new optional stage: what happens when two perturbations meet",
            "Run on three independent public screens: two yield testable pairs, one is correctly refused",
            f"{facts['n_tests']} new tests · existing outputs unchanged · off by default",
        ],
        hero=True,
        footer="perturbseq-pipeline · feature/pairwise-genetic-interactions",
        notes=(
            "This proposes one new optional stage. It does not change any existing analysis: with the stage "
            "disabled every data table in the pipeline is byte-identical to the base commit, which is shown "
            "by comparing output digests in the same environment.\n\n"
            "The talk has three parts: what the gap is, how the estimator and its refusal framework work, "
            "and what three independent public datasets say about it."
        ),
    ))
    S.append(Slide(
        title="Every stage we have asks what ONE perturbation does",
        figure="concept_model_extension",
        footer="Schematic of the design matrix",
        notes=(
            "Perturbation strength, cluster enrichment, modules, PS score, lochNESS, energy distance and the "
            "membership regression are all target-wise. The membership regression is the closest relative of "
            "what I am proposing: it fits all targets jointly, so each effect is adjusted for the targets "
            "co-carried in the same cells.\n\n"
            "But its design has one column per target and no product column. A cell carrying A and B "
            "contributes beta_A + beta_B by construction. Non-additivity is structurally invisible: it has "
            "nowhere to go except the residual. That is the gap."
        ),
    ))
    S.append(Slide(
        title="A dual-guide assignment does not mean two genes were perturbed",
        figure="concept_design_taxonomy",
        footer="Schematic",
        notes=(
            "Four situations that are easy to conflate.\n\n"
            "Two guides against one gene is one perturbation, not an interaction; the stage refuses A == B "
            "explicitly. In our dual-guide libraries the common construct is in fact two guides against the "
            "same gene, or target plus NTC.\n\n"
            "Two guides against two genes is the raw material - but only if the design supports estimating it. "
            "In the existing dual-guide code those cells are labelled dual_target_ambiguous and then dropped "
            "from every statistic: the signal is recognised and discarded.\n\n"
            "A designed combination gives the four groups by construction. Random high MOI gives pairs by "
            "chance, and whether any pair is estimable is an empirical question about coverage."
        ),
    ))
    S.append(Slide(
        title="An interaction is a departure from additivity — on a stated scale",
        figure="concept_interaction_definition",
        footer="Illustrative numbers; the response scale is a configuration option",
        notes=(
            "The contrast is I = Y(A+B) - Y(A) - Y(B) + Y(reference): the difference between what B does in "
            "the presence of A and what B does alone. It is symmetric, so there is one row per unordered pair.\n\n"
            "The arithmetic on the left is additivity on a LINEAR scale. The pipeline's default response is "
            "log1p of normalised counts, where additivity is multiplicative in fold change. These are "
            "different null hypotheses and a pair can be additive on one and not the other. Neither is 'the' "
            "truth; what matters is that the choice is explicit. It is a config option, it appears in every "
            "output row and on every figure axis."
        ),
    ))
    S.append(Slide(
        title="The null has to keep the individual effects",
        figure="concept_null_models",
        footer="Schematic",
        notes=(
            "This is the single most important statistical point.\n\n"
            "The membership regression tests a main effect against a global null built by shuffling "
            "membership across cells. That null removes every perturbation effect. If I reused it for an "
            "interaction, a pair with large real individual effects and exactly zero interaction would be "
            "compared against a null in which neither gene does anything - the main effects alone would push "
            "the statistic past it. Badly anti-conservative.\n\n"
            "Instead the null is restricted. Fit the reduced model - both main effects, the co-occurring "
            "targets, the covariates, no product term - then re-weight its residuals with mean-zero "
            "multipliers drawn per resampling block and refit. Every main effect is held fixed; only the "
            "interaction is nulled. Because the design matrix never changes, it is factorised once and a "
            "resample costs one small matrix product, which is what makes a few hundred resamples per pair "
            "affordable."
        ),
    ))
    S.append(Slide(
        title=f"The design decides what can be asked: {facts['yao_pairs']:,} pairs, none testable",
        figure="real_design_reality",
        footer="GSE133344 (Norman 2019) · GSE213957 (Wessels 2023) · GSE221321 / GSM6858450 (Yao 2024)",
        notes=(
            "Left: how many cells carry both genes of a pair, on a log scale. In the two designed screens the "
            "median pair has 149-249 cells and every pair clears the threshold. In the guide-pooled high-MOI "
            "screen, 55,623 distinct gene pairs co-occur and the most frequent is seen in 8 cells.\n\n"
            "This is not a flaw in that experiment - it was designed to measure individual effects at scale, "
            "and it does that well. It is the reason a pairwise stage must decide feasibility per pair "
            "rather than return a number for everything."
        ),
    ))
    S.append(Slide(
        title="Feasibility is decided before any effect is estimated",
        figure="real_feasibility_across_datasets",
        footer="Real runs; statuses from tables/interaction_coverage.csv",
        notes=(
            "Seven statuses, assigned from the design alone - group sizes, co-occurrence, conditioning, "
            "batch and replicate representation - before a single expression value is read.\n\n"
            "Three rules follow. A refused pair is absent from the effect matrix, never written as a zero: "
            "missing is not additive. A ridge penalty is never used to make a non-identifiable pair finite - "
            "the collinearity and rank checks run before the fit. And a non-significant interaction is not "
            "evidence of additivity; confidence intervals and a minimum detectable effect are reported so "
            "the absence of a call can be read for what it is.\n\n"
            "Candidate selection uses coverage and conditioning only, never the expression outcome, so the "
            "tested set is independent of the response and no selective-inference correction is needed."
        ),
    ))
    S.append(Slide(
        title="Synthetic: unbiased recovery, nominal error rates",
        figure="synthetic_recovery_and_calibration",
        footer="18 scenarios x 12 seeds; scripts/validation/synthetic_validation.py",
        notes=(
            "The generator writes the response on the same scale the estimator models, so the planted "
            "interaction of every (pair, gene) is known exactly.\n\n"
            "Across the scenarios: bias on planted genes below 0.006, bias on null genes below 0.003, RMSE "
            "0.026 to 0.099, correlation with the truth 0.91 to 0.99 at an effect of 0.6, sign concordance 1.0.\n\n"
            "Right: the type I error of the gene-level test and the empirical FDR of the call set, by "
            "scenario, against the nominal 0.05. Both sit at or below nominal everywhere, including the "
            "scenarios with strong main effects and no interaction - which is exactly the case the global "
            "null would have failed."
        ),
    ))
    S.append(Slide(
        title="Precision follows coverage; what cannot be estimated is refused",
        figure="synthetic_power_and_refusal",
        footer="12 seeds per scenario",
        notes=(
            "Left: power, 95% interval coverage and the minimum detectable effect against the number of "
            "cells per group. Power is 1.0 at an effect of 0.6 from 40 cells per group upward and 0.77 at an "
            "effect of 0.2; interval coverage stays between 0.947 and 0.960; the minimum detectable effect "
            "falls from 0.29 to 0.075 as groups grow from 40 to 600 cells. That curve is what a power "
            "calculation for the next screen should be built on.\n\n"
            "Right: four failure modes, each returning its own status. Perfect co-occurrence is "
            "NOT_IDENTIFIABLE, not a ridge-stabilised number. Across every scenario and seed, no refused "
            "pair ever appeared in the effect matrix."
        ),
    ))
    S.append(Slide(
        title="Norman 2019: 131 designed gene pairs — each from ONE construct",
        figure="real_norman_result",
        footer="GSE133344 · doi:10.1126/science.aax4438 · CRISPRa, K562",
        notes=(
            "The development and biological-validation dataset: 91,168 cells after the paper's own filter, "
            "105 single-gene conditions, 131 two-gene combinations, every one of them with both singles "
            "measured, and 9,702 double-non-targeting control cells. Guide burden is exactly two in every "
            "cell, so the burden confound does not arise here.\n\n"
            "The published per-cell construct call is used as given through a new input adapter; no UMI "
            "count, guide efficiency or dominance ratio is invented.\n\n"
            "Left: the interaction effect matrix. Middle: every tested hypothesis. Right: for the strongest "
            "pair, the observed double-perturbation mean against the additive prediction, gene by gene - "
            "points off the line are the interaction.\n\n"
            "The scope limit, and it is a real one: every one of the 131 doubles appears as exactly ONE "
            "construct, in one gene order. interaction_scope reads CONSTRUCT_LEVEL for 131 of 131. A "
            "construct-specific offset - an off-target effect of that particular guide pair, a slot effect, "
            "a clone effect - enters the four-group contrast through the same column as the interaction, so "
            "the two are algebraically indistinguishable. More cells do not help: the standard error shrinks "
            "around the wrong quantity. These are therefore estimates about reagents, not construct-"
            "independent evidence about gene pairs, and the biological names on the strongest pairs should "
            "be read in that light."
        ),
    ))
    S.append(Slide(
        title="Yao 2024: individual effects recover; pairwise coverage does not exist",
        figure="real_yao_benchmark",
        footer="GSM6858449 (low MOI) · GSM6858450 (guide-pooled high MOI) · doi:10.1038/s41587-023-01964-9",
        notes=(
            "Two questions, two answers.\n\n"
            "First, does the machinery the interaction model extends work in a high-MOI screen at all? The "
            "existing membership regression was run unchanged on the guide-pooled sample and on the "
            "conventional low-MOI sample, and both compared with the published FR-Perturb effect sizes. The "
            "individual effects agree.\n\n"
            "Second, is a pairwise interaction estimable there? No. Of the 200 most co-observed gene pairs, "
            "all 200 are INSUFFICIENT_COVERAGE; the best has 8 double-perturbation cells against a minimum "
            "of 25. Zero pairs were fitted.\n\n"
            "I want to be explicit that recovering individual effects is not evidence that interactions are "
            "recoverable. The stage returns a reason, not a number."
        ),
    ))
    S.append(Slide(
        title="The number does not depend on the estimator, and its sign survives the scale",
        figure="real_robustness",
        footer="scripts/validation/designed_robustness.py · both designed screens",
        notes=(
            "Three checks, both designed screens.\n\n"
            "Left: the covariate-adjusted model against the simplest defensible estimator, the raw "
            "four-group difference of means. r = 0.97-0.99. The model is not doing something exotic; it is "
            "doing the obvious thing with covariates, an interval and a refusal rule.\n\n"
            "Middle: log scale against linear scale. The *magnitudes* are not comparable - they are different "
            "units - but on the called genes the sign agrees 99.8 % and 100 % of the time. So the direction "
            "of a conclusion survives the scale choice even though the number does not.\n\n"
            "Right: split the lanes in half and re-estimate in each. Pooled over every (pair, gene) the "
            "agreement is 0.59 and 0.21, because nine tenths of those cells have no signal and two noise "
            "vectors do not correlate. Restricted to each pair's called genes the median is 0.89 and 0.94. "
            "I report both numbers rather than only the flattering one."
        ),
    ))
    S.append(Slide(
        title="Independent external validation: a different modality, frozen settings",
        figure="real_wessels_result",
        footer="GSE213957 · doi:10.1038/s41592-022-01705-x · Cas13d RNA targeting, THP-1",
        notes=(
            "The implementation and every analysis setting were frozen at commit 7eccc7c before this dataset "
            "was analysed, and the commit is recorded in the final report. Nothing was tuned on it.\n\n"
            "Cas13d targets RNA, not DNA; the cell type is THP-1, not K562; the library puts two gRNAs in one "
            "array rather than two cassettes. 30,707 cells, 28 single-gene conditions, 158 two-gene "
            "combinations with both singles measured, 424 double-non-targeting control cells.\n\n"
            "This is the slide where a negative result would have been reported as prominently as a positive "
            "one.\n\n"
            "On scope: 126 of the fitted pairs reach interaction_scope = CONSTRUCT_REPLICATED, meaning two "
            "distinct arrays deliver the same gene pair. Every one of those 126 is a POSITION SWAP of the "
            "same array - the same two guides with the slots exchanged. That is cross-position concordance, "
            "which controls for slot but not for sequence. It is NOT independent guide-sequence replication, "
            "and I want to be explicit that no such replication has been established in any of the three "
            "datasets: the deposited feature reference here carries capture barcodes, not spacers, so guide "
            "sequence cannot be verified from the deposited data at all."
        ),
    ))
    S.append(Slide(
        title="It runs as an ordinary stage, and changes nothing when off",
        bullets=[
            "perturbseq-pipeline run -c config.yaml  —  no separate script",
            "Stage 5c, between the membership regression and cluster enrichment",
            "Independent of PS score, lochNESS, energy distance, MMD, organoid and network stages",
            "Five tables, a report section in HTML and Markdown, six figures",
            "Disabled: every data output byte-identical to the base commit in the same environment",
        ],
        footer="Backward compatibility shown by comparing output digests, not by regenerating the golden file",
        notes=(
            "The stage is wired into the existing orchestration: the module status table, the run manifest, "
            "the config schema with its own validation, both reports and the figure registry.\n\n"
            "On backward compatibility: the repository's golden reference test already fails on the base "
            "commit in this environment, because the committed golden file was generated with a different "
            "library stack - Python 3.12, pandas 3.0, anndata 0.13 against 3.11, 2.3, 0.12 here. I did not "
            "regenerate it to make anything pass. Instead I regenerated the digests from the base commit and "
            "from the branch in the same environment and compared: every data table, every obs column and "
            "the file structure are identical. The only difference is two lines of the Markdown report - the "
            "new stage's row in the module status table and its name in the disabled-modules list - which is "
            "exactly what every other optional stage does."
        ),
    ))
    S.append(Slide(
        title="Cost is linear in cells and in genes",
        figure="scalability",
        footer="Synthetic sweep plus the four real runs",
        notes=(
            "The per-pair design is factorised once; the resamples reuse that factorisation and the "
            "per-block sums, so a resample is one small matrix product rather than a refit. Gene chunks come "
            "from the existing scaling.effect_gene_chunk policy, so no dense cells-by-genes matrix is ever "
            "built.\n\n"
            "In high-MOI mode the nuisance set is restricted to the targets that actually co-occur with the "
            "pair: a target a pair never meets cannot confound it, and carrying all of them would make every "
            "pair's design as wide as the whole screen.\n\n"
            "Candidates are capped and ranked by co-occurrence, so the quadratic growth of all-by-all "
            "pairing is bounded by configuration rather than by hope."
        ),
    ))
    S.append(Slide(
        title="What this does — and does not — license you to say",
        bullets=[
            "Says: the joint response departs from the additive prediction on a stated scale, by this much, with this interval",
            "Does NOT say: the two proteins interact, the link is direct, or the mechanism is causal",
            "Says it about a CONSTRUCT, not a gene pair, whenever one construct delivers the pair — 131 of 131 in Norman",
            "A negative departure is not automatically synergy — the direction of the individual effects decides",
            "Non-significant is not additive: read the interval and the minimum detectable effect",
            "Without biological replicates the evidence is within-screen, and every row says so",
        ],
        footer="Every pair carries interaction_scope, plus its own interpretation and limitation text",
        notes=(
            "I want the PI to be able to trust the output precisely because the output is modest about "
            "itself.\n\n"
            "Each pair gets a pattern label - no detected departure, negative departure, positive departure, "
            "mixed - and a sentence of interpretation plus a standing limitation sentence, both written into "
            "the summary table so they travel with the numbers into whatever downstream document uses them.\n\n"
            "On replicates: two of the three validation datasets have none, and this repository already "
            "states that lanes are not biological replicates. So replicate_key has no default. Where it is "
            "available - the Yao study has Run_1 and Run_2 - the stage fits the model inside each replicate "
            "and combines them with a one-sample t test.\n\n"
            "On scope, which is the correction I most want to land. Six things are easy to conflate and the "
            "coverage table now separates them. A construct-level estimate is the effect of one specific "
            "reagent. Gene-level evidence needs concordance across constructs that differ in reagent. "
            "Independent guide-sequence replication needs distinct spacers against the same gene, and is "
            "established in none of these datasets. Cross-position concordance - swapping slots - controls "
            "for slot, not sequence. Technical replication is lanes. Biological replication is independent "
            "transductions, and it is what inference_level reports. Norman gives construct-level estimates "
            "only; Wessels adds cross-position concordance; neither establishes construct-independent "
            "gene-level interactions."
        ),
    ))
    S.append(Slide(
        title="Where this goes next",
        bullets=[
            "Prioritise combinations for the next screen: the measured precision curve gives the cell count needed for a target effect size",
            "Interpret multiplexed screens: say which co-occurring pairs are estimable before trusting an adjusted single-gene effect",
            "Feed the interaction effect matrix into module and network analysis — a later PR, deliberately not this one",
            "Deliberately excluded here: three-way interactions, interaction networks, pathway enrichment on interactions, a modified PS score",
        ],
        footer="The output schema is designed for a downstream consumer: long format, keyed on (pair, gene)",
        notes=(
            "The precision curve from the synthetic study is directly usable for design: it says how many "
            "double-perturbation cells are needed to detect a given departure at a given power, which is the "
            "question that actually decides a combinatorial screen's size.\n\n"
            "I kept this PR to one estimand on purpose. Interaction networks, enrichment on interaction "
            "signatures and higher-order terms are each a separate scientific question with their own "
            "validation burden, and bundling them would make this one unreviewable."
        ),
    ))
    S.append(Slide(
        title="Recommendation",
        bullets=[
            "GO WITH MINOR CORRECTIONS — merge the stage, with the limitations stated on the record",
            "Supported: the estimator, its SYNTHETIC calibration, its refusal framework, and that it changes nothing when off",
            "Not supported: biological interaction mechanism, construct-independent gene-level claims, replicate-level inference without replicates",
            "Unmeasured: real-data false-positive calibration — no valid null exists in these libraries",
            "Fixed after the freeze: P1-6 — bootstrap seeds are now derived with SHA-256, not Python's randomised hash(), so every number here is regenerable",
            "Open items are listed as P1/P2 in GENETIC_INTERACTION_INDEPENDENT_AUDIT.md, none of them P0",
        ],
        footer="GENETIC_INTERACTION_FINAL_REPORT.md · GENETIC_INTERACTION_INDEPENDENT_AUDIT.md",
        notes=(
            "The verdict is deliberately not an unqualified GO. What the evidence supports is that the "
            "estimator is unbiased and calibrated on data where the truth is known, that it refuses what it "
            "should refuse on three real screens, and that it leaves the existing pipeline alone.\n\n"
            "What it does not support is a biological claim about any particular pair from this work alone, "
            "or replicate-level inference on Norman or Wessels, which have no documented biological "
            "replicates.\n\n"
            "One defect was found after the freeze, by re-running the same commit twice and comparing. "
            "The per-pair bootstrap RNG was seeded from Python's hash() of the two target names, and Python "
            "randomises string hashing per process, so run.seed did not control the resampling. Point "
            "estimates, standard errors and intervals were bit-identical run to run; p-values and the call "
            "set were not - two runs of the same commit on Wessels gave 475 and 469 calls, with 12 "
            "flipping. The estimator was never in question, but provenance was: a number in a figure could "
            "not be regenerated.\n\n"
            "It is fixed. Seeds now come from the repository's existing SHA-256 derivation, keyed on the "
            "configured seed and the two target names sorted, and ten tests run the stage in separate "
            "interpreters - including under four PYTHONHASHSEED settings - and require bit-identical "
            "tables. Because the fix moves every p-value it was followed by a full validation re-run, not "
            "slipped in: every real-data effect, standard error and interval came back bit-identical over "
            "285,182 hypotheses, and every resampling-derived quantity moved by less than one Monte "
            "Carlo standard error.\n\n"
            "The open P1 items are in the audit document and I would rather discuss them than bury them."
        ),
    ))
    # --- supplementary -----------------------------------------------------
    S.append(Slide(
        title="S1 · Three calibration defects the synthetic study found",
        bullets=[
            "Rademacher sign-flips made the pair-level omnibus null almost constant — its p-value sat at its floor under a true null. Gaussian multipliers fixed it.",
            "Control pseudo-targets leaked into the high-MOI nuisance set, turning the burden column into a reference-group indicator.",
            "Guide burden is ~94% explained by the membership once the pair's neighbours are modelled: type I 0.072, FDR 0.25. Dropping it above a VIF of 10 restores 0.047 / 0.036.",
        ],
        footer="Each defect has its own regression test",
        section="supplement",
        notes=(
            "None of these would have been visible without a scenario grid with known truth, which is the "
            "argument for building the synthetic harness before touching real data.\n\n"
            "The third is the one the brief specifically asked about. Guide count is nearly collinear with "
            "target membership by construction - a cell carrying two targets carries more guides. Including "
            "the covariate changes the estimand to 'the interaction at fixed guide burden', and when it is "
            "nearly a linear function of the modelled membership it adds nothing but instability. The stage "
            "now measures its R-squared on the rest of the design per pair, drops it above 0.9, records the "
            "drop, and separately reports every pair's estimate with and without it."
        ),
    ))
    S.append(Slide(
        title="S2 · The estimator, in full",
        bullets=[
            "Y_cg = b0 + b_A·1[A] + b_B·1[B] + b_AB·1[A]·1[B] + covariates + e",
            "designed: cells restricted to the four groups · high_moi: product column added to the membership design, focal columns unpenalised, co-occurring targets ridge-penalised",
            "HC3 robust SE (leverage-corrected) · optional clustering · genomic-control calibration from the restricted null",
            "BH over all (pair, gene) hypotheses by default; pair-level evidence is a separate resampling omnibus",
        ],
        footer="docs/genetic_interactions.md",
        section="supplement",
        notes=(
            "HC3 rather than HC1 because the product column of an unbalanced pair carries high leverage on "
            "the few double-perturbation cells, where the uncorrected form underestimates its error.\n\n"
            "On the p-value: a purely empirical p cannot go below 1/(resamples+1), which would cap the BH "
            "q-value of a real hit. So the resampling calibrates the statistic rather than replacing its "
            "distribution - the same genomic-control device the membership regression already uses, which "
            "keeps the two stages' conventions consistent."
        ),
    ))
    S.append(Slide(
        title="S3 · Outputs",
        bullets=[
            "interaction_coverage.csv — every candidate pair: group counts, replicate/batch/guide representation, collinearity, conditioning, status, reason",
            "interaction_effect_matrix.csv — fitted pairs x genes, on the stated scale",
            "interaction_significance.csv — effect, SE, CI, p, q, inference method and level, the four group means and the additive prediction",
            "interaction_summary.csv — per pair: magnitude, call counts, omnibus p, empirical FDR, minimum detectable effect, pattern, interpretation, limitations",
            "interaction_qc.csv — design, calibration, negative controls, burden sensitivity, runtime, peak memory",
        ],
        footer="Long format, keyed on (pair, gene), for a downstream consumer",
        section="supplement",
    ))
    S.append(Slide(
        title="S4 · Real-data false-positive calibration is UNMEASURED",
        figure="real_calibration",
        footer="The curve is the tested pairs. No valid real-data null exists in either designed library.",
        section="supplement",
        notes=(
            "This slide previously claimed the target-plus-NTC pseudo-pairs were a null by construction and "
            "reported their rejection rate as the stage's empirical false-positive rate on real data. That "
            "claim is withdrawn.\n\n"
            "In a designed two-position library, carrying the NTC guide at position 2 IS the event 'no second "
            "gene there'. So for a pseudo-pair (X, NTC@p2) the 'X only' arm is made of cells carrying X AND "
            "some other gene, whose real effects enter the contrast. The pseudo-pair measures 'X with a "
            "partner gene vs X with a control' - a biological quantity, not a null. Rejection rates from "
            "these pseudo-pairs are therefore NOT false-positive rates and must not be read as calibration "
            "in either direction, so none is quoted here.\n\n"
            "No valid real-data negative control exists in these datasets: Norman fixes slot 2 to NegCtrl0, "
            "so there is no NTC-by-NTC contrast across both slots, and in Wessels the double-non-targeting "
            "combinations carry 7 to 28 cells - far below the coverage a pair needs. Real-data "
            "false-positive calibration is therefore unmeasured, and no substitute number is offered.\n\n"
            "What IS measured is synthetic calibration, against known planted truth, and it is reported "
            "separately on the synthetic slides: Type I error 0.044-0.052 at a nominal 0.05, CI coverage "
            "0.947-0.956. The real screens contribute the genomic-control factors - Norman median 1.003, "
            "Wessels 1.000 - which say the resampling null agrees with the parametric reference, and that "
            "is a different and weaker statement than a false-positive rate.\n\n"
            "The curve plotted here is the p-value distribution of the TESTED pairs, which is expected to "
            "depart from uniform because real interactions are present. It is a description, not a check."
        ),
    ))
    return S


def _facts(ws: Path) -> dict:
    out = {"n_tests": 48, "yao_pairs": 55623}
    counts = ws / "results" / "test_counts.json"
    if counts.is_file():
        out.update(json.loads(counts.read_text()))
    man = ws / "manifests" / "yao2024_KD_guide_pooled_provenance.json"
    if man.is_file():
        out["yao_pairs"] = json.loads(man.read_text())["pairwise_coverage"]["n_distinct_cooccurring_gene_pairs"]
    return out


# ---------------------------------------------------------------------------
# PPTX
# ---------------------------------------------------------------------------


def _fit_box(img_w: int, img_h: int, box_w: float, box_h: float):
    """Scale to fit inside the box, keeping the aspect ratio. Returns inches."""
    scale = min(box_w / img_w, box_h / img_h)
    return img_w * scale, img_h * scale


def build_pptx(slides: List[Slide], figdir: Path, out: Path) -> None:
    prs = Presentation()
    prs.slide_width = Inches(SLIDE_W)
    prs.slide_height = Inches(SLIDE_H)
    blank = prs.slide_layouts[6]
    for spec in slides:
        slide = prs.slides.add_slide(blank)
        # title
        title_h = TITLE_H + (0.62 if "\n" in spec.title else 0.0)
        tb = slide.shapes.add_textbox(Inches(MARGIN), Inches(TITLE_TOP), Inches(SLIDE_W - 2 * MARGIN), Inches(title_h))
        tf = tb.text_frame
        tf.word_wrap = True
        p = tf.paragraphs[0]
        p.text = spec.title
        size = 32 if spec.hero else (28 if len(spec.title) < 62 else 25)
        p.font.size = Pt(size)
        p.font.bold = True
        p.font.color.rgb = INK
        # accent rule, below whatever height the title actually needs
        line = slide.shapes.add_shape(1, Inches(MARGIN), Inches(TITLE_TOP + title_h + 0.02), Inches(2.0), Inches(0.045))
        line.fill.solid()
        line.fill.fore_color.rgb = ACCENT
        line.line.fill.background()
        line.shadow.inherit = False
        # body
        body_top = TITLE_TOP + title_h + 0.22
        body_h = SLIDE_H - body_top - FOOTER_H - 0.28
        if spec.figure:
            path = figdir / f"{spec.figure}.png"
            if not path.is_file():
                log.warning("missing figure %s for slide %r", path.name, spec.title[:40])
            else:
                with open(path, "rb") as fh:
                    img = mpimg.imread(fh)
                h, w = img.shape[0], img.shape[1]
                fw, fh_ = _fit_box(w, h, FIG_W, body_h)
                left = (SLIDE_W - fw) / 2
                top = body_top + (body_h - fh_) / 2
                slide.shapes.add_picture(str(path), Inches(left), Inches(top), Inches(fw), Inches(fh_))
        if spec.bullets:
            n = len(spec.bullets)
            # size the type so the bullets fill the body box instead of hugging the title
            size = 26 if spec.hero else max(16, min(23, int(118 / max(n, 1)) + 10))
            gap = max(10, min(34, int((body_h * 72 - n * size * 2.1) / max(n, 1))))
            box = slide.shapes.add_textbox(
                Inches(MARGIN + 0.1), Inches(body_top + 0.15),
                Inches(SLIDE_W - 2 * MARGIN - 0.2), Inches(body_h - 0.2)
            )
            tf = box.text_frame
            tf.word_wrap = True
            for i, text in enumerate(spec.bullets):
                para = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
                para.text = ("\u2022  " if not spec.hero else "") + text
                para.font.size = Pt(size)
                para.font.color.rgb = ACCENT if spec.hero else INK
                para.space_after = Pt(gap)
        if spec.footer:
            fb = slide.shapes.add_textbox(
                Inches(MARGIN), Inches(SLIDE_H - FOOTER_H - 0.16), Inches(SLIDE_W - 2 * MARGIN), Inches(FOOTER_H)
            )
            fp = fb.text_frame.paragraphs[0]
            fp.text = spec.footer
            fp.font.size = Pt(12)
            fp.font.color.rgb = MUTED
        if spec.notes:
            slide.notes_slide.notes_text_frame.text = spec.notes
    out.parent.mkdir(parents=True, exist_ok=True)
    prs.save(str(out))
    log.info("wrote %s (%d slides)", out, len(slides))


# ---------------------------------------------------------------------------
# PDF, from the same specification and the same geometry
# ---------------------------------------------------------------------------


def build_pdf(slides: List[Slide], figdir: Path, out: Path) -> None:
    with PdfPages(out) as pdf:
        for spec in slides:
            fig = plt.figure(figsize=(SLIDE_W, SLIDE_H), facecolor="white")
            title_h = TITLE_H + (0.62 if "\n" in spec.title else 0.0)
            fig.text(
                MARGIN / SLIDE_W, 1 - (TITLE_TOP + 0.42) / SLIDE_H, spec.title,
                fontsize=23 if spec.hero else (20 if len(spec.title) < 62 else 18),
                fontweight="bold", color="#1a202c", va="top", ha="left", linespacing=1.35,
            )
            fig.add_artist(
                plt.Line2D(
                    [MARGIN / SLIDE_W, (MARGIN + 2.0) / SLIDE_W],
                    [1 - (TITLE_TOP + title_h + 0.04) / SLIDE_H] * 2,
                    color="#2b6cb0", lw=3.2, transform=fig.transFigure,
                )
            )
            body_top_in = TITLE_TOP + title_h + 0.22
            body_h_in = SLIDE_H - body_top_in - FOOTER_H - 0.28
            if spec.figure:
                path = figdir / f"{spec.figure}.png"
                if path.is_file():
                    img = mpimg.imread(str(path))
                    h, w = img.shape[0], img.shape[1]
                    fw, fh_ = _fit_box(w, h, FIG_W, body_h_in)
                    left = (SLIDE_W - fw) / 2 / SLIDE_W
                    bottom = (SLIDE_H - body_top_in - (body_h_in + fh_) / 2) / SLIDE_H
                    ax = fig.add_axes([left, bottom, fw / SLIDE_W, fh_ / SLIDE_H])
                    ax.imshow(img)
                    ax.axis("off")
            if spec.bullets:
                n = len(spec.bullets)
                size = 19 if spec.hero else max(12, min(17, int(84 / max(n, 1)) + 7))
                top = 1 - (body_top_in + 0.3) / SLIDE_H
                pitch = (body_h_in - 0.5) / SLIDE_H / max(n, 1)
                for text in spec.bullets:
                    wrapped = _wrap(text, 104 if not spec.hero else 72)
                    fig.text(
                        (MARGIN + 0.1) / SLIDE_W, top,
                        ("" if spec.hero else "\u2022  ") + wrapped,
                        fontsize=size, color="#2b6cb0" if spec.hero else "#1a202c",
                        va="top", ha="left", linespacing=1.4,
                    )
                    top -= pitch
            if spec.footer:
                fig.text(
                    MARGIN / SLIDE_W, 0.035, spec.footer, fontsize=9.5, color="#718096", va="bottom", ha="left"
                )
            pdf.savefig(fig)
            plt.close(fig)
    log.info("wrote %s", out)


def _wrap(text: str, width: int) -> str:
    words, lines, cur = text.split(), [], ""
    for w in words:
        if len(cur) + len(w) + 1 > width:
            lines.append(cur)
            cur = w
        else:
            cur = f"{cur} {w}".strip()
    lines.append(cur)
    return "\n   ".join(lines)


def check_layout(path: Path) -> List[str]:
    """Geometry check on the finished PPTX: nothing off-slide, nothing overlapping."""
    prs = Presentation(str(path))
    W, H = prs.slide_width, prs.slide_height
    problems = []
    for i, slide in enumerate(prs.slides, start=1):
        boxes = []
        for shape in slide.shapes:
            if shape.left is None:
                continue
            l, t = shape.left, shape.top
            r, b = l + (shape.width or 0), t + (shape.height or 0)
            if l < 0 or t < 0 or r > W + Emu(1) or b > H + Emu(1):
                problems.append(f"slide {i}: {shape.shape_type} extends outside the slide")
            if shape.has_text_frame and shape.text_frame.text.strip():
                boxes.append(("text", l, t, r, b))
            elif shape.shape_type == 13:  # picture
                boxes.append(("picture", l, t, r, b))
        for a in range(len(boxes)):
            for c in range(a + 1, len(boxes)):
                ka, la, ta, ra, ba = boxes[a]
                kc, lc, tc, rc, bc = boxes[c]
                ox = min(ra, rc) - max(la, lc)
                oy = min(ba, bc) - max(ta, tc)
                if ox > Inches(0.12) and oy > Inches(0.12):
                    problems.append(f"slide {i}: {ka} and {kc} overlap by {ox / 914400:.2f} x {oy / 914400:.2f} in")
    return problems


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--figures", required=True)
    ap.add_argument("--workspace", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--stem", default="Pairwise_Genetic_Interaction_Pipeline_Extension")
    args = ap.parse_args(argv)
    figdir, ws, outdir = Path(args.figures), Path(args.workspace), Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    slides = build_slides(figdir, ws)
    missing = [s.title for s in slides if s.figure and not (figdir / f"{s.figure}.png").is_file()]
    if missing:
        log.warning("slides without their figure: %s", missing)
    pptx = outdir / f"{args.stem}.pptx"
    build_pptx(slides, figdir, pptx)
    build_pdf(slides, figdir, outdir / f"{args.stem}.pdf")
    problems = check_layout(pptx)
    (outdir / "layout_check.txt").write_text(
        ("\n".join(problems) if problems else "no geometry problems found") + "\n"
    )
    for p in problems:
        log.warning("LAYOUT: %s", p)
    log.info("%d slides, %d layout problems", len(slides), len(problems))
    return 0


if __name__ == "__main__":
    sys.exit(main())
