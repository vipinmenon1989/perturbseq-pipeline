# Organoid analysis

```bash
perturbseq-pipeline run -c config.yaml --organoid
```

Organoid mode runs everything `--cell-type` does, and adds the questions that
only arise in a multicellular, developing system. It is enabled by the flag or
by `organoid.enabled: true`; `--organoid` implies `--cell-type`.

Worked example: [`config/examples/organoid_choose.yaml`](../config/examples/organoid_choose.yaml).

## The rule that governs this module

> **A pool of organoids is not an organoid.**

Where several organoids were combined before dissociation, per-organoid
variation cannot be recovered, and the pool identifier is **never** substituted
for an organoid identifier. The same applies to clonal analysis without clone
barcodes and to lineage tracing without heritable lineage barcodes.

Each such analysis is declared `NOT SUPPORTED` in `organoid_feasibility.csv`
with the missing requirement named, the analysis does not run, and no figure is
drawn for it. The report prints the list.

A column that merely copies the pool column is detected and rejected: if
`organoid_column` has no more values than `pool_column` within any pool, it does
not identify organoids and is dropped with a note.

## Required and optional metadata

```yaml
organoid:
  enabled: true
  design:
    pool_column: pool_id        # required: one library / pool of organoids
    batch_column: batch         # optional: differentiation run
    organoid_column: null       # only if organoids are genuinely identified
    clone_column: null          # only if clone barcodes were read out
    kind: auto                  # 'mosaic' or 'uniform'; auto decides from data
```

A design column must exist **and be complete**. One with missing values is
refused rather than producing a partial group.

`kind: auto` reads the design from the data: *mosaic* when units contain both
perturbed and control cells, *uniform* when perturbation is assigned per unit.

## Compositional care

Cell-type proportions sum to one. Three consequences are built in:

1. Tests run on a **centred-log-ratio** transform of the full composition
   vector, the standard treatment for data on a simplex. Raw fractions are
   reported alongside for interpretation.
2. An increase in one population can be produced **entirely by depletion of
   another**. Every result reports the whole composition vector, so the
   compensating negatives are visible in the same row group.
3. **No claim is made about proliferation, death or differentiation.** A
   proportion is relative; the absolute number of cells per organoid is not
   measured by scRNA-seq of a dissociated pool. No output column implies
   otherwise.

## Two views, reported side by side

| View | Unit | Reuses |
|---|---|---|
| Stratified CMH | cells, within strata | the pipeline's existing `enrichment._cmh_test`, unchanged |
| Per-unit paired difference | the experimental unit | CLR differences with a confidence interval |

Neither is presented as the other. **They frequently disagree, and the
disagreement is the point.** On the CHOOSE demo, 55 of 240 target × cell-type
combinations are significant under the stratified CMH test and only 2 under the
per-unit test. The CMH view is more powerful and is what the original study
used; the per-unit view is what survives treating the organoid pool as the
replicate. Report both, and say which one a claim rests on.

## Separating compositional from transcriptional phenotype

`organoid_phenotype_split.csv` places each perturbation on two axes:
compositional magnitude (the CLR norm across cell types) and transcriptional
magnitude (the within-cell-type effect from the cell-type stage). A perturbation
can change which cells exist, what they express, both, or neither.

The classification is **relative to this dataset's medians** and descriptive —
it is not a test, and the column says so.

## Outputs

| File | Content |
|---|---|
| `organoid_feasibility.csv` | per analysis: verdict, reason, missing requirement |
| `organoid_composition.csv` | cell-type counts and fractions per unit |
| `organoid_differential_abundance.csv` | CLR difference, CI, per-unit and CMH p/FDR |
| `organoid_composition_per_unit.csv` | per (unit, target) composition vectors |
| `organoid_compositional_distance.csv` | Aitchison distance between perturbations |
| `organoid_phenotype_split.csv` | compositional vs transcriptional magnitude |
| `organoid_quality_by_unit.csv` | per-unit, per-cell-type QC medians |

Five figures, including a forest plot with confidence intervals and the
composition-versus-expression scatter.

## Quality

Organoid quality varies far more between units than between cells, so QC is
summarised per unit and per cell type rather than pooled. Depth differences
between units are a covariate for every downstream comparison, not a nuisance to
be averaged away.

## CHOOSE in particular

| Analysis | Verdict |
|---|---|
| Differential abundance | SUPPORTED WITH CAVEATS — 13 pools, 12 mosaic |
| Organoid heterogeneity | NOT SUPPORTED — 3–7 organoids pooled before dissociation, no hashing |
| Clonal expansion / bottleneck | NOT SUPPORTED — no clone barcodes deposited |
| Lineage tracing | NOT SUPPORTED — the `lineage` column is a cell-state annotation, not a traced lineage |
| Non-cell-autonomous effects | NOT SUPPORTED — needs spatial or organoid-resolved sampling |

The example config leaves `organoid_column` and `clone_column` unset
deliberately, with a comment saying why. Setting them to the pool column would
fabricate metadata.
