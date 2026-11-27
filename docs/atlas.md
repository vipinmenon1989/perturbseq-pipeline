# Integrated organoid perturbation atlas

Every preceding stage answers one question about a perturbation. The atlas joins
those answers so a perturbation can be read across all of its measured
dimensions at once.

```yaml
atlas:
  enabled: true
```

It runs last and consumes whatever ran before it. A stage that was disabled,
skipped or failed is recorded as not contributing; the atlas never fails because
a dimension is absent.

## Two design decisions that are not negotiable

### Dimensions stay separate

There is **no single composite "perturbation score"**. Transcriptional
magnitude, compositional change, developmental shift and phenotypic distance are
different quantities measured in different units with different power. A weighted
sum of them would be dominated by whichever happens to have the largest spread,
and would hide which dimension actually moved — which is usually the thing you
wanted to know.

The per-target rollup keeps `mean_*` and `max_abs_*` columns per dimension, and
the headline figure z-scores each dimension *within itself* so the columns can be
read side by side without being combined.

If a normalised summary score is ever added, it must arrive with its own
calibration, interpretation, limitations and validation. Nothing here produces
one.

### Missing is not zero

A value that could not be computed is `NaN`, with a companion `<name>_status`
column saying why:

| Status | Meaning |
|---|---|
| `measured` | the stage computed it |
| `not testable` | the design could not support the test (e.g. too few replicate units) |
| `stage disabled` | the stage was switched off in this configuration |
| `stage failed` | the stage was asked for, ran, and errored |
| `not reported by the stage` | the stage ran but produced no value for this row |

**`stage disabled` and `not testable` are not interchangeable.** "You did not
ask for this" and "you asked, and the design cannot answer" are different
facts, and only the second says anything about the experiment. The atlas
therefore reads each contributing stage's real status rather than inferring it
from an empty table: a replicate stage that ran and found no contrast with
enough units is recorded as `not testable`, not as disabled. `reason` in
`atlas_dimensions.csv` uses the same vocabulary.

**An absent measurement is never written as zero.** Zero means "measured, no
effect", and the difference matters enormously for anything trained on these
tables: a model fed zeros for unmeasured contrasts learns that unmeasured means
inert.

The feature matrix carries this forward as explicit `<name>_is_missing` indicator
columns alongside the values.

## Outputs

| File | Content |
|---|---|
| `atlas_by_cell_type.csv` | one row per (target, cell type), all dimensions plus status columns |
| `atlas_by_target.csv` | per-target rollup across identities |
| `atlas_features_ml.csv` | numeric feature matrix with missingness indicators |
| `atlas_unit_support.csv` | experimental units behind each target |
| `atlas_dimensions.csv` | which dimensions contributed, and why not |
| `atlas_schema.json` | machine-readable description of all of the above |

Four figures: the multidimensional phenotype heatmap (missing cells drawn grey,
not zero), dimension coverage, the transcriptional-versus-compositional scatter,
and phenotype clustering.

## Using the atlas for modelling

`atlas_unit_support.csv` exists for one reason: **leakage-free splits**. Group by
`experimental_unit` when splitting for training or evaluation. Splitting by cell
leaks, because cells from one organoid pool are not independent — the same fact
that makes replicate-level analysis hard here makes naive cross-validation
optimistic.

`atlas_schema.json` states this in machine-readable form so a downstream pipeline
can honour it without re-reading this page.

## What the atlas does not do

- It does not rank perturbations by importance.
- It does not impute missing dimensions.
- It does not reconcile disagreement between cell-level and replicate-level
  results; it reports both and labels them.
- It does not make a claim the contributing stage did not make. Every value is
  traceable to the table that produced it.
