# Cell-type-specific perturbation analysis

The default pipeline asks *what does this perturbation do?* Cell-type mode asks
*what does it do **here**?* — in each cellular identity separately.

Enable it with the flag, or with `cell_type.enabled: true` in the config:

```bash
perturbseq-pipeline run -c config.yaml --cell-type
```

Everything the default pipeline does is unchanged. The stage is additive: it
runs after the existing analyses, writes its own tables and figures, and is
disabled unless asked for.

## What it answers

| Question | Output |
|---|---|
| Which identities are present, and how well annotated? | `cell_type_coverage.csv`, identity UMAP |
| Which perturbations have cells in which identities? | `cell_type_representation.csv` |
| Does the perturbation change expression inside an identity? | `cell_type_summary.csv`, `cell_type_differential.csv` |
| Is the response confined to one identity or shared? | `cell_type_context_specificity.csv` |
| What happens to the target's own transcript, per identity? | `cell_type_target_expression.csv` |
| Do independent guides agree? | `cell_type_guide_concordance.csv` |
| What could not be tested, and why? | `cell_type_skipped.csv` |

## Where the identities come from

Exactly one source, and it must be named. **The pipeline never promotes a Leiden
partition to a biological cell type by itself.**

```yaml
cell_type:
  annotation:
    column: cell_type          # 1. an existing obs column
    # table: annotations.csv   # 2. an external per-cell table
    # markers: markers.csv     # 3. marker scoring against your reference
```

A clustering column *can* be used — it just has to be named explicitly, and the
run records a note saying that cluster labels are not cell types.

Marker scoring reads a CSV (`cell_type,gene`) or a `.gmt`. Each identity's
markers are scored per cell with `scanpy.tl.score_genes` and the best-scoring
identity wins; `marker_min_margin` leaves cells unresolved when the top two
scores are too close. Original annotations are always preserved: resolved labels
are published to `obs['cell_type']` without overwriting the source column.

## Required and optional metadata

| | |
|---|---|
| **Required** | one annotation source (above); the guide assignment the default pipeline already produces |
| **Optional** | an experimental-unit column (pool / donor / organoid / replicate) — used to report representation per unit, and required by replicate-aware analysis |
| **Never inferred** | cell identity from clusters; experimental units from lanes when the column has missing values |

## Statistical scope — read this before quoting a p-value

Every test in this stage is **cell-level**: cells of one target inside one
identity against control cells of the same identity. Cells are not independent
replicates. Every table carries a `statistical_scope` column reading
`cell_level_exploratory`, and the report says so next to the results.

If the experiment has independent units and you want inference, that is what the
replicate-aware analysis is for. The two are deliberately kept in separate
tables so they cannot be confused.

## Knockout versus knockdown

`cell_type_target_expression.csv` reports each target's own transcript per
identity because it is informative. It is **not** a validity criterion. A CRISPR
knockout makes frameshifts; the transcript may fall, stay flat, or rise through
feedback. Nothing in this stage filters, ranks or flags a perturbation by
transcript depletion, and no column in its output implies a verdict on whether a
perturbation "worked".

## Thresholds

```yaml
cell_type:
  min_cells_per_group: 30     # perturbed cells needed inside an identity
  min_control_cells: 30       # control cells needed inside the same identity
  genes: hvg                  # or 'all'
  max_genes: 2000
  fdr_alpha: 0.05
```

A contrast below either threshold is **not attempted**, and appears in
`cell_type_skipped.csv` with the reason and the counts. Sparse designs therefore
produce a short results table and a long skipped table, which is the honest
outcome rather than a table of underpowered tests.

## Guide concordance

Computed only when a target really has several independently observed guides.
Designs where one label corresponds to one guide — or to a cassette whose guides
cannot be resolved individually — produce an empty table and a note explaining
why, rather than a meaningless 1-of-1 "concordance".

## Worked example

`config/examples/cell_type.yaml`. For the CHOOSE organoid dataset, see
`docs/organoid_analysis.md`.
