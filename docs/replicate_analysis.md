# Replicate-aware perturbation analysis

The cell-type stage asks *is this difference visible in the cells?* This stage
asks the harder question: **is it reproducible across independent experimental
units?**

```yaml
replicate:
  enabled: true
  unit_column: pool_id      # the independent experimental unit
  unit_kind: pool           # pool | organoid | donor | replicate
  block_column: batch       # optional higher-level blocking factor
  min_replicates: 3
```

Both modes can use it; it is enabled separately from `--cell-type`/`--organoid`
because whether a dataset *has* replicates is a property of the experiment, not
of the cell population.

## What counts as a replicate

A replicate is an **independent experimental unit**: a separate organoid, pool,
donor or biological replicate. It is not:

- a sequencing lane,
- an arbitrary subdivision of one biological sample,
- a cell.

The unit column must be complete. A column with missing values is **refused**
with a note, rather than producing a partial `nan` group.

When no unit column is configured or found, the stage does not fall back to
cell-level testing: it reports that replicate-level inference is impossible and
stops.

## Aggregation

Raw integer counts are summed per (target × cell type × unit).

- Only raw counts are summed. Normalized or log values are never aggregated —
  the result would not be on the negative-binomial scale the models assume.
- Sums accumulate in **float64**. A float32 sum is not exact above ~1.7 × 10⁷,
  which is squarely in the range a pseudobulk total reaches.
- Ambiguous and unassigned cells are excluded and counted in a note. They are
  never folded into a perturbation group.
- Without raw counts the stage stops and says so (`REASON_NO_COUNTS`).

## Designs

The design is **chosen from the data**, not assumed, and recorded in the output.

| Design | When | Contrast |
|---|---|---|
| `paired` | units contain both perturbed **and** control cells (mosaic designs) | matched within-unit difference, one per unit |
| `blocked` | perturbation is assigned at the unit level (uniformly perturbed organoids, clone-level assignment) | between-unit comparison with a blocking factor |

Paired is used when at least `min_replicates` units hold both arms. Pairing
removes the between-unit variance that otherwise dominates, which matters a
great deal when units differ as much as organoid pools do.

## Methods

| `replicate.method` | Model |
|---|---|
| `paired_t` (default) | one-sample t-test on per-unit log-CPM differences |
| `wilcoxon` | signed-rank on the same differences (used when ≥ 6 units) |
| `nb_glm` | negative-binomial GLM, `~ group (+ block)`, log library size as offset — for blocked designs |

The NB GLM uses `statsmodels`, already a dependency, with the dispersion
estimated from a Poisson fit. **PyDESeq2 is deliberately not a requirement**: it
is a large dependency, and for the replicate counts these designs actually have
(typically 3–14 units) the paired test on log-CPM is both adequate and easier to
interpret. If PyDESeq2 is installed it can be used in future without changing
the interface.

Multiple-testing correction is applied **once across every test**, not per
contrast.

## What you get

| Output | Purpose |
|---|---|
| `replicate_differential.csv` | effect size, 95% CI, p, FDR, and `n_units` behind each test |
| `replicate_feasibility.csv` | which contrasts have enough units, and why the others do not |
| `replicate_concordance.csv` | do units agree about the effect? |
| `replicate_leave_one_out.csv` | does a single unit carry the result? |
| `replicate_vs_cell_level.csv` | the pseudo-replication gap, side by side |
| `replicate_confounding.csv` | is target representation confounded with unit, block or cell type? |

Every row carries `statistical_scope = replicate_level`, so it can never be
confused with the exploratory cell-level tables.

## Reading a negative result

Low concordance between units means they are **not interchangeable replicates**.
When that happens the stage says so explicitly, because it changes the
interpretation: a non-significant replicate-level result in a low-concordance
dataset means *low power*, not *no effect*. The report prints the median
concordance next to the result count for exactly this reason.

This is not hypothetical. In the CHOOSE organoid dataset the units are organoid
pools, and their concordance is close to zero — see
[`docs/organoid_analysis.md`](organoid_analysis.md).

## High-MOI experiments

A cell carrying several perturbations is not assigned to one exclusive target
group. Where membership-aware handling is unavailable, the affected comparisons
are restricted and the restriction is reported, rather than being resolved by an
arbitrary choice.

## Example

`config/examples/organoid_choose.yaml` configures this stage against a real
mosaic organoid experiment.
