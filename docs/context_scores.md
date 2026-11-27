# Context-specific perturbation scoring

*How strongly does a perturbation alter transcriptional state within each
cellular identity?*

The existing PS score, lochNESS, energy-distance and MMD implementations are
**reused unchanged**. Nothing about their mathematics is modified. This stage
runs them once per identity against that identity's own matched controls, and
adds the comparisons that only exist once there is more than one context.

```yaml
context_scores:
  enabled: true
  representation: X_pca     # the shared coordinate system
  distance: true            # energy distance + MMD per identity
  ps_score: false           # needs the 'ps' extra
  lochness: false
```

## Three correctness rules, enforced in code

### 1. One shared coordinate system

Every context is measured in the **same** embedding. Distances fitted
independently per context are not comparable with each other, so the stage
refuses to produce them: `representation` names one space, and every row of
`context_distance.csv` records which one was used.

### 2. Calibration before comparison

A PS score derived from one identity's control cells is **not on the same scale**
as one derived from another's. The stage therefore:

- reports each context's reference size and composition in
  `context_calibration.csv`;
- refuses to score a context whose reference is below `min_control_cells`;
- plots the raw PS values *and* the within-identity ranks side by side, because
  the ranks are what can be compared across contexts.

#### The PS score is an in-sample score

The PS signature is derived from the same cells it then scores. That circularity
is inherent to the existing `pertps` implementation and is **unchanged here** —
applying one half's signature to the other half would mean reaching into a
validated external method and redesigning it, which this work does not do.

What it does instead is measure how much the circularity matters:

```yaml
context_scores:
  ps_score: true
  ps_split_half: true     # off by default; costs a second PS pass
```

Each identity's cells are split into two disjoint halves, stratified by
(guide class, target gene) so no target lands mostly in one half, and the
**unchanged** implementation is run on each half independently. The two
estimates are compared in `context_ps_split_half.csv`:

| Column | Meaning |
|---|---|
| `mean_ps_fold_a`, `mean_ps_fold_b` | the score from each independent half |
| `mean_ps_difference` | their difference |
| `split_half_spearman` | rank agreement across targets within that identity |
| `min_cells_used` | the halved per-target minimum used for the diagnostic |

A score carried by real signal reproduces across halves; a score that mostly
fits the cells that defined it does not. Read it as a **diagnostic of the
circularity, not a corrected score** — the table says so in its own
`interpretation` column, and the halved minima make these values noisier than
the in-sample score they describe. Low agreement means the score is largely
in-sample; it does not by itself mean the perturbation has no effect.

### 3. Exchangeability in the permutation null

If perturbation was assigned at the level of an experimental unit, permuting
individual cells breaks the design and inflates significance. When a unit column
is available the null permutes labels **within** units; otherwise the stage
records `null_type = cell_level` so the assumption is visible. Every row carries
that column.

## Outputs

| File | Content |
|---|---|
| `context_distance.csv` | energy distance, MMD, permutation p and FDR per (target, identity) |
| `context_cross_comparison.csv` | global versus context-restricted response per target |
| `context_calibration.csv` | the reference population behind each identity's scores |
| `context_ps_score.csv` | PS summary per identity (when the `ps` extra is present) |
| `context_ps_split_half.csv` | split-half replication of the PS score (`ps_split_half: true`) |
| `context_lochness.csv` | lochNESS summary per identity |
| `context_similarity.csv` | target × target phenotypic distance within each identity |
| `context_phenotype_modules.csv` | phenotype clusters within each identity |

## Reading the cross-context table

`coefficient_of_variation` is high when a perturbation's effect is concentrated
in one identity and low when it is spread evenly. It is a **descriptive
ranking**, not a test — the per-identity p-values are in `context_distance.csv`,
and they are cell-level within each context.

## What lochNESS means here

Run within an identity, a neighbourhood is drawn from cells of that identity
only. This removes the cell-type composition signal that an unstratified run
mixes into the score. The neighbourhood size is reduced automatically when a
context is small, and the value used is recorded per row.
