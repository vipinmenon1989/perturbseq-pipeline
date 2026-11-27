# Developmental trajectory and regulatory programs

Two related questions, enabled independently:

```yaml
trajectory:
  enabled: true
  pseudotime_column: pseudotime   # prefer what the dataset already has
  trajectory_column: lineage      # analysed separately, never pooled
regulatory:
  enabled: true
```

## Trajectory: does the perturbation move cells along development?

### Where pseudotime comes from

| Source | When |
|---|---|
| `provided` | `pseudotime_column` exists and covers enough cells — **always preferred** |
| `diffusion` | no usable column and `compute_if_missing: true` **and a root is named** |

Recomputing pseudotime when the dataset already carries one would silently
replace the authors' quantity with a different one. The source used is recorded
per trajectory in `trajectory_provenance.csv`.

Cells without a provided pseudotime are **excluded, not imputed**, and the count
is reported.

### A root is never guessed

Diffusion pseudotime needs a root, and the module will not pick one for you:

```yaml
trajectory:
  root_cell_type: progenitor      # or root_column + root_value
```

Without a root, pseudotime is simply not computed and the stage says so. A
guessed root silently determines the direction of every shift reported
afterwards.

### Trajectories are analysed separately

`trajectory_column` splits cells into independent trajectories (for CHOOSE, the
dorsal and ventral lineages). Pseudotime fitted on one trajectory is **not on
the same scale** as another, so they are never pooled, and each (target,
trajectory) pair appears once.

### What is reported

| File | Content |
|---|---|
| `trajectory_provenance.csv` | pseudotime source and coverage per trajectory |
| `trajectory_shifts.csv` | median shift vs control, cell-level **and** per-unit with a CI |
| `trajectory_occupancy.csv` | fraction of each perturbation's cells per pseudotime bin |
| `trajectory_maturation_programs.csv` | genes ordered along pseudotime in the reference population |

Occupancy bins are defined once per trajectory, so every perturbation is binned
identically and the rows are comparable.

Maturation programs are derived from **control cells only**, so they describe
normal development rather than the perturbation responses being tested.

### What this is not

- **Pseudotime is not lineage.** It is an ordering; it does not say which cell
  came from which. Lineage tracing needs heritable barcodes, and the organoid
  feasibility gate reports it as unsupported without them.
- **UMAP geometry is not development.** No figure places pseudotime on an
  embedding; the plots show distributions along the ordering.
- A later median pseudotime means cells sit later in the ordering. It does
  **not** mean development was accelerated.

## Regulatory programs: which co-regulated gene sets respond, and where?

Programs are discovered **per cellular identity**, on the reference (control)
cells, by hierarchical clustering of the gene–gene correlation structure. Each
program therefore describes that identity's own regulatory organisation rather
than the perturbation responses under test.

| File | Content |
|---|---|
| `regulatory_programs.csv` | per identity: program, size, member genes |
| `regulatory_program_activity.csv` | per (target, program): activity change, cell-level and per-unit |
| `regulatory_program_conservation.csv` | best overlap with a program in another identity |

`conserved_jaccard` sets the threshold above which a program counts as recurring
in another identity; below it, the program is specific to the identity it was
found in.

## Cell–cell communication is exploratory only

```yaml
regulatory:
  communication: true                    # off by default
  ligand_receptor_pairs: ["WNT3:FZD1"]
```

Disabled unless both switched on and given pairs. The output column
`statistical_scope` reads `exploratory_coexpression_not_communication`, and the
report says the same, because:

- the cells were dissociated and pooled, so there is no spatial information;
- in a mosaic organoid the neighbourhood of any cell is unknown;
- co-expression of a ligand and a receptor across separated cells is not
  evidence that signalling occurred.

No "communication score" is produced, and no directionality is claimed.

## CHOOSE in particular

CHOOSE deposits its own velocity-based pseudotime, but **only for batch 1**
(21,377 of 49,754 cells). The example config uses it with
`compute_if_missing: false`, because the authors' values cannot be reproduced
without the spliced/unspliced counts, which were not deposited. Cells outside
batch 1 are excluded from pseudotime analyses rather than given a substitute.

The `lineage` column (`excitatory` / `inhibitory`) is used as the trajectory
split. It is a **cell-state annotation**, not a traced lineage.
