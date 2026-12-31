# perturbseq-pipeline

A simple, reproducible Perturb-seq pipeline: from counts to a QC + clustering +
perturbation-strength report, in one command.

```bash
perturbseq-pipeline run --config config/demo.local.yaml
```

Every run produces three deliverables:

1. a processed **`.h5ad`**,
2. a self-contained **HTML report**, and
3. **all diagnostic figures** on disk — including the per-target figures that
   were too numerous to embed in the report.

Inputs can be 10x MTX directories or an existing `.h5ad`; guides can be called
one per cell or as scaffold pairs; every analysis stage after guide assignment
is switched on or off in the YAML config. The same code runs a one-lane demo
and a multi-million-cell screen on an HPC node.

---

## What it does

**1 · Quality control**
Standard single-cell QC (genes/UMIs per cell, mitochondrial, ribosomal and
hemoglobin fractions, per-lane breakdowns) *plus* Perturb-seq-specific guide QC:
guide UMI depth, guides *detected* per cell, top-vs-second guide dominance,
assignment outcome per lane, and guide/target library representation. Every
loaded cell is also written to an all-cells `.h5ad` before any filter, so the
before/after cell counts are on disk, not only in the report.

Guides detected per cell is a **detection** statistic, not viral MOI and not a
count of successful perturbations: it depends on guide capture efficiency,
sequencing depth and the calling threshold, and a guide can be present without
editing or edit without being captured. It reports the number of guides detected by the assay.

One existing label does not reflect this distinction. `tables/guide_qc.csv` still carries a row
called *"Estimated MOI (mean guides/cell)"*, which is the mean number of guides
**detected**, not an estimate of the viral multiplicity of infection. The string
is pinned by the golden-reference file described under [Testing](#testing), so
renaming it would turn a dependency-version test failure into a data-table one
for all runs. The label is retained for compatibility; interpret that row as
mean guides detected per cell.

**2 · Guide assignment**
Four modes, selected with `guides.assignment_mode`. `single_guide` (the default)
assigns each cell to its dominant guide. `dual_guide_pair` resolves the
strongest guide of each scaffold class and interprets the pair through an
optional construct reference. `high_moi` calls every guide above a per-cell
threshold and stores a cells x targets membership matrix in
`obsm['perturbation_membership']` (see [docs/high_moi_assignment.md](docs/high_moi_assignment.md)).
`precomputed_membership` takes a published per-cell assignment — a binary
matrix or a delimited obs column — and writes the same membership contract
without inventing the guide UMI counts that were never deposited; the
UMI-derived columns are left as `NaN` rather than filled in.
All four write the same `obs['target_gene']` and `obs['perturbation_class']`
columns, which every later stage reads; in `high_moi` mode that label is the
cell's primary (highest-UMI) target, and the statistical stages (perturbation
strength, enrichment, modules, distance) use the membership matrix instead, with
non-targeting guides as negative-control pseudo-targets. See [Guide calling](#guide-calling).

**3 · Clustering**
Library-size normalization, log1p, HVG selection, PCA, optional Harmony batch
correction, UMAP and Leiden clustering — with the embedding coloured by cluster,
lane, QC metrics, assignment class and target gene, so technical artefacts are
visible rather than implicit.

**4 · Perturbation strength**
For every target gene also measured in the expression matrix, the gene's *own*
expression is compared between perturbed and control cells. Effective CRISPR
perturbation lowers it, so the call is directional: a target is **effective**
only at BH-FDR < 0.05 **and** log2FC < 0.

Results are reported against **two control definitions** side by side:

| Control | Definition | Note |
|---|---|---|
| `ntc` | cells carrying non-targeting guides | preferred; same handling, no on-target effect |
| `other` | cells assigned to a *different* target gene | larger n, but controls are themselves perturbed |

**5 · Cluster enrichment** *(optional)*
This stage tests whether loss of a gene shifts cells toward a particular
transcriptional state. Every target is tested against every cluster with
Fisher's exact test (BH-FDR across all pairs), reporting odds ratio, direction,
and **how many of the target's guides independently agree** — agreement across multiple guides supports a phenotype more strongly than an effect confined to one guide. Set
`enrichment.stratify_by: lane_id` on a multi-lane run for a Cochran–Mantel–
Haenszel test that controls for lane differences in cluster composition.

On the demo lane this recovers SMARCC1 (core SWI/SNF) taking over one cluster —
odds ratio 382, all 5 guides agreeing — and EZH2 (OR 39.4, 4/6 guides) with
SUZ12 (OR 31.2, 4/5 guides), both core PRC2 subunits, independently landing in
the same other cluster. The two complexes show distinct cluster associations, each supported by multiple guides.

**6 · Per-cell perturbation response (PS score)** *(optional)*
Sections 4 and 5 treat all cells carrying a guide as one group, but a perturbed
population is rarely uniform. This stage scores **each cell** using
[PS_python](https://github.com/weili-lab/PS_python), the lab's scMAGeCK-style
perturbation score, and combines it with the target's own expression to separate
**confirmed knockdowns** from **escapers** — cells that carry the guide and show
the signature yet still express the gene.

```bash
pip install -e ".[ps]"    # brings in pertps from PS_python
```

It also builds PS_python's **supervised LDA embedding**: where the UMAP in
section 3 is unsupervised and knows nothing about which guide a cell carries,
this one is trained on the perturbation labels, so its axes are chosen to
separate perturbations. Scores are shown in that space, one figure per target.
Disable with `ps_score.compute_lda_umap: false` to avoid the additional runtime and memory use.

Without the extra, the stage is skipped and its status is recorded in the report; set
`ps_score.require: true` to make it a hard failure.

**7 · lochNESS neighbourhood enrichment** *(optional)*
Ported from [pertTF](https://github.com/davidliwei/pertTF). For every cell and
every perturbation, the share of that cell's 300 nearest neighbours carrying the
perturbation, divided by its overall share, minus one — so 0 is background and
positive means locally over-represented. Continuous and cluster-free, so unlike
section 5 it also sees structure inside a cluster or across two, and it maps
*where* a perturbation accumulates. One figure per perturbation.

On the demo lane it independently reproduces the section-5 result (SALL4 and
SMARCC1 strongest; EZH2, SUZ12, NANOG and CTNNB1 all peaking in the same
cluster) without using clusters at all.

**8 · Co-functional modules & gene programs** *(optional)*
The "regulome" map, after
[Chen et al. 2023](https://www.nature.com/articles/s41586-023-06733-x). A
perturbation×gene matrix of log2FC-vs-control is clustered on both axes:
perturbations into **co-functional modules** (Spearman-correlation clustering)
and downstream genes into **co-regulated programs** (Pearson-correlation
clustering). It then relates the two — a signed module×program strength matrix
and alluvial — and draws the TF-hub and module–module networks. Every cell is
also scored for each program, and programs are annotated by over-representation
against full MSigDB collections (Hallmark, Reactome, GO BP; KEGG for human),
downloaded at run time through gseapy for `input.species` (`human` or `mouse`)
and the release in `modules.program_enrichment.msigdb_version`. Modules (`M1..`) and programs (`P1..`)
are numbered clusters, not biological labels; their member TFs and top genes
are in the tables to support biological annotation. The number of modules/programs is
configurable (`modules.n_modules` / `modules.n_programs`, or an automatic
dendrogram cut).

```bash
pip install -e ".[networks]"   # optional: the network-graph layouts (networkx)
```

The stage skips itself when a run has too few perturbations to be meaningful (a
single small lane), so it is most useful on a full multi-lane screen.

**9 · Perturbation distance** *(optional)*
This stage measures transcriptome-wide displacement beyond the target gene. The **energy distance** between perturbed and control cells in PCA
space (with **MMD** as a secondary metric) measures the global displacement of
the cell distribution; a permutation test and BH-FDR say whether the shift is
larger than chance. Cells are subsampled deterministically
(`distance.max_cells_per_target`, `distance.max_control_cells`) so the cost is
bounded on large screens.

**10 · Perturbation distance space** *(optional)*
Pairwise distances between perturbations produce a
perturbation×perturbation matrix, its PCoA coordinates, the nearest phenotypic
neighbours of each target, and **phenotype modules** from hierarchical
clustering. Where section 8 groups perturbations by shared downstream genes,
this groups them by similarity of the cell states they produce. The cost grows
with the square of the target count, so it is off in the large-screen example.

**Reference / inspiration:** The perturbation-distance analyses in sections 9
and 10 were conceptually inspired by and developed with reference to the
perturbation-analysis approaches available in
[scverse Pertpy](https://github.com/scverse/pertpy). The implementation in
this pipeline is integrated into the unified Perturb-seq workflow described
here.

**11 · Pairwise genetic interactions** *(optional)*
Sections 4 to 10 all ask what *one* perturbation does. This one asks whether the
response of a cell carrying *two* targets is what the two individual responses
predict. For a pair (A, B) and each downstream gene it estimates

```
I = [ Y(A+B) − Y(A) ] − [ Y(B) − Y(reference) ]
```

as the product-term coefficient of a model that also carries both main effects,
the covariates, and — in a random high-MOI screen — the main effects of the
targets that co-occur with the pair. Two designs go through one estimator:
`designed` (four experimental groups, as in a dual-guide combinatorial library)
and `high_moi` (membership states, where "A only" means *carries A, not B*).

The stage applies the following statistical safeguards:

* **Feasibility checks precede estimation.** Every candidate pair is classified from the design alone,
  before any expression value is read — `TESTABLE`, `EXPLORATORY_ONLY`,
  `INSUFFICIENT_COVERAGE`, `NOT_IDENTIFIABLE`, `CONFOUNDED`,
  `NO_VALID_REFERENCE`, `NOT_SUPPORTED` — with the reason recorded. A refused
  pair is **absent** from the effect matrix, never written as a zero
  interaction, and a ridge penalty is never used to make a non-identifiable
  pair finite.
* **Null resampling preserves main effects.** The global-null permutation of the
  membership regression is *not* reused: it removes every perturbation effect,
  so a pair with strong individual effects and no interaction would look
  interacting. Instead the reduced model (no product term) is fitted and its
  residuals are re-weighted per resampling block, nulling only the interaction.
* **The response scale is explicit.** `response_scale: lognorm` (default) tests
  multiplicative additivity of fold changes; `normalized` tests additivity of
  expression differences. These are different hypotheses, and every output row
  carries which one was used.
* **The scope of each estimate is explicit.** Every pair carries an
  `interaction_scope` qualifier — `CONSTRUCT_LEVEL`, `CONSTRUCT_REPLICATED`,
  `INDEPENDENT_COOCCURRENCE` or `NOT_SEPARABLE`. When a single construct
  delivers the pair, a construct-specific offset enters the contrast through the
  *same column* as the interaction, so the estimate is a statement about that
  reagent and not about the gene pair. The boundary is identifiability, not a
  quality threshold, and `CONSTRUCT_REPLICATED` is **not** a claim of
  independent guide-sequence replication.

* **Resampling is reproducible.** The resampling draw is a deterministic function of
  `genetic_interactions.seed` (or `run.seed`) and the pair, derived with
  SHA-256, so reported p-values can be regenerated across processes and runs. Running the pair as B+A gives the same draw as A+B.

Calibration against known truth exists only on synthetic data; real-data
false-positive calibration is unmeasured, because the public designed libraries
contain no valid negative control for a *pair*. The two are reported separately
and are not interchangeable.

Off by default. See [docs/genetic_interactions.md](docs/genetic_interactions.md)
and the two example configs (`config/example_genetic_interactions_*.yaml`).

**12 · Master perturbation table** *(optional)*
`tables/perturbation_meta.csv` joins the target-level results of sections 4
and 6 to 10 into one table, with the atlas, PS-versus-distance and module
concordance figures.

Stages 5 to 12 are enabled per section (`enrichment.enabled`,
`modules.enabled`, `ps_score.enabled`, `lochness.enabled`,
`distance.enabled`, `distance_space.enabled`,
`genetic_interactions.enabled`, `meta_analysis.enabled`). The
defaults keep a run light: cluster enrichment and the master table are on,
the other five are off until the config enables them (the demo config turns
on PS score, lochNESS and modules). A disabled stage writes nothing and
appears as `disabled` in the report's module status table. High-MOI runs have
one more optional stage between 4 and 5, the membership regression
(`regression.enabled`; see [docs/high_moi_assignment.md](docs/high_moi_assignment.md)).

---

## Install

```bash
git clone https://github.com/weili-lab/perturbseq-pipeline.git
cd perturbseq-pipeline
pip install -e .

# optional extras
pip install -e ".[harmony]"   # batch correction across lanes
pip install -e ".[ps]"        # per-cell PS scores (pertps from PS_python)
pip install -e ".[networks]"  # network-graph layouts for the modules stage
pip install -e ".[gpu]"       # CuPy / cuML / rapids-singlecell acceleration
pip install -e ".[demo]"      # gdown, for fetching the demo data
pip install -e ".[dev]"       # pytest
```

Requires Python >= 3.9. Runs on Colab (Drive mounted), a workstation, or an HPC
node. No GPU needed; when one is present and the `gpu` extra is installed,
`compute.backend: auto` uses it for the dense linear algebra.

---

## Additional Optional Analyses

The core workflow remains unchanged. Each extension in this section is disabled
by default and addresses a distinct analytical question.

Two extensions examine *where* a perturbation acts and require a heterogeneous
system — primary tissue, differentiated cultures, co-cultures, stem-cell systems,
organoids. The third examines *what two perturbations do together*. It also applies to
homogeneous cell-line screens, where combinatorial libraries are commonly used.

```bash
perturbseq-pipeline run -c config.yaml                 # default, unchanged
perturbseq-pipeline run -c config.yaml --cell-type     # + per-cell-type analysis
perturbseq-pipeline run -c config.yaml --organoid      # + organoid analyses (includes --cell-type)
# pairwise genetic interactions have no flag: enable them in the config
```

The two flags only ever switch modes **on**, and both are recorded in the
resolved configuration, the run manifest and the report. The genetic-interaction
stage is enabled with `genetic_interactions.enabled: true` and is likewise
recorded in all three.

### Cell-type-specific Perturb-seq analysis

> **Does the same genetic perturbation produce different responses in different
> cellular identities?**

Pooling all cells is appropriate for a homogeneous cell-line screen but can obscure effects in heterogeneous samples: a perturbation that reshapes one cell
type and leaves the rest alone looks like a weak global effect. This mode
compares perturbed against control cells **within each identity**.

- cell-type-specific target expression and differential expression
- perturbation × cell-type representation, with coverage and feasibility reporting
- replicate-aware analysis where biological replicates exist (`replicate.enabled`)
- context-specific PS score, lochNESS and perturbation distance (`context_scores.enabled`)
- context-specific phenotype modules

```bash
perturbseq-pipeline run -c config.yaml --cell-type
```

**Required:** a named cell-identity source — an `obs` column, an external table,
or a marker reference. A Leiden partition is never promoted to a cell type on
its own; naming a cluster column is allowed but logs that cluster labels are not
biological cell types. **Optional:** a column identifying the experimental unit
(donor, pool, organoid, batch), which unlocks replicate-level inference.

Details: [`docs/cell_type_analysis.md`](docs/cell_type_analysis.md),
[`docs/replicate_analysis.md`](docs/replicate_analysis.md),
[`docs/context_scores.md`](docs/context_scores.md).

Methods, configuration options and feasibility rules: [Cell-type and organoid analysis](#cell-type-and-organoid-analysis) below.

### Organoid Perturb-seq analysis

> **How does a perturbation change the cellular composition, developmental
> progression and regulatory behaviour of a multicellular system?**

```bash
perturbseq-pipeline run -c config.yaml --organoid
```

Organoid mode **includes cell-type-specific analysis**, and adds:

- organoid and pool composition, and differential cellular abundance
- compositional distance, and separation of composition from transcriptional effects
- developmental trajectories and maturation-associated programs
- cell-type-specific regulatory programs
- the integrated organoid phenotype atlas

**Organoid data requirements.** The analyses below are
*refused* when the required metadata is unavailable, and each
refusal names its missing requirement in `organoid_feasibility.csv`:

| Analysis | Needs |
|---|---|
| differential abundance | an experimental-unit column (pool, batch, donor) |
| organoid heterogeneity | a genuine **per-organoid** identifier (hashing, or one library per organoid) |
| clonal analysis | a clone barcode per cell |
| lineage tracing | heritable lineage barcodes |
| non-cell-autonomous effects | spatial data, or organoid-resolved sampling with a measured mutant fraction |

**Pooled organoids do not provide per-organoid measurements.** Where organoids were co-dissociated
before sequencing, per-organoid variation is gone, and the pool identifier is
never substituted for it — a column that merely copies the pool column is
detected and rejected. In the bundled CHOOSE demo, four of the five analyses
above are reported as `NOT SUPPORTED` for exactly this reason.

Details: [`docs/organoid_analysis.md`](docs/organoid_analysis.md),
[`docs/trajectory_and_programs.md`](docs/trajectory_and_programs.md),
[`docs/atlas.md`](docs/atlas.md).

Methods, configuration options and feasibility rules: [Cell-type and organoid analysis](#cell-type-and-organoid-analysis) below.

### Pairwise genetic interaction analysis

> **Does combining two genetic perturbations produce a transcriptional response
> that cannot be explained by their individual effects?**

Other stages in the pipeline, including high-MOI membership regression,
estimate the effect of an individual target. It returns one effect
per target. Individual effects are sufficient for single-target screens, but cells carrying
two perturbations require an additional estimate of redundancy, buffering or
epistasis relative to the individual effects.

This stage estimates the departure from additivity. For a pair (A, B) and each downstream gene:

```
I = [ Y(A and B) − Y(A alone) ] − [ Y(B alone) − Y(reference) ]
```

the departure from additivity, fitted as the product-term coefficient of a model
that also carries both main effects, the covariates, and — in a random high-MOI
screen — the main effects of the targets that co-occur with the pair.

**Two designs, one estimator, different statistical handling.**

| | `method: designed` | `method: high_moi` |
|---|---|---|
| Experiment | a combinatorial library: A, B and A+B are deliberate conditions | random co-infection; "A only" means *carries A, not B* |
| Reference | cells carrying only non-targeting guides | the same, with co-occurring targets modelled |
| Nuisance | lane, depth, guide burden | the above plus the main effects of co-occurring targets, ridge-penalised |
| Typical failure | too few A+B cells | the pair never co-occurs often enough to identify |

`method: auto` resolves from the assignment mode and the observed targets per
cell, and **raises** rather than guessing when the design is ambiguous.

**Two assigned guides do not necessarily represent two perturbed genes.** Two guides against the
*same* gene is one perturbation with two reagents; two guides against different
genes is a pair; a designed A+B construct is a pair delivered by one reagent.
The stage distinguishes these from the membership matrix and refuses the cases
it cannot identify, rather than treating "two guides" as "two genes".

**Enable the stage.** It is disabled by default. The minimum configuration is:

```yaml
genetic_interactions:
  enabled: true
  method: designed        # or high_moi, or auto
```

Run the standard pipeline command; no separate script or flag is required:

```bash
perturbseq-pipeline run -c config.yaml
```

**Required metadata.** A membership matrix (`obsm['perturbation_membership']`,
written by any of the guide-assignment modes, including the
`precomputed_membership` adapter for published per-cell calls), a non-targeting
control set, and a batch column if lanes differ. A replicate column is optional:
with one, inference is replicate-level; without one, results are labelled
within-screen and `EXPLORATORY_ONLY` rather than treated as replicate-level evidence.

**Output files** in `tables/`:

| File | Contents |
|---|---|
| `interaction_coverage.csv` | every candidate pair, its feasibility status and reason, group sizes, design diagnostics, `interaction_scope` |
| `interaction_effect_matrix.csv` | pairs × genes departures from additivity — **fitted pairs only** |
| `interaction_significance.csv` | per (pair, gene) effect, robust SE, CI, p-value, BH FDR |
| `interaction_summary.csv` | per pair: call counts, pair-level omnibus p, `gc_lambda`, minimum detectable effect, pattern, limitations |
| `interaction_qc.csv` | run-level diagnostics |

**Feasibility is assessed before estimation.** Every candidate is classified from the
design alone, before an expression value is read — `TESTABLE`,
`EXPLORATORY_ONLY`, `INSUFFICIENT_COVERAGE`, `NOT_IDENTIFIABLE`, `CONFOUNDED`,
`NO_VALID_REFERENCE`, `NOT_SUPPORTED`. A refused pair is **absent** from the
effect matrix, never written as a zero, and a ridge penalty is never used to
make a non-identifiable pair finite.

**Construct-level versus gene-level.** If one construct delivers a pair, a
construct-specific effect — an off-target, a cassette-position effect — enters
the contrast through the *same column* as the interaction, and no estimator on a
four-group design can separate them. Every pair therefore carries
`interaction_scope`: `CONSTRUCT_LEVEL`, `CONSTRUCT_REPLICATED`,
`INDEPENDENT_COOCCURRENCE` or `NOT_SEPARABLE`. This is identifiability, not
quality, and `CONSTRUCT_REPLICATED` is **not** a claim of independent
guide-sequence replication.

**Supported and unsupported designs.**

| Supported | Not supported |
|---|---|
| designed combinatorial libraries with all four groups | pairs with no reference group |
| random high-MOI with sufficient co-occurrence | pairs that never co-occur, or always co-occur |
| published per-cell assignments via `precomputed_membership` | three or more genes jointly — deliberately out of scope |
| cell-level or replicate-level inference | context-specific interactions — deliberately out of scope |

**Scope of evidence from the validation datasets:**

* **Norman 2019** supports **construct-level** interaction estimation. All 131
  designed pairs are fitted, and all 131 are `CONSTRUCT_LEVEL` — each double
  appears as exactly one construct, in one gene order.
* **Wessels 2023** supports **cross-position** assessment: 142 of 158 pairs
  fitted, 126 of them with the pair present in both array positions. Those are
  position swaps of the same array, so this is **not** independently verified
  guide-sequence replication.
* **Yao 2024** supports high-MOI **individual-effect** benchmarking and serves
  as an interaction **feasibility** case: of 59,839 co-occurring target pairs
  the most frequent appears in 8 cells, and all 200 assessed candidates are
  refused. It demonstrates correct refusal, not interaction recovery.
* **Real-data false-positive calibration is unmeasured.** Neither designed
  library contains a valid negative control for a *pair*.
* **Synthetic calibration has been independently evaluated** against known
  planted truth and re-evaluated after the seeding correction.

Methods, configuration options and feasibility rules:
[Genetic interaction analysis](#genetic-interaction-analysis) below. Method,
defaults and limitations in full:
[`docs/genetic_interactions.md`](docs/genetic_interactions.md). Example configs:
`config/example_genetic_interactions_designed.yaml` and
`config/example_genetic_interactions_high_moi.yaml`. Runnable demonstration
needing no download:
[`notebooks/genetic_interactions_demo.ipynb`](notebooks/genetic_interactions_demo.ipynb).

### Choosing analysis modes

Three **independent** choices. They are not alternatives to one another: a
high-MOI organoid screen with a genetic-interaction stage is a legitimate
combination, and so is a plain cell-line screen with none of them.

**1 · Guide assignment and experimental design** — determined by the guide library.

| Assignment mode | Use when | Produces |
|---|---|---|
| `single_guide` | one guide per cell | one target per cell |
| `dual_guide_pair` / `pair` | a two-position construct | the construct's targets; **two guides against one gene is still one perturbation** |
| `high_moi` | several guides per cell, from guide UMI counts | a membership matrix over targets |
| `precomputed_membership` | the study published per-cell calls, not guide UMIs | the same membership matrix, from the published calls, with no fabricated counts |

**2 · Biological context** — determined by the sample.

| Context | Flag | Needs |
|---|---|---|
| homogeneous cell line (default) | none | nothing extra |
| cell-type-specific | `--cell-type` | a cell-identity source |
| organoid | `--organoid` (includes `--cell-type`) | identity source + an experimental-unit column |

**3 · Analytical objective** — determined by the analytical question.

| Objective | Enable | Works with |
|---|---|---|
| per-target effects (default) | always on | every assignment mode |
| individual-effect deconvolution in multi-target cells | `regression.enabled: true` | `high_moi`, `precomputed_membership` |
| pairwise genetic interactions | `genetic_interactions.enabled: true` | designed combinatorial libraries, or high-MOI with enough co-occurrence |

What each context flag adds:

| Functionality | default | `--cell-type` | `--organoid` |
|---|---|---|---|
| Guide assignment, QC, clustering, knockdown, PS, lochNESS, distance, modules | yes | yes | yes |
| Cell-type-specific expression and differential expression | – | yes | yes |
| Context specificity of each perturbation | – | yes | yes |
| Replicate-aware pseudobulk (`replicate.enabled`) | – | where supported | where supported |
| Context-specific PS / lochNESS / distance (`context_scores.enabled`) | – | yes | yes |
| Differential cellular abundance | existing cluster enrichment | existing cluster enrichment | yes, replicate-aware |
| Compositional vs transcriptional phenotype | – | – | yes |
| Developmental trajectory (`trajectory.enabled`) | – | – | where supported |
| Cell-type-specific regulatory programs (`regulatory.enabled`) | – | – | where supported |
| Integrated perturbation atlas (`atlas.enabled`) | – | – | yes |
| Extra metadata required | none | a cell-identity source | identity source + experimental-unit column |

"Where supported" means the stage checks the design and declines, with a reason,
rather than producing a number it cannot justify. Use the context modes only
when the biology and the metadata are genuinely there: on a homogeneous
cell-line screen the default context is the correct one.

**One thing the genetic-interaction stage does not do.** It estimates one
interaction per pair for the whole dataset. It does **not** estimate
cell-type-specific or context-specific interactions — that was deliberately
excluded, because it is a separate scientific question with its own validation
burden. Combining this stage with `--cell-type` or `--organoid` provides
cell-type-specific *individual* effects and dataset-wide *interactions*, not
interactions within each cell type.

### Real-world organoid demo

A 27 MB slice of the CHOOSE cerebral-organoid CRISPR knockout screen
ships with this repository, so the demo needs no download, no R and no Seurat.

| | |
|---|---|
| File | [`demo/organoid/CHOOSE_mini.h5ad`](demo/organoid/CHOOSE_mini.h5ad) (26.6 MB) |
| Source | Li C.\*, Fleck J.S.\*, Martins-Costa C. et al., *Single-cell brain organoid screening identifies developmental defects in autism*, **Nature** 621, 2023. [doi:10.1038/s41586-023-06473-y](https://doi.org/10.1038/s41586-023-06473-y) |
| Data | Zenodo [10.5281/zenodo.8074791](https://doi.org/10.5281/zenodo.8074791), **CC BY 4.0** |
| Content | 3,705 cells × 33,850 genes; 8 knockout targets; 928 non-targeting control cells; 15 annotated cell types; 13 pools across 3 batches; 250 uninduced wild-type cells; 1,974 cells carrying the authors' pseudotime |
| SHA-256 | `1591fcac7b12e17325a585242487f0e8ff09ebf61dfb0c063d4e8a1bcde2c6f8` |
| Provenance | [`demo/organoid/dataset_manifest.yaml`](demo/organoid/dataset_manifest.yaml) |

```bash
# The demo configs correct for batch across organoid pools, so they need the
# 'harmony' extra; 'ps' adds the per-cell PS score and its split-half diagnostic.
pip install -e ".[harmony,ps]"

perturbseq-pipeline run -c config/examples/choose_cell_type.yaml --cell-type
perturbseq-pipeline run -c config/examples/organoid_choose.yaml  --organoid
```

Both write tables, figures and an HTML + Markdown report under `results/`.
Walkthrough with interpretation:
[`notebooks/demo_organoid_pipeline.ipynb`](notebooks/demo_organoid_pipeline.ipynb).
A larger subset (7,705 cells, 19 pools) and a synthetic offline fixture are
available through [`demo/organoid/fetch_organoid_data.py`](demo/organoid/fetch_organoid_data.py).

**Interpretation limits.** CHOOSE pooled 3–7
organoids before dissociation and deposited no clone barcodes or per-sgRNA
measurements, so organoid-level and clonal analyses are not supported. It is a
CRISPR **knockout** screen, so reduced target mRNA is not evidence that the
knockout worked. And the demo subset is small: a negative replicate-level result
in it means low power, not absence of effect.

### Backward compatibility

**The existing Perturb-seq workflow remains the default.** Cell-type-specific
and organoid-specific analyses are optional extensions and are disabled unless
explicitly enabled. With no flag and no new configuration section, the pipeline
loads, assigns, filters, analyses and reports exactly as before — the golden
reference tests that pin the default behaviour are unchanged and still pass.

**Interpretation boundaries.**

- Cell-level p-values are exploratory: cells within an identity are not
  independent replicates. Replicate-level inference is reported separately, and
  a contrast that was never testable is labelled as such rather than as a
  negative result.
- Pseudotime is not a traced lineage, and neither is a transcriptional "lineage"
  annotation.
- Ligand-receptor output is exploratory co-expression, not communication.
- Relative abundance is compositional: it implies nothing on its own about
  proliferation, death or differentiation.
- The atlas produces no composite score, and never records a missing
  measurement as zero.

---

## Quick Start: Demos

Five demonstrations, each answering a different question. Select the demonstration corresponding to the experimental design.

| # | Demonstration | Biological question | Dataset | Extra dependencies | Config | Walkthrough | Cost |
|---|---|---|---|---|---|---|---|
| 1 | Conventional Perturb-seq | What does each perturbation do? | human ESC TF screen, one lane (285 MB download) | `.[demo]` | `config/demo.local.yaml` (generated) | [`demo_run_pipeline.ipynb`](notebooks/demo_run_pipeline.ipynb) | 494 s, **needs a job** |
| 2 | Cell-type-specific | Does the same perturbation act differently in different identities? | bundled CHOOSE mini, 26 MB | `.[harmony,ps]` | `config/examples/choose_cell_type.yaml` | [`demo_organoid_pipeline.ipynb`](notebooks/demo_organoid_pipeline.ipynb) | 140 s |
| 3 | Organoid | Composition, trajectory, regulatory programs, atlas | bundled CHOOSE mini, 26 MB | `.[harmony,ps]` | `config/examples/organoid_choose.yaml` | [`demo_organoid_pipeline.ipynb`](notebooks/demo_organoid_pipeline.ipynb) | 179 s |
| 4 | High-MOI | What does each target do when cells carry several? | Yao 2024 CRISPRi (download, ~2 GB) | none | `config/example_genetic_interactions_high_moi.yaml` | this README | 1,019 s, **needs a job** |
| 5 | Combinatorial interactions | Is the double more than the sum of the singles? | Norman 2019 (download, ~1 GB) | none | `config/example_genetic_interactions_designed.yaml` | [`genetic_interactions_demo.ipynb`](notebooks/genetic_interactions_demo.ipynb) | interaction stage 440 s, **needs a job** |

**Offline availability.** No demonstration is offline end to end, because installing the
package needs a package index — and the `ps` extra is not on PyPI at all, it is
installed from `git+https://github.com/weili-lab/PS_python.git`, so a machine
with no outbound access cannot build the environment demos 2 and 3 need. Once the environment is installed, **demos 2 and 3 need no further
network**, because the CHOOSE slice ships in the repository. Demos 1, 4 and 5
need a download every time — Google Drive for demo 1 (via the `demo` extra's
`gdown`), GEO for demos 4 and 5.

**Execution and configuration verification.** The following table distinguishes
completed runs from checks of configuration equivalence:

| Demo | Status | Evidence |
|---|---|---|
| 1 | **executed end to end** | 27,541 of 34,012 cells retained, 416 guides, 30 of 46 targets effective; 494.5 s |
| 2 | **executed end to end** | 3,705 cells, all four cell-type tables written; 140.4 s |
| 3 | **executed end to end** | organoid tables written, four analyses correctly refused; 179.4 s |
| 4 | **executed end to end** | the shipped config, only its two documented paths changed; 1,019.1 s, 23,970 of 24,192 cells, every pair refused. `interaction_qc.csv` came back identical to the published validation run except the two timing rows |
| 5 | **config-equivalent** | the shipped config is byte-identical to the executed validation config after path substitution; the run itself was job `21680391` |

"Config-equivalent" means the distributed config matches the executed
validation config after path substitution. That exact file was not rerun end to
end from a fresh download.
The GEO download and conversion steps in demos 4 and 5 were executed once, when
the datasets were first prepared, not re-executed for this documentation.

The genetic-interaction notebook requires no external data: the genetic-interaction notebook
builds a synthetic combinatorial screen with planted interactions, enabling
comparison of estimates against known truth.

---

### Demo 1 — Conventional Perturb-seq

One lane of a human ESC transcription-factor screen — 416 guides, 30 of them
non-targeting. The run resolves **60 targeting genes**, of which 54 are
testable, 46 reach the perturbation-strength stage and 30 are called
effectively perturbed.

```bash
python demo/fetch_demo_data.py --dest demo_data --write-config config/demo.local.yaml
perturbseq-pipeline run -c config/demo.local.yaml
```

For data already available locally, including on a mounted Drive, skip the download:

```bash
python demo/fetch_demo_data.py --source "/path/to/raw_counts" --dest demo_data
```

**Run on a compute allocation rather than a login node.** It is small by Perturb-seq standards
and still too big for a shared head node: 34,012 cells in, 27,541 retained after
QC. On a 4-core / 15 GB login node, the kernel terminated the run at the
per-cell perturbation-score stage, where the supervised LDA densifies a
27,541 x 3,000 matrix in every worker at once. The pipeline's own log showed
nothing but a `resource_tracker` warning; the kill was visible only in `dmesg`.
On an allocation of 16 cores and 200 GB the same stage took 56 seconds and the
whole run **494.5 s**. The job that ran this demo and the high-MOI one back to
back peaked at **11.0 GiB** (SLURM `MaxRSS`), which suggests 32 GB as a practical minimum and 64 GB for additional headroom. See [`docs/slurm.md`](docs/slurm.md) for the
wrapper:

```bash
#!/bin/bash
#SBATCH --job-name=perturbseq_demo
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=01:00:00
#SBATCH --output=slurm/%x_%j.out

source /path/to/conda/etc/profile.d/conda.sh
conda activate perturbseq-pipeline
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK} MPLBACKEND=Agg

perturbseq-pipeline run -c config/demo.local.yaml
```

The download step is network-bound and harmless on a login node; it is the
`run` that needs the allocation. Demos 2 and 3 are small enough to run
interactively (3,705 cells, under three minutes each); demos 4 and 5 need a job
for the same reason demo 1 does.

**Key outputs.** The `report.html` presents the complete run in sequence. Review
`tables/guide_qc.csv` for how many cells got a confident assignment,
`tables/effect_matrix.csv` for per-target effects, and
`tables/perturbation_full.csv` for the per-target summary. On this lane the run
calls 30 of 46 testable targets effectively perturbed. Walkthrough with
commentary: [`notebooks/demo_run_pipeline.ipynb`](notebooks/demo_run_pipeline.ipynb).

### Demo 2 — Cell-type-specific Perturb-seq

Uses the bundled CHOOSE slice; no download.

```bash
pip install -e ".[harmony,ps]"
perturbseq-pipeline run -c config/examples/choose_cell_type.yaml --cell-type
```

**Cell identities.** Set `cell_type.obs_key` to an annotation column in the input
`.h5ad` holding the annotation; the CHOOSE slice carries the authors' own.
There is no clustering-based fallback that invents identities.

**Analysis.** Every perturbation is re-tested *within* each identity, and
the context-specificity of each target is scored across identities, so a target
that matters only in one cell type is separated from one that acts everywhere.

**Key outputs.** `tables/cell_type_differential.csv` (per-identity
differential expression), `tables/cell_type_context_specificity.csv` (how
context-specific each target is), `tables/cell_type_summary.csv` and
`tables/cell_type_coverage.csv` (which contrasts were testable at all) and
`tables/cell_type_skipped.csv` (every target × identity that was *not* tested,
with the reason — on this slice, mostly "fewer than 30 perturbed cells"), plus
the cell-type figures in the report.

**Replicate requirements.** Replicate-aware pseudobulk and differential abundance
need an experimental-unit column. Without one, cell-level p-values are reported
as exploratory — cells in an identity are not independent replicates — and
replicate-level contrasts are declined with a reason rather than returned as
negative results.

### Demo 3 — Organoid Perturb-seq

Same bundled data, the superset mode.

```bash
perturbseq-pipeline run -c config/examples/organoid_choose.yaml --organoid
```

`--organoid` **includes** `--cell-type`, and adds: composition versus
transcriptional response, developmental trajectories, cell-type-specific
regulatory programs, and the integrated phenotype atlas.

Feasibility decisions are recorded in
`tables/organoid_feasibility.csv`, one row per analysis with a verdict and a
reason. CHOOSE pooled 3–7 organoids before dissociation and deposited no clone
barcodes, so on this dataset `organoid_heterogeneity`, `clonal_analysis`,
`lineage_tracing` and `non_cell_autonomous` all come back `NOT SUPPORTED` with
the missing requirement named, while `differential_abundance` is
`SUPPORTED WITH CAVEATS` on 11 units. The feasibility table distinguishes supported from unsupported analyses. Provenance, checksum and the full limitations
are in [Real-world organoid demo](#real-world-organoid-demo) above, including
that this is a CRISPR **knockout** screen, so reduced target mRNA is not
evidence the knockout worked.

Walkthrough: [`notebooks/demo_organoid_pipeline.ipynb`](notebooks/demo_organoid_pipeline.ipynb).

### Demo 4 — High-MOI Perturb-seq

Cells carrying several perturbations at once. This demonstrates machinery that
already existed before the genetic-interaction stage: membership assignment and
the joint regression that deconvolves individual effects.

```bash
# ~2 GB from GEO into ./gi_ws (nothing is written inside the repository)
bash scripts/public_datasets/download_datasets.sh yao ./gi_ws
python scripts/public_datasets/convert_yao2024.py \
    --raw ./gi_ws/raw/yao2024 --outdir ./gi_ws/processed --manifest-dir ./gi_ws/manifests

# edit the two paths at the top of the config, then:
perturbseq-pipeline run -c config/example_genetic_interactions_high_moi.yaml
```

**Use of `precomputed_membership`.** Yao deposited per-cell perturbation calls, not
guide UMI counts. The adapter carries those published calls into the membership
contract unchanged and leaves the UMI columns as `NaN` — no guide count is
invented to satisfy a format. When guide UMI counts are available, use
`assignment_mode: high_moi`, which calls guides per cell and builds the same
matrices itself.

**Joint regression.** `obsm['perturbation_membership']` (cells × targets)
and `obsm['guide_membership']` feed one joint model per gene, so a cell carrying
four targets contributes to all four estimates, each adjusted for the others
present, for guide burden, for depth and for lane. Without it, a multi-target
cell would have to be assigned to one target and the rest discarded.

**Outputs.** `tables/regression_effect_matrix.csv` (targets × genes from the
joint membership model), `tables/regression_summary.csv` and
`tables/regression_de.csv`, `tables/regression_design.csv`, and
`tables/interaction_coverage.csv` for the feasibility verdict on every pair.

**Regression gene selection (`regression.genes`).** The shipped config sets
`modules`, which fits the joint model over the gene set the modules stage
selected — a few hundred to a couple of thousand genes, chosen *from this
dataset*, so the regression effect matrix lines up with the modules effect
matrix and the run stays cheap. `all` fits every gene in the matrix instead:
slower and much larger, but the gene set no longer depends on the data, which supports comparisons between samples on the *same* genes. The
conventional-versus-guide-pooled benchmark used `all` for this reason — the two Yao samples would otherwise have been compared on
different selections (58 genes in common). `hvg` is the third option.

`all` is not simply the better choice. On this dataset the regression stage's
own permutation check reports an empirical FDR of **0.951** (guide-pooled) and
**0.807** (conventional) across the whole transcriptome. On the narrower
`modules` selection the same check reports **0.114** on the guide-pooled sample
in the run of this demo, and **0.003** on the conventional sample in the
validation run. Fitting every gene improves comparability but weakens calibration in these
runs; transcriptome-wide calls from `all` should be treated as a ranking rather
than a validated discovery set.

Interpret the `modules` estimates with caution. They are permutation estimates from ten
permutations, so they carry real Monte Carlo error, and the `modules` gene set
is itself chosen from the data, so it moves between runs: an earlier
guide-pooled run reported 0.205 where this one reports 0.114. The gap between
`modules` and `all` is an order of magnitude and is the part worth acting on;
the second digit of either number is not.

**Membership regression calibration.** The two are separate stages with separate nulls, separate resampling
schemes and separate multiple-testing families. The regression stage predates
this work; its permutation-based empirical FDR on a transcriptome-wide gene set
is a pre-existing calibration limitation of that stage, reported here because
it affects interpretation of this demo. The interaction stage's calibration is a
different question, answered on synthetic ground truth and reported in
[`GENETIC_INTERACTION_FINAL_REPORT.md`](docs/GENETIC_INTERACTION_FINAL_REPORT.md)
§5.1: type I error 0.029–0.050 against a nominal 0.05, empirical FDR
0.000–0.052 at BH 0.05, CI coverage 0.947–0.960 against a nominal 0.95.
Neither number says anything about the other. The
setting governs the **regression** stage only: the interaction stage has its
own `genetic_interactions.genes`, which is `modules` either way, so changing it
does not move an interaction estimate.
(The `high_moi_*` guide-calling diagnostics appear only when guides are called
from UMI counts; this demo starts from published per-cell calls, so there is
nothing to diagnose and the tables are correctly absent.)

**Interpretation of the results.** The individual-effect machinery
behaves as it should: of 533 targets whose own gene is measured, **95.1 %** have
a negative own-gene log2 fold change in the guide-pooled high-MOI sample,
against **95.9 %** in the conventional low-MOI sample of the same study. These percentages describe the direction of change, not the proportion of
statistically significant knockdowns — only 31.7 % (high-MOI) and 38.1 % (conventional) are called
down at BH 0.05. The numbers come from the separate
conventional-versus-guide-pooled benchmark in
[`GENETIC_INTERACTION_FINAL_REPORT.md`](docs/GENETIC_INTERACTION_FINAL_REPORT.md)
§5.4, not from this one command. The interaction stage, enabled in the
same config, **refuses every pair** — of
59,839 co-occurring target pairs the most frequent appears in 8 cells, far below
the coverage a four-group contrast needs, and all 200 assessed candidates come
back `INSUFFICIENT_COVERAGE` with zero fitted. **This is the intended result of the demonstration**: this screen supports individual effects and does not support pairwise
interactions, and the stage says which. It does not validate interaction recovery.

Membership-based PS score, lochNESS and distance are computed over membership
states rather than clean single-target groups; with several targets per cell
those summaries mix perturbations and should be read with that in mind.

### Demo 5 — Combinatorial genetic interaction analysis

A designed library where A, B and A+B are deliberate conditions.

```bash
# ~1 GB from GEO
bash scripts/public_datasets/download_datasets.sh norman ./gi_ws
python scripts/public_datasets/convert_norman2019.py \
    --raw ./gi_ws/raw/norman2019 --out ./gi_ws/processed/norman2019.h5ad \
    --manifest ./gi_ws/manifests/norman2019_provenance.json

# edit the two paths at the top of the config, then:
perturbseq-pipeline run -c config/example_genetic_interactions_designed.yaml
```

The config already contains what turns the stage on:

```yaml
genetic_interactions:
  enabled: true
  method: designed
```

**The four groups.** Reference (non-targeting only), A only, B only, A+B. The
additive prediction for each gene is `Y(A) + Y(B) − Y(reference)`; the
interaction is how far the observed A+B sits from it. On the default `lognorm`
scale "additive" means multiplicative in fold change; set
`response_scale: normalized` to test additivity of differences instead. They are
different hypotheses and every output row records which was used.

**Results.** 131 pairs fitted, 1,248 genes, 163,488 hypotheses, 19,912
calls at BH 0.05 — and all 131 come back `EXPLORATORY_ONLY`, not `TESTABLE`,
because this deposit carries no biological-replicate column, so every p-value
here is within-screen evidence rather than replicate-level inference. The stage
labels that rather than letting the reader assume otherwise. Statistical confidence comes from a restricted wild bootstrap
that holds both individual effects and nulls only the interaction — not a
label shuffle, which would remove the main effects too and make any strong pair
look interacting.

| Look at | For |
|---|---|
| `tables/interaction_effect_matrix.csv` | pairs × genes departures; the report's heatmap renders this |
| `tables/interaction_significance.csv` | effect, robust SE, CI, p, FDR per (pair, gene) |
| `tables/interaction_summary.csv` | per pair: calls, omnibus p, `gc_lambda`, minimum detectable effect, pattern |
| `tables/interaction_coverage.csv` | why a pair was or was not fitted |
| report → *Genetic interactions* | the heatmap, the expected-versus-observed panels, the coverage figure |

The expected-versus-observed figure shows pairs with calls beside pairs with
none, so additivity is visible as a result rather than inferred from an absence.

**Scope of the estimate.** Every Norman pair is
`CONSTRUCT_LEVEL`: the double appears as exactly one construct in one gene
order, so what is estimated is **non-additivity of that construct**, not a
construct-independent property of the gene pair. For the same analysis on an
independent screen of a different modality — and for what cross-position
replication can and cannot establish — see the Wessels 2023 results in
[`GENETIC_INTERACTION_FINAL_REPORT.md`](docs/GENETIC_INTERACTION_FINAL_REPORT.md) §5.3.

**Synthetic demonstration without a download:**
[`notebooks/genetic_interactions_demo.ipynb`](notebooks/genetic_interactions_demo.ipynb)
plants known interactions in a synthetic screen, recovers them, and shows two
pairs being refused.

---

## Inputs

Start a config from the documented defaults, or from one of the examples:

```bash
perturbseq-pipeline init-config my_run.yaml
```

| Example | Shows |
|---|---|
| `config/demo.yaml` | one 10x lane, single-guide, the demo's stages on |
| `config/examples/mtx.yaml` | 10x MTX lanes with the default (core) stages only |
| `config/examples/h5ad.yaml` | `.h5ad` input with the optional stages chosen explicitly |
| `config/examples/all_modules.yaml` | every optional stage switched on |
| `config/examples/paired_guide.yaml` | separate GEX and guide matrices, paired-guide assignment, per-lane runs |
| `config/examples/large_hpc.yaml` | scaling, compute and storage settings for a multi-million-cell screen |
| `config/examples/basic_qc_samples.yaml` | several 10x wells, guide FASTQ counting, QC-only checkpoint |
| `config/examples/choose_cell_type.yaml` | the bundled CHOOSE slice, cell-type-specific analysis |
| `config/examples/organoid_choose.yaml` | the bundled CHOOSE slice, organoid analyses |
| `config/example_genetic_interactions_designed.yaml` | a designed combinatorial library (Norman 2019), pairwise interactions |
| `config/example_genetic_interactions_high_moi.yaml` | a random high-MOI screen (Yao 2024), membership regression and interaction feasibility |

`input.mode` is `auto` by default and follows whichever of `mtx_dirs`, `h5ad`
or `samples` is set; `mtx` and `h5ad` force one layout.

### Option 1 — 10x count matrices

Every directory needs `barcodes.tsv.gz`, `features.tsv.gz` and `matrix.mtx.gz`.
The applicable layout depends on how the run was quantified.

#### 1.1 Guides and gene expression in one matrix

The CellRanger layout: one directory per lane, holding both `Gene Expression`
and guide (`Custom` / `CRISPR Guide Capture`) features, told apart by the third
column of `features.tsv.gz`. This is the ESC TF Perturb-seq screen.

```yaml
input:
  mode: mtx
  mtx_dirs:
    S1lane1: /path/to/filtered_feature_bc_matrix_S1lane1
    S1lane2: /path/to/filtered_feature_bc_matrix_S1lane2
metadata:
  file: my_samples.csv
cluster:
  batch_key: lane_id     # Harmony correction across lanes
```

The pipeline splits the two feature classes itself. If the input uses another name for the guide feature class, set `input.guide_feature_types`.

#### 1.2 Gene expression and guides quantified separately

The STARsolo layout: each lane has two independent MTX directories, and
`features.tsv.gz` carries no usable class column — guides are often labelled
`Gene Expression` too, so there is nothing to split on. This is the THP-1 /
M0 / M1 screen:

```
count_matrices/{THP1,M0,M1}/{ch_1,ch_2}/
  GEX/filtered/    <- genes, called cells only
  sgRNA/raw/       <- guides, the entire barcode whitelist```

Add `guide_mtx_dirs` alongside `mtx_dirs`, **using the same lane keys**:

```yaml
input:
  mode: mtx
  mtx_dirs:                                     # gene expression
    THP1_ch1: /path/THP1/ch_1/GEX/filtered
    M0_ch1:   /path/M0/ch_1/GEX/filtered
    M1_ch1:   /path/M1/ch_1/GEX/filtered
  guide_mtx_dirs:                               # guide counts, same keys
    THP1_ch1: /path/THP1/ch_1/sgRNA/raw
    M0_ch1:   /path/M0/ch_1/sgRNA/raw
    M1_ch1:   /path/M1/ch_1/sgRNA/raw
  var_names: gene_symbols

guides:
  # Strip only a trailing _<number>, so multi-token targets survive:
  #   ADGRV1_1 -> ADGRV1, gene_desert_1 -> gene_desert, non-targeting_20 -> non-targeting
  # The default first-delimiter split would give a target called "gene".
  target_regex: '^(.+)_\d+$'
  ntc_patterns: ["^non[-_.]?targeting$"]

metadata:
  file: my_samples.csv
cluster:
  batch_key: lane_id
```

Three things worth knowing about this layout:

**The keys must match exactly.** A lane in one mapping and not the other is
rejected at config load, rather than after a long read.

**The guide matrix is usually much larger than the cell set.** STARsolo emits
guide counts over the whole barcode whitelist — 737,280 barcodes against 36,364
called cells in the THP-1 run. The pipeline subsets it to the barcodes in the
expression matrix, filling any missing ones with zeros rather than dropping
those cells, and logs the match rate per lane (it was 100% for all three THP-1
channels). No overlap at all is an error, since that almost always means the two
matrices use different barcode formats; a bare-versus-`-1` suffix mismatch is
reconciled automatically first.

**Use called cells for GEX and available guide counts for the guide matrix.** In the THP-1
tree that is `GEX/filtered` and `sgRNA/raw` — `sgRNA` has no `filtered` output.

Check guide naming before a full run:

```bash
python -c "
from perturbseq_pipeline.config import Config
from perturbseq_pipeline.guides import parse_target_genes, is_non_targeting
cfg = Config.from_yaml('config/my_run.yaml')
names = ['ADGRV1_1', 'gene_desert_3', 'non-targeting_20']
t = parse_target_genes(names, cfg.guides)
print(dict(zip(names, t)), dict(zip(t, is_non_targeting(t, cfg.guides))))"
```

When guide ids do not encode the target at all (10x Flex CRISPRi libraries name
guides by transcription start site), point `guides.target_feature_column` at
the guide-feature column that does, e.g. `target_gene_name`; values listed in
`guides.ignored_target_values` become `unassigned`.

#### 1.3 Per-lane and combined runs

```bash
perturbseq-pipeline run -c my_run.yaml --lane S1lane1            # -> <outdir>/samples/S1lane1
perturbseq-pipeline run -c my_run.yaml --combined-subdir combined # -> <outdir>/combined
```

With `input.cell_id_format: prefix` cells are named `<lane>_<barcode>` in both,
so a per-lane object is an exact row subset of the combined object.

### Option 2 — an existing `.h5ad`

Guide information can arrive five ways; the pipeline detects them in order:

```yaml
input:
  mode: h5ad
  h5ad: /path/to/my_data.h5ad

  # (a) guide features already in var['feature_types'] — nothing else needed
  # (b) a companion guide count matrix:
  guide_h5ad: /path/to/my_guides.h5ad
  # (c) a pre-computed per-cell label, e.g. a Seurat 'genotype' column:
  guide_obs_column: genotype
  # (d) a barcode -> guide table (the PS_python demo layout):
  guide_table: BARCODE_10x_Merged.txt
  # (e) the study published per-cell CALLS, not guide counts. Set
  #     guides.assignment_mode: precomputed_membership and point the adapter at
  #     either obsm['perturbation_membership'] (already there) or an obs column:
  #       guides.precomputed.obs_column: perturbations
  #       guides.precomputed.delimiter: ","

  # Seurat exports often keep counts in X and log values in a layer:
  normalized_layer: logcounts
  # ...or use "X" when the object holds only normalized values and no counts:
  # normalized_layer: "X"
```

A barcode table lists one row per detected guide per cell, so a cell with two
guides appears twice. The pipeline resolves those with the **same dominance rule
as the count-matrix path** (top guide must clear `guides.min_umi` and beat the
runner-up by `guides.dominance_ratio`) rather than keeping whichever row came
last, which would pick a guide at random for every multiplet.

### Option 3 — several 10x wells, QC checkpoint only

For a new sequencing run, initial assessment often focuses on data yield and quality.
A `samples:` block lists the wells, `run.stop_after: qc` runs a QC-only stage
and stops: per-well expression QC with MAD or fixed thresholds, Scrublet
doublet scores and guide-derived multiplet flags (flagged, never removed),
guide UMIs counted straight from the feature FASTQs or taken from a matrix, and
one all-cells `.h5ad` plus one expression-QC-pass `.h5ad` with a QC report.
`config/examples/basic_qc_samples.yaml` is a complete example.

### Sample metadata

**Required for any run spanning more than one lane.** One row per lane, joined
on `lane_id`; every column is merged into `adata.obs` and travels with the
output `.h5ad`.

```csv
lane_id,sample,lane,cell_line,condition,replicate
S1lane1,S1,1,ESC,TF_screen,1
S1lane2,S1,2,ESC,TF_screen,1
```

### What the optional modes need on top

The three input layouts above are all any run needs. Each optional mode asks
for **one more piece of information**, and declines with a reason when it is
absent rather than inventing it.

| Mode | Extra input | Where it comes from | Without it |
|---|---|---|---|
| cell-type (`--cell-type`) | a cell-identity label per cell | `cell_type.annotation.column` — a column of the input `.h5ad`'s `obs` | the stage is skipped. Identities are **never** inferred from clusters |
| replicate-aware (`replicate.enabled`) | an experimental-unit label per cell | `replicate.unit_column`, with `unit_kind` naming what a unit *is* (`pool`, `organoid`, `well`, …) | cell-level p-values are reported as exploratory; replicate-level contrasts are declined |
| organoid (`--organoid`) | the design columns | `organoid.design.pool_column`, `batch_column`, and optionally `organoid_column`, `clone_column`, `replicate_column` | each analysis that needs a missing column is marked `NOT SUPPORTED` in `tables/organoid_feasibility.csv`, with the missing requirement named |
| high-MOI (`assignment_mode: high_moi`) | nothing extra — guide UMI counts are enough | the supplied guide matrix | n/a |
| published per-cell calls (`precomputed_membership`) | the calls themselves | `obsm['perturbation_membership']`, or `guides.precomputed.obs_column` + `delimiter` | the run cannot start; no guide count is fabricated |
| genetic interactions (`genetic_interactions.enabled`) | a membership matrix and a control set | written by any assignment mode; `guides.ntc_label` names the non-targeting guides | the stage raises rather than guessing. `batch_key` and `replicate_key` are optional; without a replicate key every pair is labelled `EXPLORATORY_ONLY` |

Two of these are worth saying twice. **A cell identity must be supplied, not
derived** — clustering a perturbation screen and calling the clusters cell types
would make the identity a function of the perturbation, which is the thing being
tested. And **`organoid.design.organoid_column` left unset is a valid answer**:
if organoids were pooled before dissociation, no column identifies one, and
pointing the field at the pool column would be fabricating metadata.

```yaml
# the minimum for each, on top of a working single-guide config
cell_type:
  enabled: true
  annotation: {column: my_celltype_column}

replicate:
  enabled: true
  unit_column: my_pool_column
  unit_kind: pool

organoid:
  enabled: true
  design: {pool_column: my_pool_column, batch_column: my_batch_column}

genetic_interactions:
  enabled: true
  method: designed          # or high_moi, or auto
```

---

## Outputs

```
results/<run>/
├── report.html                      # deliverable 2 — self-contained
├── report.md                        # the same content, figures by relative path
├── processed.h5ad                   # deliverable 1 — includes the guide matrix
├── processed_all_cells.h5ad         # every loaded cell, before QC filtering
├── figures/                         # deliverable 3
│   ├── qc/                          # cell QC, before and after filtering
│   ├── guides/                      # Perturb-seq guide QC (+ pair status in pair mode)
│   ├── clustering/                  # PCA, UMAPs, cluster composition
│   ├── perturbation/
│   │   ├── perturbation_volcano.png
│   │   ├── perturbation_waterfall.png
│   │   └── per_gene/                # EVERY target, not just those in the report
│   ├── enrichment/  modules/  ps_score/  lochness/
│   ├── distance/  distance_space/
│   ├── cell_type/  context_scores/  # --cell-type
│   ├── organoid/  development/  atlas/   # --organoid
│   └── genetic_interactions/        # only when the stage is enabled
├── tables/                          # CSVs for all report tables
│   ├── qc_steps.csv  guide_assignment.csv  clusters.csv  perturbation.csv
│   ├── perturbation_distance.csv  phenotype_modules.csv  perturbation_meta.csv
│   ├── cell_type_{differential,context_specificity,summary,coverage,skipped}.csv   # --cell-type
│   ├── context_{ps_score,lochness,distance,similarity,calibration}.csv             # --cell-type
│   ├── organoid_{composition,differential_abundance,phenotype_split,feasibility}.csv  # --organoid
│   ├── trajectory_*.csv  regulatory_program*.csv  atlas_*.csv                      # --organoid
│   ├── regression_{effect_matrix,summary,de,design}.csv   # high-MOI, regression.enabled
│   ├── interaction_{coverage,effect_matrix,significance,summary,qc}.csv   # stage 5c
│   ├── module_status.csv            # one row per stage: completed / skipped / disabled
│   └── compute_profile.csv          # seconds and memory per stage
├── logs/  run.log + resolved_config.yaml + run_manifest.json
└── <run>_results.tar.gz             # shareable bundle, matrices excluded
```

### The run manifest

`logs/run_manifest.json` records what ran, from which code, on which inputs:

| Field | Contents |
|---|---|
| `git` | branch, commit, whether the tree had uncommitted changes |
| `execution` | the exact command line, interpreter and working directory |
| `config_path`, `resolved_config` | the config given and the fully resolved copy |
| `random_seed` | `run.seed` |
| `input` | every input path with existence and size, the lanes actually loaded, metadata and pair-reference files |
| `guides.assignment_mode` | `single_guide`, `dual_guide_pair`, `high_moi` or `precomputed_membership` |
| `enabled_modules` | the `enabled` flag of every optional stage |
| `module_status` | per stage: `completed`, `skipped` (with the reason), or `disabled`, and seconds spent |
| `execution_mode`, `compute` | STANDARD or LARGE; backend, workers, CPUs seen, GPU present |
| `environment` | host, conda env, SLURM job, package versions |

The same facts appear in the report's *Run provenance* section, and
`logs/module_status.json` is updated after every stage so a failed run still
shows how far it got.

### The guide barcode table

Every run also exports the guide count matrix as a long `barcode -> guide`
table (`<run>_guide_barcodes.txt`) — the format
[PS_python](https://github.com/weili-lab/PS_python) consumes. It was verified to
reproduce that project's `BARCODE_10x_Merged.txt` exactly: filtering the matrix
at >= 3 UMIs matches the original on per-cell totals and guides-per-cell for
100% of shared cells.

```yaml
output:
  write_guide_table: true
  guide_table_min_umi: 3
```

Two deliberate differences: the `gene` column uses the pipeline's target parser
(so `CD81.2` collapses to `CD81` instead of becoming its own target), and an
`assignment` column carries the pipeline's dominance-rule call so consumers get
the same per-cell answer. Rows are ordered with the dominant guide last, so even
a naive "last row wins" reader lands on the right guide. See
[`docs/ps_python_proposal.md`](docs/ps_python_proposal.md).

### The results archive

Every run bundles its outputs into one `.tar.gz` — the report, all figures,
tables and logs, with the `.h5ad` matrices left out so the archive stays small
enough to email or attach to a GitHub release. It unpacks into a single
directory named after the run.

```yaml
output:
  archive: true                 # set false to skip
  archive_name: null            # defaults to <run.name>_results.tar.gz
  archive_exclude: ["*.h5ad", "*.h5", "*.loom", "*.tar.gz"]
```

Patterns are matched against paths relative to the run directory (and against
bare filenames), so `"figures/perturbation/per_gene/*"` would drop just the
per-target figures.

Large outputs can be redirected off local disk (useful on Colab):

```yaml
output:
  large_file_dir: "/content/drive/MyDrive/.../pipeline"
  large_file_threshold_mb: 50
```

### The processed `.h5ad`

| Slot | Contents |
|---|---|
| `X`, `layers['lognorm']` | log1p of library-size-normalized counts |
| `layers['counts']` | raw integer counts |
| `obsm['guide_counts']` | the raw guide count matrix, sparse (cells x guides) |
| `uns['guide_names']`, `uns['guide_target_genes']` | guide IDs and their parsed targets |
| `uns['guide_scaffolds']`, `uns['guide_pair_ids']` | scaffold class and construct id per guide, when known |
| `obs['target_gene']` | assigned target, or `ambiguous` / `unassigned` / `non-targeting` |
| `obs['perturbation_class']` | `targeting` / `non-targeting` / `ambiguous` / `unassigned` |
| `obs['guide_id']`, `top_guide_count`, `second_guide_count` | guide-call diagnostics |
| `obs['guide_assignment_mode']`, `pair_assignment_status`, `guide_A_*`, `guide_C_*` | pair-mode call and per-slot detail |
| `obsm['perturbation_membership']`, `obsm['guide_membership']`, `uns['membership_targets']` | high-MOI mode: cells x targets and cells x guides membership (sparse, 0/1) and the target column names |
| `obs['n_guides_assigned']`, `n_targets_assigned`, `n_guides_called`, `is_ntc_only` | high-MOI mode: membership counts per cell (`n_guides_called` = before the per-cell cap) |
| `tables/enrichment_pseudo_targets.csv`, `enrichment_pseudo_summary.csv` | high-MOI mode: non-targeting guides tested as negative-control pseudo-targets and the empirical false-positive rate |
| `obsm['ps_score_membership']`, `obsm['lochness_membership']` | high-MOI mode: per-(cell, carried target) PS and lochNESS scores (sparse); `obs['ps_score']` / `lochness_self` = the primary target's value |
| `tables/regression_*.csv` | high-MOI mode with `regression.enabled`: joint membership regression (effects adjusted for co-carried targets), permutation-calibrated FDR; `modules.effect_source: regression` builds the modules from it |
| `obs['cell_type']` | `--cell-type`: the resolved cell identity, copied from the configured column — not inferred |
| `obs['experimental_unit']` | `replicate.enabled`: the resolved unit label, with what a unit *is* recorded in the manifest |
| `tables/cell_type_*.csv`, `context_*.csv` | `--cell-type`: per-identity differential expression, how context-specific each target is, which contrasts were testable, and which were skipped with the reason |
| `tables/organoid_*.csv`, `trajectory_*.csv`, `regulatory_program*.csv`, `atlas_*.csv` | `--organoid`: composition versus transcriptional response, differential abundance, developmental trajectories, cell-type-specific regulatory programs and the integrated atlas. `organoid_feasibility.csv` carries one row per analysis with a verdict and, when refused, the missing requirement |
| `tables/interaction_*.csv` | `genetic_interactions.enabled`: coverage and feasibility for **every** candidate pair, the pairs × genes departure matrix for the fitted ones, per-(pair, gene) effect / robust SE / CI / p / FDR, a per-pair summary, and run-level diagnostics. A refused pair appears in `interaction_coverage.csv` with its reason and is **absent** from the effect matrix — never written as a zero |
| `obs['total_guide_counts']`, `n_guides_detected` | guide depth; `n_guides_detected` is a detection count, not viral MOI |
| `obs['leiden']`, `obsm['X_umap']` | clustering and embedding |
| `obs['ps_score']`, `lochness_self`, `obsm['X_lda_umap']` | per-cell scores from the optional stages |
| `obs[...]` | all sample metadata columns |

Column and key names that would be illegal or fragile in HDF5 (a target such as
`LIPA (rs1412444)` becomes `lochness_LIPA__rs1412444_`) are sanitised on write;
the original names stay in the tables and the mapping is stored in
`uns['column_name_mapping']` and next to the file as
`<stem>_column_name_mapping.csv`.

### One file, both matrices

The guide counts live **inside** the processed `.h5ad`, in
`obsm['guide_counts']`, so a run is a single file rather than a pair that can
drift apart. They sit in `obsm` rather than being concatenated onto `var`
because guide counts are not gene expression: putting them in `var` would feed
them to normalization, HVG selection and scaling along with the genes.

They stay sparse — on the THP-1 run that is 7.2M non-zeros in a 103,151 x 694
matrix, about 58 MB in memory against 286 MB dense. `obsm` also keeps the rows
tied to the cells through any subsetting, which two separate files do not.

```python
import scanpy as sc
adata = sc.read_h5ad("results/my_run/processed.h5ad")
guides = adata.obsm["guide_counts"]          # sparse, cells x guides
names  = adata.uns["guide_names"]            # column labels
```

A merged object can be fed straight back to the pipeline — the reader detects
`obsm['guide_counts']` and rebuilds the guide matrix, no companion file needed.

```yaml
output:
  merge_guides_into_h5ad: true   # guides inside the processed .h5ad
  guide_obsm_key: guide_counts
  write_guide_h5ad: false        # also write the old separate file
```

---

## Guide calling

For each cell the pipeline takes the highest and second-highest guide counts and
applies one rule:

```python
assigned = (
    top >= guides.min_umi
    and top > guides.dominance_ratio * second
    and (guides.max_second_umi < 0 or second <= guides.max_second_umi)
)
```

| Condition | Label in `obs['target_gene']` |
|---|---|
| top count is 0 | `unassigned` |
| top ≥ `min_umi`, top > `dominance_ratio` × second, and second within `max_second_umi` | the guide's target gene |
| anything else | **`ambiguous`** |

There is no separate "ambiguous threshold" — `ambiguous` is the fallback when a
cell *has* guide counts but fails the rule, either because its best guide is too
weak or because the runner-up is too close to it.

```yaml
guides:
  assignment_mode: single_guide  # or dual_guide_pair, see below
  min_umi: 3            # the top guide must reach this many UMIs
  dominance_ratio: 2.0  # ...and exceed the runner-up by this factor
  max_second_umi: -1    # hard cap on the runner-up; -1 disables the gate
  detection_threshold: 3         # MOI statistics only — NOT used for assignment
  target_split_delims: ["_", "-", "."]   # AFF4_P1P2_1 -> AFF4
  target_regex: null             # override when targets contain a delimiter
  ambiguous_label: ambiguous     # the strings written into obs
  unassigned_label: unassigned
  ntc_label: non-targeting
```

### Paired-guide mode

Dual-guide libraries put one guide on a scaffold-A vector position and one on
a scaffold-C position; the single-guide rule labels every such cell
`ambiguous` by design. `dual_guide_pair` applies the same gate **within each
scaffold class** and then interprets the pair:

```yaml
guides:
  assignment_mode: dual_guide_pair
  pair_assignment_primary: true
  pair_reference: guide_reference.csv   # optional: guide_id, target, scaffold, construct id
  scaffold_classes: [A, C]
  require_complete_pair: true
  ntc_partner_policy: ambiguous         # targeting + NTC without a designed construct
```

| `pair_assignment_status` | `perturbation_class` |
|---|---|
| `pair_targeting` (same designed target in both slots) | `targeting` |
| `pair_non_targeting` (two non-targeting guides) | `non-targeting` — the primary control |
| `pair_targeting_plus_ntc` (designed target + NTC construct) | `targeting`, or `ambiguous` when `designed_targeting_plus_ntc_primary: false` |
| `dual_target_ambiguous`, `incomplete_pair`, `ambiguous_scaffold_*`, `unknown_guide`, `below_min_umi`, `unresolved_pair` | `ambiguous` |
| `no_guide` | `unassigned` |

Downstream stages see only `target_gene` and `perturbation_class`, so they run
unchanged. Pair-mode runs add per-lane pair QC, per-target ECDFs and a
single-guide diagnostic to the report. Details and every status are in
[`docs/paired_guide_assignment.md`](docs/paired_guide_assignment.md).

### Tuning the ambiguous rate

**`dominance_ratio` controls ambiguous assignments.** At 2.0 a cell with counts 40 and
25 is ambiguous (40 < 50); at 1.5 it would be assigned. That one value drives
most of the ambiguous rate — 24% of cells on the ESC screen. The prototype
notebooks used 1.2 in one and 2.0 in the other, which is why it is an explicit
key rather than a number buried in the code.

`min_umi` matters less on deeply sequenced guide libraries, where the top guide
is usually far above 3, but raising it is the right move when guide capture is
shallow and low-count calls are unreliable.

Watch out for **`detection_threshold`**, which looks similar but is only used for
the guides-per-cell and MOI statistics in the QC section. Changing it does not
move a single assignment.

### Removing droplet multiplets

A cell carrying genuine counts of a *second* guide is usually two cells in one
droplet. The dominance ratio alone does not catch those, because a ratio scales
with sequencing depth: at `dominance_ratio: 2.0` a cell with 1,000 and 100 UMIs
passes, even though 100 UMIs of a second guide is real signal rather than
ambient. `max_second_umi` puts an absolute cap on the runner-up, which does not
scale.

It is **off by default** (`-1`). To calibrate it, the THP-1 M0_ch1 channel was
compared against that study's own published cell set, which keeps only cells
strictly expressing one sgRNA (14,156 of 48,554 cells):

| Setting | Cells assigned | Recall | Precision | F1 |
|---|---|---|---|---|
| `-1` (off) | 30,208 | 0.970 | 0.455 | 0.619 |
| `max_second_umi: 5` | 12,345 | 0.832 | 0.954 | 0.889 |
| **`max_second_umi: 8`** | **14,580** | **0.920** | **0.893** | **0.906** |
| `max_second_umi: 10` | 15,563 | 0.942 | 0.857 | 0.897 |

Raising `dominance_ratio` instead does **not** work as well — its best setting
(20) reaches only F1 0.817, because it cannot distinguish a deep singlet from a
deep doublet. The two knobs address different things and are worth setting
independently.

Note this is a property of the *library and chemistry*, not a universal
constant: the runner-up count on Seurat-retained cells had a median of 3 and a
99th percentile of 16, whereas rejected cells sat at a median of 33. Re-derive
it for a new dataset rather than copying the number.

### What happens to ambiguous cells

They are **kept** in the object and counted in the report, but excluded from
perturbation testing and from *both* control groups. So loosening
`dominance_ratio` does not merely relabel cells — it moves them into the tested
populations. On the four-lane run that category holds 27,566 cells (25.4%),
so the setting has real leverage over every downstream result.

One place ambiguous cells still act is **clustering**, which by default runs on
all QC-passing cells. Multiplets pass gene-expression QC and fragment the
embedding into many small clusters (on M0_ch1, 123 instead of 37).

`cluster.assigned_only: true` splits the run into two objects rather than
discarding anything:

| | Cells | Written as | Used for |
|---|---|---|---|
| all cells | every QC-passing cell | `<name>_all_cells.h5ad` | the `all_cells_*` UMAPs, where ambiguous/unassigned cells are visible |
| analysed | guide-assigned singlets | `<name>.h5ad` | clustering, perturbation, enrichment, PS scores, lochNESS, distance |

Each is embedded independently and is internally complete, so **cluster labels
do not carry across the two files**. Set `output.write_unfiltered_h5ad: false`
to keep the figures but skip the extra (large) matrix.

The same rule is applied when guides arrive as a barcode table
(`input.guide_table`), reading the same two keys, so a run from a count matrix
and a run from a barcode table produce identical per-cell calls.

### Knockdown mask

`knockdown_filter` marks targeting cells whose own target mRNA is not reduced.
What that establishes depends on the modality: for CRISPRi and CRISPR knockdown
a drop in target mRNA is the intended effect, but for CRISPR **knockout** a
frameshifted transcript can persist, so unchanged mRNA is not evidence the edit
failed and reduced mRNA is not proof it succeeded. Read the mask as a
transcript-level observation, and consider the assay modality before interpreting it as
perturbation efficacy.

It **removes nothing**: every analysis still runs on all cells, so section 3's
perturbation strength stays an independent estimate. The mask and those
estimates are written side by side for the final filtering:

| Where | Contents |
|---|---|
| `obs['kd_ratio']` | target expression / mean in the baseline cells (`control`) of the same context |
| `obs['kd_status']` | `knockdown`, `escaper`, `failed_group`, `low_control_expression`, `not_measured`, `non_testable`, `unfiltered_context`, `control`, `untouched` |
| `obs['kd_keep']` | False for the marked statuses (`escaper`, `failed_group`, `low_control_expression`, `not_measured`) |
| `obs['pert_log2fc_ntc']`, `pert_ks_fdr_ntc`, … | section-3 estimates for the cell's target |
| `tables/knockdown_filter.csv` | one row per target × context, with both views |

Per group: (1) pass if the mean `kd_ratio` < `max_mean_ratio`, i.e. mean
target-cell over mean control expression (a median would be 0 for any target
detected in under half of the cells, knockdown or not); (2) in a passing group,
mark cells with `kd_ratio` >= `max_cell_ratio` as escapers; (3) groups under
`min_cells` are `non_testable` and left unmarked. `mode` sets the group:
`pooled` (per target, cell-weighted mean across contexts), `per_context` (per
target × context), or `any_context` (step 1 per context with
`max_mean_ratio_any`; a target that passes anywhere is filtered only in its
passing contexts and keeps every cell elsewhere). The control baseline is per
context in every mode whenever `context_key` is set.

`control` picks the baseline cells: `ntc` (non-targeting cells) or, in
`high_moi` mode only, `non_carriers` (targeting cells that do not carry the
target, the same `other` control the statistics stages use). The default `null`
means `non_carriers` in `high_moi` mode, where NTC-only cells are few and carry
fewer guides than the cells they are compared with, and `ntc` otherwise.

The default is `mode: pooled` with `context_key: null`: one baseline over all
control cells and one group per target, so `enabled: true` runs as is. With
several cell lines or conditions, set `context_key` and, if knockdown may
differ between them, `mode: per_context`:

```yaml
knockdown_filter:
  enabled: true
  mode: per_context
  context_key: cell_line
```

```python
final = adata[adata.obs["kd_keep"] & (adata.obs["perturbation_class"] != "ambiguous")]
```

`method: count_model` replaces steps 1-2 with a negative-binomial mixture on
the target's raw counts (`layers['counts']`; the run stops if the first 10,000
cells of that layer are not non-negative integers). Each target cell is either
unperturbed (an escaper), with the mean and overdispersion of its context's
controls scaled by its library size, or knocked down to a fraction `rho` of
that mean. Maximum likelihood fits `rho` and the escaper fraction per group. The group passes
when `rho < max_rho`, so escapers no longer dilute the test, and the escaper
fraction is below `max_escaper_fraction` (0.5: most cells must be knocked down;
without it, a group with no knockdown can be fitted as a near-zero majority plus
escapers, which passed 1.7% of null groups built from Nadig control cells), and a cell is an
escaper when `obs['kd_escaper_prob']` reaches `min_escaper_prob`. The table
gains `rho`, `escaper_fraction`, `control_mean_counts` and `control_dispersion`.
The dispersion is shared across genes as in DESeq2: each gene's estimate from
its context's controls is shrunk toward a trend over all genes, weighted by how
noisy it is (measured by splitting the controls in half). This helps when a
context has few controls (about 20-35% lower error at 30-100 cells in
simulation) and changes little with thousands.
The ratio cut calls every cell with a single count an escaper when the target is
weakly expressed. The count model does not: a single count is weak evidence,
so the posterior stays near the escaper fraction and such cells are left as
knockdowns. The posterior is calibrated but conservative: when escaper and
knocked-down counts overlap, many escapers stay below the 0.9 cut.

Non-targeting guides are detected by pattern (`non`, `non_targeting`, `NTC`,
`scramble`, …) via `guides.ntc_patterns` and used as the preferred control group.

---

## High-MOI assignment

Everything above assigns **one** target per cell. When cells carry several, the
dominance rule is the wrong question: there is no runner-up to beat. `high_moi`
mode asks a different one — *is this guide present at all?* — once per guide per
cell, and keeps every answer.

The default `threshold` method:

```python
member = umi >= max(high_moi.min_umi, high_moi.min_frac_of_top * top_umi_in_cell)
```

The floor stops low-level crosstalk becoming a perturbation; the fraction-of-top
term scales that floor with how deeply the cell was sequenced, so a deep cell
does not accumulate spurious members.

| Then, per cell | Result |
|---|---|
| more than `max_guides_per_cell` called | the whole cell is dropped — a cell "carrying" 40 guides is a droplet artefact, not a 40-fold perturbation |
| fewer than `min_guides_per_cell` | dropped |
| otherwise | every called guide is kept, and the cell contributes to every one of its targets |

```yaml
guides:
  assignment_mode: high_moi
  ntc_label: non-targeting
  high_moi:
    method: threshold        # or knee, fishash, poisson_gauss
    min_umi: 10              # absolute floor
    min_frac_of_top: 0.02    # ...and at least this fraction of the cell's top guide
    max_guides_per_cell: 30  # above this the cell is dropped as a multiplet
    min_guides_per_cell: 1
    ntc_pseudo_targets: true # test NTC guides as if they were targets
    membership_obsm_key: perturbation_membership
    guide_membership_obsm_key: guide_membership
```

`knee` takes the largest log1p drop between consecutive ranked guides in each
cell instead of a fixed cut, which suits libraries whose depth varies a lot.
`fishash` and `poisson_gauss` fit a background model per guide. Four methods,
one output contract: a sparse cells × targets 0/1 matrix in
`obsm['perturbation_membership']`.

**`ntc_pseudo_targets` provides a negative-control check.** Non-targeting guides are carried
through as if they were real targets, so the stages that follow report how often
a guide with nothing to perturb produces a signal. That rate is written to
`tables/enrichment_pseudo_targets.csv`.

**What changes downstream.** `obs['target_gene']` still exists — it is the
cell's highest-UMI target — but the statistical stages stop using it and read
the membership matrix instead. Read PS score, lochNESS and distance in this mode
knowing they summarise a *membership state*, not a clean single-target group: a
cell carrying four targets contributes its mixture to all four.

### The joint membership regression

Assigning a multi-target cell to one target throws away the rest and lets their
effects can be attributed to the retained target. The regression uses all available memberships. One model
per gene, every target a column:

```
lognorm_g  ~  1 + membership (all targets) + n_guides + log(total_counts) + lane
```

so a cell carrying A, B and C informs all three coefficients, each adjusted for
the others being present. Membership coefficients are ridge-penalised; the
intercept and covariates are not. Significance comes from permutation, and the
stage reports an **empirical FDR** — how often permuted data clear the same cut.

```yaml
regression:
  enabled: true          # needs high_moi or precomputed_membership
  genes: modules         # or hvg, or all — see Demo 4 on what 'all' costs
  min_cells: 10          # a target needs this many carriers to get a column
  ridge_alpha: 1.0
  n_permutations: 10
  n_guides_covariate: true   # guide burden, so "carries more guides" is not an effect
  depth_covariate: true
  batch_key: lane_id
  fdr_alpha: 0.05
  fdr_scope: global
```

Read that empirical FDR before quoting a call set — on a transcriptome-wide gene
selection it can be high enough to make the list a ranking rather than a set of
discoveries. Full method in
[`docs/high_moi_assignment.md`](docs/high_moi_assignment.md).

---

## Cell-type and organoid analysis

The stages so far pool every cell carrying a perturbation. That is right for a
cell line and wrong for a tissue, where the same perturbation can do one thing
in one cell type and nothing in another, and where an apparent expression change
can be a change in *which cells are there* rather than in what any cell is doing.

### Cell-type mode

Every perturbation is re-tested **within** each identity, and the results are
compared across identities to score how context-specific each target is.

| Decision | Rule |
|---|---|
| is this target × identity testable? | at least `min_cells_per_group` perturbed and `min_control_cells` control cells in that identity |
| not testable | written to `tables/cell_type_skipped.csv` with the reason — never silently dropped |
| which control? | `control: ntc` (preferred) or `other` |
| which genes? | `genes: hvg` (the clustering HVGs, capped at `max_genes`) or `all` |

```yaml
cell_type:
  enabled: true
  annotation: {column: my_celltype_column}  # supplied, never inferred
  min_cells_per_group: 30
  min_control_cells: 30
  control: ntc
  genes: hvg
  max_genes: 2000
  fdr_alpha: 0.05

context_scores:          # the same per-cell scores, computed per identity
  enabled: true
  representation: X_pca
  min_cells: 30
  n_permutations: 200
  distance: true
  compute_mmd: true
  ps_score: false        # these two are expensive; off unless asked for
  lochness: false
  phenotype_modules: true
```

**Context specificity is a comparison, not a per-identity p-value.** A target
significant in one identity and not in another may simply have had more cells
there. The stage reports the effect in each identity alongside the coverage that
produced it, so "specific" can be separated from "underpowered".

### Replicate awareness

Cells in one identity are not independent replicates of each other — they came
from the same dissociation. Supply an experimental unit and the contrasts move
to the unit level.

```yaml
replicate:
  enabled: true
  unit_column: my_pool_column
  unit_kind: pool        # name what a unit IS: pool, organoid, well, animal
  block_column: my_batch_column
  min_replicates: 3
  min_cells_per_sample: 20
  method: paired_t
  leave_one_out: true    # does one unit carry the result?
```

Without a unit column the cell-level p-values are reported and **labelled
exploratory**, and replicate-level contrasts are declined with a reason rather
than returned as negative results.

### Organoid mode

`--organoid` includes `--cell-type` and adds the questions a tissue model raises:
composition versus transcriptional response, developmental trajectories,
cell-type-specific regulatory programs, and an integrated atlas.

```yaml
organoid:
  enabled: true
  design:
    pool_column: my_pool_column      # a pool is NOT an organoid
    batch_column: my_batch_column    # differentiation run, not sequencing lane
    organoid_column: null            # unset when organoids were pooled
    clone_column: null               # unset when no clone barcode was read out
    kind: auto                       # mosaic or uniform, decided from the data
  min_units: 3
  min_cells_per_unit: 20
  differential_abundance: true
  compositional_distance: true
  phenotype_split: true              # composition vs transcription
```

**The feasibility table records analysis eligibility.** Before computing anything the stage
writes one row per analysis to `tables/organoid_feasibility.csv` with a verdict
and, when refused, the requirement that is missing. On the bundled CHOOSE slice
that reads:

| Analysis | Verdict |
|---|---|
| `differential_abundance` | SUPPORTED WITH CAVEATS — 11 units hold both arms; proportions are compositional, so a rise in one population can be a fall in another |
| `organoid_heterogeneity` | NOT SUPPORTED — *a pool of organoids is not an organoid* |
| `clonal_analysis` | NOT SUPPORTED — no clone or lineage barcode present |
| `lineage_tracing` | NOT SUPPORTED — a transcriptional "lineage" label is a cell state, not a traced lineage, and pseudotime is not lineage information |
| `non_cell_autonomous` | NOT SUPPORTED — needs spatial data or organoid-resolved sampling with a measured mutant fraction |

Four of five refused, each naming what would be needed. Details in
[`docs/cell_type_analysis.md`](docs/cell_type_analysis.md),
[`docs/context_scores.md`](docs/context_scores.md),
[`docs/replicate_analysis.md`](docs/replicate_analysis.md),
[`docs/organoid_analysis.md`](docs/organoid_analysis.md),
[`docs/trajectory_and_programs.md`](docs/trajectory_and_programs.md) and
[`docs/atlas.md`](docs/atlas.md).

---

## Genetic interaction analysis

Every stage above estimates one effect per target. This one estimates what two
targets do that neither explains, for each downstream gene:

```
I = Y(A and B) − Y(A alone) − Y(B alone) + Y(reference)
```

fitted as the product-term coefficient of a model that also carries both main
effects, the covariates, and — in a random high-MOI screen — the main effects of
the targets that co-occur with the pair, ridge-penalised.

**The null is additivity on a stated scale.** On the default `lognorm` scale
additive means multiplicative in fold change; `response_scale: normalized` tests
additivity of differences instead. They are different hypotheses and every
output row records which was used.

**Significance comes from a restricted wild bootstrap.** Cells are partitioned
into blocks and residuals are reweighted by Gaussian multipliers under a null
that **holds both main effects fixed and nulls only the interaction term**. A
plain label shuffle would destroy the main effects too, and then any pair with
two strong singles would look like it interacted. Standard errors are HC3;
`gc_lambda` applies a genomic-control correction per pair.

### Feasibility classification before estimation

Every candidate pair is judged from the design alone, before an expression value
is read:

| Status | Meaning |
|---|---|
| `TESTABLE` | enough coverage, identifiable, replicate-level inference available |
| `EXPLORATORY_ONLY` | fitted, but the evidence is within-screen — no usable biological replicates |
| `INSUFFICIENT_COVERAGE` | one of the four groups is below its minimum cell count |
| `NOT_IDENTIFIABLE` | individual and joint effects cannot be separated — an empty group, near-perfect co-occurrence, or a rank-deficient design |
| `CONFOUNDED` | identifiable in principle, but the pair term is confounded with batch or guide burden |
| `NO_VALID_REFERENCE` | no cells carry neither target, so there is nothing to contrast against |
| `NOT_SUPPORTED` | outside what this stage estimates — same target twice, a control pseudo-target, or an order above 2 |

A refused pair is written to `interaction_coverage.csv` with its reason and is
**absent** from the effect matrix. It is never a zero, and the ridge is never
used to make a non-identifiable pair finite.

Alongside the status, every fitted pair carries an `interaction_scope` —
`CONSTRUCT_LEVEL`, `CONSTRUCT_REPLICATED`, `INDEPENDENT_COOCCURRENCE` or
`NOT_SEPARABLE`. When one construct delivers the pair, a construct-specific
effect enters the contrast through the same column as the interaction and no
estimator on a four-group design can separate them. That is identifiability, not
quality, and more cells will not fix it.

```yaml
genetic_interactions:
  enabled: true
  method: auto              # designed | high_moi | auto (raises if ambiguous)
  response_scale: lognorm   # or normalized — a different null
  genes: modules            # or hvg, or all

  # coverage: the four groups a pair needs
  min_cells_single: 25
  min_cells_joint: 25
  min_cells_reference: 50
  candidate_min_cooccurrence: 1
  max_pairs: 200

  # identifiability guards
  max_pair_collinearity: 0.9
  max_condition_number: 1.0e6
  max_burden_vif_r2: 0.9
  min_residual_df: 20

  # the high-MOI nuisance block
  nuisance_min_cooccurrence: 10
  max_nuisance_targets: 50
  ridge_alpha: 1.0

  # covariates and inference
  batch_key: lane_id
  replicate_key: null       # with one, inference is replicate-level
  min_replicates: 2
  require_replicates: false
  depth_covariate: true
  n_guides_covariate: true
  burden_sensitivity: true
  se_type: hc3
  n_resamples: 200
  n_resample_blocks: 200
  resample_weights: gaussian
  min_resample_blocks: 10   # below this the omnibus p is annotated as quantised

  # multiple testing and controls
  fdr_alpha: 0.05
  fdr_scope: global         # one BH family over all (pair, gene) hypotheses
  negative_control_pairs: true
  max_control_pairs: 20
  significance_table: all
```

**Two configuration choices require careful interpretation.** `fdr_scope: global`
puts every (pair, gene) hypothesis in one BH family, which is the conservative
choice; `pair` corrects within each pair and will call more. And
`min_resample_blocks` produces a *note*, not a suppression —
below ten blocks the resampling null is coarse, the attainable p-values are
quantised, and the omnibus is conservative. The stage writes that into
`pair_test_note` ("*with fewer than 10 blocks the null is coarse and this
p-value is conservative*") rather than hiding it, and in such a design the user
should read the per-gene results rather than lean on the pair-level p.

**What the negative-control pairs are, and are not.** `negative_control_pairs`
pairs a real target with a non-targeting guide and puts them in a separate BH
family. In a random high-MOI library that is a clean null. In a designed
two-position library it is **not**: carrying the control guide in slot two *is*
the event "no second gene here", so the target-only arm is made of cells that
carry the target and something else, whose real effects enter the contrast. The
shipped rate is a descriptive diagnostic, labelled as such in
`interaction_qc.csv`, and is not a false-positive rate. Real-data false-positive
calibration remains unmeasured; the calibration evidence that exists is on
synthetic data with known planted truth.

Full method, defaults and limitations in
[`docs/genetic_interactions.md`](docs/genetic_interactions.md).


## Scaling

The same branch runs the demo lane and a screen of millions of cells. Nothing
about the statistics changes with size; the memory strategy does.

| Section | Keys | What they control |
|---|---|---|
| `scaling` | `mode: auto \| standard \| large`, `large_n_cells`, `large_n_perturbations`, `marker_max_cells`, `effect_gene_chunk`, `guide_chunk_size` | STANDARD keeps the historical in-memory paths; LARGE keeps matrices sparse (PCA scaling without densification), estimates HVGs on a bounded sample, accumulates the effect matrix in gene chunks, scores lochNESS in target chunks and samples cells for scatter plots |
| `compute` | `backend: auto \| cpu \| gpu`, `n_jobs`, `blas_threads_per_worker`, `<stage>_n_jobs` | target-level tests, permutations and pairwise distances run in worker pools; the worker count follows `n_jobs` and the SLURM allocation; the GPU is used only for dense linear algebra when present |
| `storage` | `mode: auto \| in_memory \| backed`, `backed_threshold_cells` | backed `.h5ad` reading above a cell count; embeddings stay in memory |

The pairwise interaction stage is linear in cells and in genes: each pair's
design is factorised once and reused across all resamples, and genes are
processed in `scaling.effect_gene_chunk` chunks, so no dense cells × genes
matrix is built. Its cost grows with the number of requested *pairs*, which
`genetic_interactions.max_pairs` bounds; candidate selection is
outcome-independent, so raising that limit cannot bias which pairs are chosen.

`tables/compute_profile.csv` records seconds and memory per stage, and the run
manifest records the mode that was actually used. Job templates and resource
guidance for a scheduler are in [`docs/slurm.md`](docs/slurm.md); real datasets
belong in a job, not on a login node.

---

## Testing

```bash
pip install -e ".[dev]"
pytest tests/ -v
```

**One known test failure.**
`tests/test_low_moi_golden.py::test_golden_file_is_current` compares the two
legacy modes against a committed digest file. It fails on an unmodified `main`
in any environment whose dependency versions differ from the one the golden file
was generated in — the digests cover the `.h5ad` structure, the `obs` frame and
the Markdown report, all of which move with `anndata` and `pandas`. Measured
here, with Python 3.11 / anndata 0.12 / pandas 2.3: **5 digests mismatch at
`main`** — `report_md`, `structure` and `obs` for the two modes — and **no data
table**. Regenerating the file in a different environment would hide real
regressions from everyone else, so it is left alone and reported.

Measured on this branch, 2026-12-23, on the environment above:
**563 passed, 1 failed in 26:05** — the one failure being exactly the golden
test named here. That is the whole claim; "all tests pass" would not be true.

The suite generates a synthetic dataset with a **known ground truth** — some
targets are genuinely knocked down, others are not — and asserts that the
pipeline recovers exactly those, through both entry points and all three h5ad
layouts. Further files cover paired-guide assignment on a synthetic dual-guide
library, the QC-only stage on synthetic 10x wells and guide FASTQs, the
distance and module stages, STANDARD-versus-LARGE numerical consistency, the
compute backend, and the run manifest, module switches and HDF5-safe naming of
this branch.

---

## Repository layout

```
src/perturbseq_pipeline/   io · qc · guides · guide_calling · guide_counting · guide_qc ·
                           dual_guides · high_moi · precomputed_membership · doublets ·
                           knockdown_filter · cluster · perturbation · regression ·
                           genetic_interactions · enrichment · modules · gene_sets ·
                           ps_score · lochness · distance · meta · basic_qc · compute ·
                           data_access · provenance · run_manifest · plots · qc_plots ·
                           report · report_markdown · pair_guide_report · cli
  cell_type/               annotation · metadata · perturbation · pseudobulk ·
                           context_scores · replicate_workflow · workflow · plots
  organoid/                composition · development · trajectory · regulatory · atlas ·
                           design · workflow · plots
config/                    default.yaml (every documented default) · demo.yaml · examples/ ·
                           example_genetic_interactions_{designed,high_moi}.yaml
demo/                      fetch_demo_data.py · sample_metadata.csv · organoid/ (bundled CHOOSE slice)
docs/                      methods.md · high_moi_assignment.md · genetic_interactions.md ·
                           cell_type_analysis.md · organoid_analysis.md · trajectory_and_programs.md ·
                           atlas.md · context_scores.md · replicate_analysis.md ·
                           paired_guide_assignment.md · slurm.md · PIPELINE_DEVELOPMENT.md ·
                           GENETIC_INTERACTION_*.md · PULL_REQUEST.md
notebooks/                 demo_run_pipeline.ipynb · demo_organoid_pipeline.ipynb ·
                           genetic_interactions_demo.ipynb · prototype/ (original analyses)
scripts/public_datasets/   download_datasets.sh + converters for Norman 2019, Yao 2024, Wessels 2023
scripts/validation/        synthetic grid, robustness, benchmark, figures and deck builders
tests/                     synthetic data generators + end-to-end and unit tests
```
