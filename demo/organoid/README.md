# Organoid demonstration data

Real CHOOSE cerebral-organoid Perturb-seq data ships with this repository. No
download, no R, no Seurat.

```bash
# install: the demo configs correct for batch across pools (harmony) and
# compute the PS score (ps). Both are optional extras of this package.
pip install -e ".[harmony,ps]"

# run it
perturbseq-pipeline run -c config/examples/choose_cell_type.yaml --cell-type
perturbseq-pipeline run -c config/examples/organoid_choose.yaml  --organoid

# what is available, and verify the bundled file
python demo/organoid/fetch_organoid_data.py --list
python demo/organoid/fetch_organoid_data.py

# no data, no network: generate the synthetic fixture
python demo/organoid/fetch_organoid_data.py --synthetic --dest demo_data/organoid
```

## The datasets

| Dataset | Cells | Size | Where | Use it for | Do **not** use it for |
|---|---:|---:|---|---|---|
| `CHOOSE_mini` | 3,705 | 26.6 MB | **in this repo** | the real-data demo, PR review, exercising every mode | statistical claims; replicate-level inference is not testable in it |
| `CHOOSE_organoid_demo` | 7,705 | 49.6 MB | release asset / local | the fuller replicate structure, 19 pools | organoid- or clone-level questions |
| `synthetic_heterogeneous` | generated | — | generated on demand | offline ground-truth validation, CI | any biological claim |

Full provenance — publication, accessions, licence, checksums, conversion
method, subsetting rule and limitations — is in
[`dataset_manifest.yaml`](dataset_manifest.yaml). It is a record, not a path
list: read it before trusting a result.

## What is in `CHOOSE_mini`

3,705 cells × 33,850 genes. 8 knockout targets (ARID1B, ASH1L, BAZ2B, CIC,
KMT2C, LEO1, MED13, TBL1XR1), 928 non-targeting control cells, 15 annotated cell
types, 13 pools across 3 batches, 250 uninduced wild-type cells, and the authors'
pseudotime for 1,974 cells.

`X` is raw integer UMI counts, **bitwise identical** to the parent object. The
log-normalised layer is deliberately **not** shipped: it is exactly
`log1p(counts/total*1e4)`, verified to 1.8e-15 during conversion, so the example
configs set `normalized_layer: null` and the pipeline recomputes it.

SHA-256 `1591fcac7b12e17325a585242487f0e8ff09ebf61dfb0c063d4e8a1bcde2c6f8`, and
`fetch_organoid_data.py` checks it.

## Why it is 27 MB and the earlier files were 301 MB

Not by dropping data. Three findings, in order of size:

1. `uns['choose']['extra_assays_json']` held the **complete value arrays** of two
   Seurat module assays serialised as JSON text — 201 MB of a 252 MB file. It is
   invisible to `h5py`'s `get_storage_size()`, because variable-length data lives
   in the HDF5 global heap, and it describes assays the analytical file does not
   carry. Feature lists and summaries are kept; the raw dumps are not.
2. AnnData creates its arrays resizable and with HDF5's *early* allocation time,
   which reserves the **uncompressed** extent for a filtered dataset. That left a
   203 MB hole, which `h5repack` faithfully reproduced. The file is rewritten
   with fixed shapes and 1 Mi-element chunks instead.
3. The recomputable `lognorm` layer and the Seurat auxiliary embeddings
   (`X_css*`, `X_harmony*`, `X_humap*`, `X_seurat`, `X_sumap`, module assays) are
   dropped. `X_pca`, `X_umap` and the guide-assignment matrices are kept.

**No gene, no cell-level metadata and no biological control was removed to save
space.** All 33,850 genes and all 90 `obs` columns are retained. Validated
against the parent with 9 checks, 0 failures.

## How the subset was drawn

Design-preserving, never unrestricted random subsampling:

- **pools are kept whole or dropped whole** — the pool is the replicate unit;
- for a retained target, cells are kept up to 30 per (pool, target), drawn at
  random **only within that stratum**;
- control cells are kept up to 100 per pool by the same rule;
- two uninduced pools are retained as the wild-type arm.

**No biological replicate was dropped to hit a file size.** The cap is per
stratum, so every pool is still represented.

## Licence and attribution

CC BY 4.0, verified at the Zenodo record itself
([10.5281/zenodo.8074791](https://doi.org/10.5281/zenodo.8074791), v2), whose
MD5 for `CHOOSE_full_dataset_srt.rds` matches the file this subset derives from.
Redistribution of derived files is permitted with attribution. Cite:

> Li C.\*, Fleck J.S.\*, Martins-Costa C. et al. *Single-cell brain organoid
> screening identifies developmental defects in autism.* **Nature** 621, 2023.
> [doi:10.1038/s41586-023-06473-y](https://doi.org/10.1038/s41586-023-06473-y)

The authors' analysis code (github.com/quadbio/ASD_CHOOSE) has no LICENSE file;
none of it is copied into this repository.

## Before you read a CHOOSE result

Four things about this dataset change how its output should be read.

1. **A pool is not an organoid.** Three to seven organoids were pooled before
   dissociation and no hashing was used, so individual organoid identity is gone.
   The organoid stage reports organoid heterogeneity, clonal analysis, lineage
   tracing and non-cell-autonomous effects as `NOT SUPPORTED`, and the example
   config deliberately leaves `organoid_column` and `clone_column` unset.
2. **Reduced target mRNA is not evidence of a successful knockout.** This is a
   CRISPR knockout screen; three targets show significantly *increased*
   own-transcript levels in the full dataset. Do not filter on knockdown.
3. **Pools disagree with each other.** Pool-to-pool concordance of
   per-perturbation composition is close to zero, so cell-level and
   replicate-level analyses give very different answers. On the full dataset,
   279 contrasts gave 269 *not testable*, 10 *tested but not reproducible* and
   **0 reproducible**; in the composition domain, 55 were CMH-significant versus
   2 at replicate level. A negative replicate-level result here means **low
   power, not absence of effect**.
4. **The default control pattern does not match CHOOSE's control label**
   (`Control2`). The shipped example configs set it explicitly; without that
   every control cell is silently classed as a targeting perturbation and the
   run still produces a complete, wrong report.

## The synthetic fixture

Generated deterministically from a seed, with no network access and no external
data, so the organoid code paths can be exercised anywhere — including CI. It
carries ground truth in `adata.uns['ground_truth']`: a global effect, an effect
confined to one identity, a null perturbation and a composition-only change.

**Synthetic validation is not biological validation.** It shows that a method
recovers what was planted. It says nothing about whether the method is measuring
real biology.
