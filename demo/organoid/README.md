# Organoid demonstration data

Everything needed to run the organoid modes, and an honest account of what each
dataset can and cannot support.

```bash
# what is available
python demo/organoid/fetch_organoid_data.py --list

# point at an existing copy and get a runnable config
python demo/organoid/fetch_organoid_data.py --dataset CHOOSE_demo --source /path/to/dir

# no data, no network: generate the synthetic fixture
python demo/organoid/fetch_organoid_data.py --synthetic --dest demo_data/organoid
```

## The three datasets

| Dataset | Cells | Use it for | Do **not** use it for |
|---|---|---|---|
| `CHOOSE_demo` | 16,967 | scientific demonstration, PR review | organoid- or clone-level questions |
| `CHOOSE_small` | 4,250 | exercising code paths, tests | any statistical claim |
| `synthetic_heterogeneous` | generated | offline ground-truth validation | any biological claim |

Full provenance — publication, accessions, checksums, licence, conversion
method and limitations — is in [`dataset_manifest.yaml`](dataset_manifest.yaml).
It is a record, not a path list: read it before trusting a result.

## Why there is no download URL

The CHOOSE H5ADs are **derived** files of several hundred megabytes. They are
excluded from git by the repository's `.gitignore` (`*.h5ad`), and no approved
hosting location exists yet. Rather than invent a URL that would point at
nothing, `fetch_organoid_data.py` finds a local copy, verifies its size against
the manifest, and writes a runnable config. If no copy exists it says so and
gives three real options: supply a path, rebuild from the public Zenodo record
with the conversion scripts, or use the synthetic fixture.

When a hosting location is approved, add `download_url` to the manifest entry;
the fetch script already prefers a local copy and will need no other change.

## The synthetic fixture

Generated deterministically from a seed, with no network access and no external
data, so the organoid code paths can be exercised anywhere — including CI. It
carries ground truth in `adata.uns['ground_truth']`: a global effect, an effect
confined to one identity, a null perturbation and a composition-only change.

**Synthetic validation is not biological validation.** It shows that a method
recovers what was planted. It says nothing about whether the method is measuring
real biology.

## Before you read a CHOOSE result

Three things about this dataset change how its output should be read:

1. **A pool is not an organoid.** Three to seven organoids were pooled before
   dissociation and no hashing was used, so individual organoid identity is
   gone. The organoid stage reports organoid heterogeneity, clonal analysis,
   lineage tracing and non-cell-autonomous effects as NOT SUPPORTED, and the
   example config deliberately leaves `organoid_column` and `clone_column`
   unset.
2. **Reduced target mRNA is not evidence of a successful knockout.** This is a
   CRISPR knockout screen; three targets show significantly *increased*
   own-transcript levels. Do not filter on knockdown.
3. **Pools disagree with each other.** Pool-to-pool concordance of
   per-perturbation composition is close to zero. Cell-level and replicate-level
   analyses therefore give very different answers — on the demo subset, 71
   contrasts have cell-level hits and 0 are reproducible across pools, and in
   the composition domain 55 are CMH-significant versus 2 at replicate level.
   Both views are reported; a negative replicate-level result here means low
   power, not absence of effect.

The default control pattern also does not match CHOOSE's control label
(`Control2`). The shipped example config sets it explicitly; without that every
control cell is silently classed as a targeting perturbation.
