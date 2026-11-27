#!/usr/bin/env python
"""Locate or fetch the organoid demonstration datasets.

Mirrors the behaviour of ``demo/fetch_demo_data.py`` for the organoid lane.

The default dataset, ``CHOOSE_mini``, is **already in the repository** — 27 MB
of real CHOOSE data under CC BY 4.0 — so the usual case needs no download at
all. For the larger subsets this script finds an existing local copy, verifies
it against the manifest by size and SHA-256, and writes a ready-to-run config.
**No download URL is invented**: a URL appears only once it is published and
verified, and until then the script says what to do instead.

A synthetic fixture is always available with no network access at all, so the
organoid code paths can be exercised anywhere.

    python demo/organoid/fetch_organoid_data.py --list
    python demo/organoid/fetch_organoid_data.py                       # CHOOSE_mini, bundled
    python demo/organoid/fetch_organoid_data.py --dataset CHOOSE_organoid_demo --source /path/to/dir
    python demo/organoid/fetch_organoid_data.py --synthetic --dest demo_data/organoid
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path
from typing import Dict, List, Optional

import yaml

HERE = Path(__file__).resolve().parent
MANIFEST = HERE / "dataset_manifest.yaml"
#: Directories searched for an existing copy, in order.
_DEFAULT_SEARCH = (
    Path.cwd(),
    HERE / "data",
    Path.cwd() / "demo_data" / "organoid",
)


def load_manifest(path: Path = MANIFEST) -> Dict:
    if not path.is_file():
        raise SystemExit(f"Manifest not found: {path}")
    with open(path) as handle:
        return yaml.safe_load(handle)


def _entry(manifest: Dict, name: str) -> Dict:
    for item in manifest.get("datasets", []):
        if item.get("name") == name:
            return item
    available = ", ".join(d.get("name", "?") for d in manifest.get("datasets", []))
    raise SystemExit(f"Unknown dataset {name!r}. Available: {available}")


def _find_local(entry: Dict, extra: Optional[Path] = None) -> Optional[Path]:
    """An existing copy of the file, if one can be found."""
    candidates: List[Path] = []
    local = entry.get("local_path")
    if local:
        candidates.append(Path(local))
        candidates.append(Path.cwd() / local)
        name = Path(local).name
        for base in ([extra] if extra else []) + list(_DEFAULT_SEARCH):
            if base:
                candidates.append(Path(base) / name)
                candidates.append(Path(base) / local)
    for candidate in candidates:
        if candidate.is_file():
            return candidate.resolve()
    return None


def sha256(path: Path, chunk: int = 1 << 20) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(chunk), b""):
            digest.update(block)
    return digest.hexdigest()


def _check_integrity(path: Path, entry: Dict, *, verify_hash: bool = True) -> List[str]:
    """Size first (cheap), then the checksum, which is what actually decides."""
    problems = []
    expected = entry.get("bytes")
    if expected and path.stat().st_size != expected:
        problems.append(
            f"size mismatch: {path.stat().st_size:,} bytes on disk, manifest says {expected:,}. "
            "This is not the file the manifest describes."
        )
    expected_hash = entry.get("sha256")
    if expected_hash and verify_hash:
        actual = sha256(path)
        if actual != expected_hash:
            problems.append(
                f"SHA-256 mismatch:\n    on disk:   {actual}\n    manifest:  {expected_hash}\n"
                "  The file has been modified or is a different build. Do not publish results from it."
            )
    return problems


def _describe(entry: Dict) -> str:
    lines = [f"{entry['name']}: {entry.get('title', '')}", f"  role: {entry.get('role', '').strip()}"]
    if entry.get("n_cells"):
        lines.append(f"  size: {entry['n_cells']:,} cells x {entry.get('n_genes', 0):,} genes")
    doi = (entry.get("publication") or {}).get("doi")
    if doi:
        lines.append(f"  publication: {doi}")
    lims = entry.get("known_limitations") or []
    if lims:
        lines.append("  limitations:")
        lines.extend(f"    - {str(x).strip()}" for x in lims[:4])
        if len(lims) > 4:
            lines.append(f"    ... {len(lims) - 4} more in the manifest")
    return "\n".join(lines)


def _write_config(entry: Dict, h5ad: Path, dest: Path) -> Path:
    """A minimal runnable config pointing at the located file."""
    example = HERE.parent.parent / "config" / "examples" / "organoid_choose.yaml"
    dest.parent.mkdir(parents=True, exist_ok=True)
    if example.is_file():
        text = example.read_text()
        text = text.replace("demo/organoid/CHOOSE_mini.h5ad", str(h5ad))
        text = text.replace("/path/to/CHOOSE_demo.h5ad", str(h5ad))
        text = text.replace("results/choose_organoid", f"results/{entry['name']}")
        dest.write_text(text)
    else:  # pragma: no cover - the example ships with the repo
        dest.write_text(
            yaml.safe_dump(
                {
                    "run": {"name": entry["name"], "outdir": f"results/{entry['name']}"},
                    "input": {"mode": "h5ad", "h5ad": str(h5ad), "guide_obs_column": "std_guide_label"},
                },
                sort_keys=False,
            )
        )
    return dest


def _make_synthetic(dest: Path, seed: int = 0) -> Path:
    """Generate the offline fixture; needs no network and no external data."""
    repo_tests = HERE.parent.parent / "tests"
    sys.path.insert(0, str(repo_tests))
    try:
        from make_synthetic_heterogeneous import SyntheticSpec, make_synthetic_heterogeneous
    except ImportError as exc:  # pragma: no cover
        raise SystemExit(f"Could not import the synthetic generator from {repo_tests}: {exc}")
    adata = make_synthetic_heterogeneous(SyntheticSpec(seed=seed))
    # Give it the standardized column names the organoid modes expect.
    adata.obs["std_cell_type"] = adata.obs["cell_type_truth"].astype(str)
    adata.obs["std_pool"] = adata.obs["unit"].astype(str)
    adata.obs["std_batch"] = adata.obs["batch"].astype(str)
    adata.obs["std_guide_label"] = adata.obs["target_gene"].astype(str)
    dest.parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(dest, compression="gzip")
    return dest


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--list", action="store_true", help="describe the datasets in the manifest")
    parser.add_argument("--dataset", default="CHOOSE_mini", help="dataset name from the manifest")
    parser.add_argument("--source", default=None, help="directory holding an existing copy")
    parser.add_argument("--dest", default="demo_data/organoid", help="where to write the config (and fixture)")
    parser.add_argument("--write-config", default=None, help="path for the generated run config")
    parser.add_argument("--synthetic", action="store_true", help="generate the offline synthetic fixture instead")
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--no-verify", action="store_true", help="skip the SHA-256 check (size is still checked)")
    args = parser.parse_args(argv)

    manifest = load_manifest()

    if args.list:
        print(f"Organoid demonstration datasets (manifest schema v{manifest.get('schema_version')}):\n")
        for item in manifest.get("datasets", []):
            print(_describe(item))
            print()
        return 0

    if args.synthetic:
        out = Path(args.dest) / "synthetic_heterogeneous.h5ad"
        path = _make_synthetic(out, seed=args.seed)
        print(f"Wrote synthetic fixture: {path}")
        print("Ground truth is in adata.uns['ground_truth']. Synthetic validation is not biological validation.")
        return 0

    entry = _entry(manifest, args.dataset)
    found = _find_local(entry, Path(args.source) if args.source else None)
    if found is None:
        if entry.get("tracked_in_git"):
            print(
                f"{entry['name']} should be in the repository at {entry.get('local_path')} but is not.\n"
                "Run this from the repository root, or re-clone: it is tracked in git, not downloaded.",
                file=sys.stderr,
            )
            return 1
        print(f"No local copy of {entry['name']} was found.", file=sys.stderr)
        print(file=sys.stderr)
        url = entry.get("download_url")
        if url:
            print(f"Download it from:\n  {url}", file=sys.stderr)
            print(f"then re-run with --source pointing at the directory you saved it in.", file=sys.stderr)
            return 1
        print("This file is a derived dataset of tens of megabytes. It is not tracked in git, and", file=sys.stderr)
        print("no download URL is recorded for it yet; inventing one would point you at something", file=sys.stderr)
        print("that does not exist. To proceed, either:", file=sys.stderr)
        print(file=sys.stderr)
        print("  1. use the bundled dataset instead: --dataset CHOOSE_mini (it is already here), or", file=sys.stderr)
        print("  2. pass --source /path/to/directory holding the file, or", file=sys.stderr)
        print("  3. rebuild it from the public source:", file=sys.stderr)
        src = (entry.get("accession") or {}).get("processed_data")
        if src:
            print(f"       processed data: {src}", file=sys.stderr)
        print("       conversion: Organoid_PerturbSeq/scripts/CHOOSE/", file=sys.stderr)
        print("  4. or run with --synthetic for an offline fixture that needs no data at all.", file=sys.stderr)
        return 1

    problems = _check_integrity(found, entry, verify_hash=not args.no_verify)
    for problem in problems:
        print(f"WARNING: {problem}", file=sys.stderr)
    print(f"Found {entry['name']}: {found}")
    if entry.get("n_cells"):
        print(f"  {entry['n_cells']:,} cells x {entry.get('n_genes', 0):,} genes")
    if entry.get("sha256") and not args.no_verify and not problems:
        print(f"  SHA-256 verified: {entry['sha256']}")
    lic = (entry.get("license") or {}).get("data")
    if lic:
        print(f"  licence: {lic} — cite the original authors (see the manifest)")
    limitations = entry.get("known_limitations") or entry.get("does_not_support") or []
    if limitations:
        print("  Limitations that affect what you can conclude:")
        for item in limitations[:4]:
            print(f"    - {str(item).strip()}")

    config_path = Path(args.write_config) if args.write_config else Path(args.dest) / f"{entry['name']}.yaml"
    written = _write_config(entry, found, config_path)
    print(f"\nWrote config: {written}")
    print(f"Run it with:\n  perturbseq-pipeline run -c {written} --organoid")
    return 0 if not problems else 1


if __name__ == "__main__":
    raise SystemExit(main())
