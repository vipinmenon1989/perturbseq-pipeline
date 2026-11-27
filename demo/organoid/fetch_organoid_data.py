#!/usr/bin/env python
"""Locate or fetch the organoid demonstration datasets.

Mirrors the behaviour of ``demo/fetch_demo_data.py`` for the organoid lane, with
one deliberate difference: **no download URL is invented**. The CHOOSE H5ADs are
derived files that are too large to track in git and have no approved hosting
location yet, so this script:

* finds an existing local copy and verifies it against the manifest;
* writes a ready-to-run config pointing at it;
* explains exactly what to do when no copy is found.

A synthetic fixture is always available with no network access at all, so the
organoid code paths can be exercised anywhere.

    python demo/organoid/fetch_organoid_data.py --list
    python demo/organoid/fetch_organoid_data.py --dataset CHOOSE_demo --source /path/to/dir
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


def _check_size(path: Path, entry: Dict) -> List[str]:
    problems = []
    expected = entry.get("bytes")
    if expected and path.stat().st_size != expected:
        problems.append(
            f"size mismatch: {path.stat().st_size:,} bytes on disk, manifest says {expected:,}. "
            "This is not the file the manifest describes."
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
    parser.add_argument("--dataset", default="CHOOSE_demo", help="dataset name from the manifest")
    parser.add_argument("--source", default=None, help="directory holding an existing copy")
    parser.add_argument("--dest", default="demo_data/organoid", help="where to write the config (and fixture)")
    parser.add_argument("--write-config", default=None, help="path for the generated run config")
    parser.add_argument("--synthetic", action="store_true", help="generate the offline synthetic fixture instead")
    parser.add_argument("--seed", type=int, default=0)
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
        print(f"No local copy of {entry['name']} was found.", file=sys.stderr)
        print(file=sys.stderr)
        print("This file is a derived dataset of several hundred MB. It is not tracked in git, and", file=sys.stderr)
        print("no download URL is published here because none has been approved; inventing one would", file=sys.stderr)
        print("point you at something that does not exist. To proceed, either:", file=sys.stderr)
        print(file=sys.stderr)
        print("  1. pass --source /path/to/directory holding the file, or", file=sys.stderr)
        print("  2. rebuild it from the public source:", file=sys.stderr)
        src = entry.get("accession", {}).get("processed_data")
        if src:
            print(f"       processed data: {src}", file=sys.stderr)
        print("       conversion: Organoid_PerturbSeq/scripts/CHOOSE/", file=sys.stderr)
        print("  3. or run with --synthetic for an offline fixture that needs no data at all.", file=sys.stderr)
        return 1

    problems = _check_size(found, entry)
    for problem in problems:
        print(f"WARNING: {problem}", file=sys.stderr)
    print(f"Found {entry['name']}: {found}")
    if entry.get("n_cells"):
        print(f"  {entry['n_cells']:,} cells x {entry.get('n_genes', 0):,} genes")
    print("  Limitations that affect what you can conclude:")
    for item in (entry.get("known_limitations") or [])[:4]:
        print(f"    - {str(item).strip()}")

    config_path = Path(args.write_config) if args.write_config else Path(args.dest) / f"{entry['name']}.yaml"
    written = _write_config(entry, found, config_path)
    print(f"\nWrote config: {written}")
    print(f"Run it with:\n  perturbseq-pipeline run -c {written} --organoid")
    return 0 if not problems else 1


if __name__ == "__main__":
    raise SystemExit(main())
