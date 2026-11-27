"""Marker reference handling for cell-type annotation.

Kept separate from :mod:`.metadata` so that the reference format is defined in
one place and can be reused by the organoid mode and by tests. Marker-based
annotation only ever runs when the user supplies a reference.
"""

from __future__ import annotations

from pathlib import Path
from typing import Dict, List, Optional

import pandas as pd

from .metadata import _read_markers  # re-exported deliberately: one parser, one format


def read_marker_reference(path: Optional[str]) -> Dict[str, List[str]]:
    """Read a marker reference from a CSV (``cell_type,gene``) or GMT file."""
    if not path:
        return {}
    return _read_markers(path)


def marker_reference_summary(markers: Dict[str, List[str]], var_names) -> pd.DataFrame:
    """Per-identity marker counts and how many are present in the dataset."""
    present = set(map(str, var_names))
    rows = []
    for name, genes in sorted(markers.items()):
        found = [g for g in genes if str(g) in present]
        rows.append(
            {
                "cell_type": name,
                "n_markers": len(genes),
                "n_markers_in_dataset": len(found),
                "pct_in_dataset": round(100 * len(found) / max(len(genes), 1), 1),
                "usable": bool(found),
                "markers_found": ";".join(map(str, found[:25])),
            }
        )
    return pd.DataFrame(rows)


def write_marker_template(path: Path, identities: Optional[List[str]] = None) -> Path:
    """Write an empty marker reference in the accepted CSV format."""
    identities = identities or ["ExampleCellType"]
    rows = [{"cell_type": name, "gene": ""} for name in identities]
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(path, index=False)
    return path
