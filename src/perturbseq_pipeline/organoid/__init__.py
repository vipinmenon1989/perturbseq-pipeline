"""Organoid-specific analysis.

Organoid mode (``--organoid``) runs everything cell-type mode does, and adds the
questions that only arise in a multicellular, developing system:

* does the perturbation change *which cells exist* rather than what they express?
* how much of the phenotype is compositional and how much is transcriptional?
* does it shift developmental progression?

The modules here are gated on the metadata the experiment actually provides.
Analyses that need per-organoid or clonal identity are **not** approximated with
pool identifiers: they report themselves as unsupported and say what is missing.
"""

from .composition import (  # noqa: F401
    CompositionResults,
    compositional_distance,
    differential_abundance,
    pool_composition,
    separate_composition_and_expression,
)
from .design import (  # noqa: F401
    OrganoidDesign,
    FeasibilityVerdict,
    assess_organoid_feasibility,
    resolve_organoid_design,
)

__all__ = [
    "CompositionResults",
    "FeasibilityVerdict",
    "OrganoidDesign",
    "assess_organoid_feasibility",
    "compositional_distance",
    "differential_abundance",
    "pool_composition",
    "resolve_organoid_design",
    "separate_composition_and_expression",
]
