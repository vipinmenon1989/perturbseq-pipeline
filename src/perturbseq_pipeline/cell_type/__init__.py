"""Cell-type-stratified perturbation analysis.

These modules answer a question the default pipeline does not: *does the same
perturbation do different things in different cellular identities?* They are
used by ``--cell-type`` and, transitively, by ``--organoid``.

Nothing here replaces an existing analysis. Guide assignment, control
definitions, knockdown filtering, PS score, lochNESS, perturbation distance and
the regulatory modules all keep their existing implementations and defaults;
this package stratifies them and adds the contrasts that only make sense once a
dataset is heterogeneous.
"""

from .metadata import (  # noqa: F401
    CellTypeContext,
    ExperimentalUnits,
    annotation_coverage,
    resolve_cell_types,
    resolve_experimental_units,
    resolve_replicate_units,
)
from .perturbation import (  # noqa: F401
    CellTypeResults,
    cell_type_representation,
    target_expression_by_cell_type,
    test_within_cell_type,
)

__all__ = [
    "CellTypeContext",
    "CellTypeResults",
    "ExperimentalUnits",
    "annotation_coverage",
    "cell_type_representation",
    "resolve_cell_types",
    "resolve_experimental_units",
    "resolve_replicate_units",
    "target_expression_by_cell_type",
    "test_within_cell_type",
]
