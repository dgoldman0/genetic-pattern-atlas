"""Genetic Pattern Atlas: canonical schema: 1 pattern-graph store and multi-scale builders."""
from .format import (
    SCHEMA_VERSION,
    EvidenceBlock,
    PatternEdge,
    PatternVertex,
    PersonPatternIncidence,
    PersonRecord,
    canonical_json,
    content_id,
)
from .store import AtlasStore, StoreInvariantError

__version__ = "0.1.1rc2"
__all__ = [
    "__version__",
    "SCHEMA_VERSION",
    "PersonRecord",
    "EvidenceBlock",
    "PatternVertex",
    "PersonPatternIncidence",
    "PatternEdge",
    "AtlasStore",
    "StoreInvariantError",
    "canonical_json",
    "content_id",
]
