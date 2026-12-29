"""Frozen calendar intervals in astronomical years, with exclusive upper endpoints."""
from __future__ import annotations

ERAS: tuple[tuple[str, float, float], ...] = (
    ("Paleo_Meso", -1e9, -6000.0),
    ("Neolithic_CA", -6000.0, -3000.0),
    ("Bronze_Age", -3000.0, -1000.0),
    ("Iron_Age", -1000.0, 0.0),
    ("Roman_LateAnt", 0.0, 500.0),
    ("Early_Med", 500.0, 1000.0),
    ("High_Late_Med", 1000.0, 1500.0),
    ("Post_Med", 1500.0, 2100.0),
)
N_ERAS = len(ERAS)

# 5 additive chronological horizons coarsened from the 8 BIOGRAPHIES_DESIGN eras
HORIZONS: tuple[tuple[str, float, float], ...] = (
    ("H0_Paleo_Neo", -1e9, -3000.0),
    ("H1_Bronze", -3000.0, -1000.0),
    ("H2_Iron", -1000.0, 0.0),
    ("H3_Roman_EarlyMed", 0.0, 1000.0),
    ("H4_HighMed_PostMed", 1000.0, 2100.0),
)
N_HORIZONS = len(HORIZONS)


def era_index(ce: float) -> int:
    for i, (_, lo, hi) in enumerate(ERAS):
        if lo <= ce < hi:
            return i
    raise ValueError(f"Calendar date {ce} outside era bounds")


def horizon_index(ce: float) -> int:
    for i, (_, lo, hi) in enumerate(HORIZONS):
        if lo <= ce < hi:
            return i
    return N_HORIZONS - 1
