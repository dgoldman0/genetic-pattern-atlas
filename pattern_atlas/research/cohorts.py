"""Keep panel row, biological identity and analysis position distinct."""
from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np

from ..builders.partition import representative_rows


@dataclass(frozen=True)
class Member:
    """Source records for one assigned primary assay, in its original family unit."""

    panel_row: int
    site_id: int
    master_id: str
    genetic_id: str
    family: str
    role: str
    registry: dict[str, Any]
    roster: dict[str, str]
    reviewed_burial: tuple[int, int] | None = None

    @property
    def mean_ce(self) -> float:
        if self.reviewed_burial is not None:
            raise ValueError(f"Use the reviewed burial range for {self.genetic_id}, no revised mean supplied")
        raw = self.registry.get("mean_ce")
        if raw is None or not str(raw).strip():
            raw = self.roster.get("mean_ce")
        if raw is None or not str(raw).strip():
            raise ValueError(f"Missing date for {self.master_id} ({self.genetic_id})")
        return float(raw)

    @property
    def assay(self) -> int:
        return classify_assay((self.registry.get("assay") or self.roster.get("assay") or "").strip())

    @property
    def networks(self) -> list[str]:
        return list(self.registry.get("source_networks") or [])

    @property
    def owning_panel(self) -> str:
        return (self.roster.get("owning_panel") or "").strip()

    @property
    def primary_panel(self) -> str:
        if self.owning_panel:
            return self.owning_panel.split(",")[0].strip()
        return next(iter(self.networks), "unassigned")

    def country(self, *, prefer_registry: bool) -> str:
        """Evolution prefers the registry. Biographies uses the panel country alone."""
        if prefer_registry:
            raw = self.registry.get("country") or self.roster.get("country")
            return (raw or "").strip() or "Unknown"
        return (self.roster.get("country") or "").strip()

    def region(self, *, prefer_registry: bool) -> int:
        return classify_region(self.networks, self.owning_panel, self.country(prefer_registry=prefer_registry))


@dataclass(frozen=True)
class Cohort:
    """Members in catalog, reference, fit order. All indices address this sequence."""

    members: tuple[Member, ...]
    panel_rows: np.ndarray
    index_by_person: dict[str, int]
    catalog: np.ndarray
    reference: np.ndarray
    fit: np.ndarray
    held_all: np.ndarray
    fit_only: np.ndarray

    def mask(self, indices: np.ndarray) -> np.ndarray:
        selected = np.zeros(len(self.members), dtype=bool)
        selected[indices] = True
        return selected


def assemble_cohort(
    plan: dict[str, Any],
    roster: list[dict[str, str]],
    people: dict[str, dict[str, Any]],
    *, reviewed_burials: dict[str, tuple[int, int]] | None = None,
) -> Cohort:
    """Join only assigned rows and preserve the original per-role representative order."""
    members = []
    indices = {}
    roles = plan["roles"]
    families: dict[str, str] = {}
    for role in ("catalog", "reference", "fit"):
        start = len(members)
        for entry in roles[role]:
            row, site, _, _, _, pid, gid, _, family = entry
            if not 0 <= row < len(roster) or gid not in people:
                raise ValueError("Assigned assay missing from panel or release")
            if roster[row]["genetic_id"] != gid or roster[row]["master_id"] != pid:
                raise ValueError("Panel identity differs from screened partition")
            if families.setdefault(family, role) != role:
                raise ValueError("Family unit crosses catalog roles")
            burial = reviewed_burials.get(gid) if reviewed_burials is not None else None
            members.append(Member(row, site, pid, gid, family, role, people[gid], roster[row], burial))
        indices[role] = np.arange(start, len(members), dtype=np.int64)
    index = {p.master_id: i for i, p in enumerate(members)}
    if len(index) != len(members) or len({p.genetic_id for p in members}) != len(members):
        raise ValueError("Repeated person or assay in catalog cohort")

    def representatives(role: str) -> np.ndarray:
        return np.array([index[r[5]] for r in representative_rows(roles[role])], dtype=np.int64)

    fit_only = representatives("fit")
    return Cohort(
        tuple(members), np.array([p.panel_row for p in members], dtype=np.int64), index,
        indices["catalog"], indices["reference"], indices["fit"],
        np.concatenate([representatives("reference"), fit_only]), fit_only,
    )


MACRO_REGIONS = ("WestEurasia", "EastEurasia_CentralAsia", "Americas", "Oceania", "Africa")

_WEST_EURASIA_PANELS = frozenset({
    "aegean_anatolia_ba", "anatolia_levant_early_neolithic", "balkans_adriatic_ia",
    "carpathian_migration", "central_europe_neolithic_ca", "central_europe_steppe_ba",
    "europe_paleo_meso", "iron_age_nw_europe", "jewish", "lake_sevan",
    "late_medieval_early_modern_europe", "medieval_mediterranean", "medieval_nw_europe",
    "mediterranean", "middle_east", "pontic_volga_steppe_ba", "punic_greek_med",
    "roman_anatolia", "roman_balkans", "roman_iberia", "roman_italy",
    "sarmatian_wielbark", "south_caucasus", "viking_scandinavia",
})
_EAST_EURASIA_PANELS = frozenset({
    "central_asia_bmac_steppe", "dulan", "east_asia_plains_ne_jp_kr", "east_asia_tibet_sw",
    "iron_age_kazakhstan", "kazakh_elite_nomads", "mainland_se_asia", "siberia_far_east",
    "south_asia_himalayas", "steppe_altai", "xinjiang", "xiongnu_mongolia",
})
_AFRICA_PANELS = frozenset({"maghreb_canaries", "nubia_kulubnarti", "sub_saharan_africa", "swahili_coast"})
_AMERICAS_PANELS = frozenset({"americas"})
_OCEANIA_PANELS = frozenset({"oceania_australia_ext", "oceania_isea", "pacific"})
_WEST_EUR_COUNTRIES = frozenset({"Germany", "Croatia", "Poland", "Ukraine", "Latvia"})


def classify_assay(raw: str) -> int:
    s = raw.lower()
    if "twist" in s:
        return 2
    if "1240k" in s:
        return 0
    if "shotgun" in s:
        return 1
    return 3


def classify_region(nets: list[str], owning_panel: str, country: str) -> int:
    candidates = list(nets)
    if owning_panel:
        candidates.extend(x.strip() for x in owning_panel.split(",") if x.strip())
    for n in candidates:
        if n in _AMERICAS_PANELS:
            return 2
        if n in _OCEANIA_PANELS:
            return 3
        if n in _AFRICA_PANELS:
            return 4
        if n in _EAST_EURASIA_PANELS:
            return 1
        if n in _WEST_EURASIA_PANELS:
            return 0
    if country in _WEST_EUR_COUNTRIES:
        return 0
    raise ValueError(f"Unmapped region for nets={nets}, owning_panel={owning_panel!r}, country={country!r}")
