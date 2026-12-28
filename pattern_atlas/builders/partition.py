"""Unified five-role, nuclear-family-atomic partitioner for any target chromosome set."""
from __future__ import annotations

from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
from typing import Any, Iterable
import unicodedata

from ..adapters.discovery import load_screened_release

SEED_REP = "96001"
SEED_NONIBD = "96002"
SEED_UNIFIED = "96003"


def _hkey(*items: Any) -> str:
    return sha256("|".join(map(str, items)).encode("utf-8")).hexdigest()


def _normalize_site(label: str) -> str:
    return "".join(c for c in unicodedata.normalize("NFKD", label).casefold() if c.isalnum())


def _assay_code(assay: str) -> int:
    low = assay.casefold()
    if "1240k" in low:
        return 0
    if "shotgun" in low:
        return 1
    return 2


def _connected_components(edges: Iterable[tuple[str, str]]) -> dict[str, str]:
    parent: dict[str, str] = {}

    def find(x: str) -> str:
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for a, b in edges:
        ra, rb = find(a), find(b)
        if ra != rb:
            if ra < rb:
                parent[rb] = ra
            else:
                parent[ra] = rb
    return {x: find(x) for x in list(parent)}


def build_partition(
    release_dir: Path,
    roster_path: Path,
    chroms: Iterable[int],
    expected_collection: str | None = None,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Partition screened individuals into five strictly disjoint roles with atomic nuclear families."""
    target_chroms = tuple(sorted(int(c) for c in chroms))
    target_set = set(target_chroms)
    rel = load_screened_release(release_dir, roster_path, expected_collection=expected_collection)

    panel = rel["panel"]
    people = panel.people
    roster = rel["roster"]
    index = rel["index"]

    all_edges = list(rel["links"])
    all_edges.extend((r["a"], r["b"]) for r in rel["relationships"])
    for rec in rel["regional_records"]:
        all_edges.append((rec["a"], rec["b"]))
    full_comp = _connected_components(all_edges)

    close_edges = [
        (r["a"], r["b"])
        for r in rel["relationships"]
        if r["relationship"] in ("parent_child", "full_sibling")
    ]
    close_unit = _connected_components(close_edges)

    nets = sorted({n for u in index for n in people[u]["source_networks"]})
    net_to_idx = {n: i for i, n in enumerate(nets)}

    person_meta: dict[str, dict[str, Any]] = {}
    for gid, row_idx in sorted(index.items(), key=lambda kv: kv[1]):
        rec = people[gid]
        net = min(rec["source_networks"])
        person_meta[gid] = {
            "row": int(row_idx),
            "genetic_id": gid,
            "master_id": str(roster[row_idx]["master_id"]),
            "site": _normalize_site(rec["site"]),
            "net_idx": int(net_to_idx[net]),
            "assay": _assay_code(rec["assay"]),
            "millennium": int(float(rec["mean_ce"]) // 1000),
            "full_comp": str(full_comp.get(gid, gid)),
            "close_unit": str(close_unit.get(gid, gid)),
        }

    intervals: list[list[Any]] = []
    ibd_people: set[str] = set()
    ibd_comps: set[str] = set()
    for rec in rel["regional_records"]:
        if rec["map_id"] != "grch37_1240k_std":
            raise ValueError(f"Unsupported map_id {rec['map_id']}")
        a, b = rec["a"], rec["b"]
        if a not in person_meta or b not in person_meta:
            continue
        ra, rb = person_meta[a]["row"], person_meta[b]["row"]
        for iv in rec["intervals"]:
            c = int(iv["chrom"])
            if c not in target_set:
                continue
            intervals.append([min(ra, rb), max(ra, rb), c, round(float(iv["start_cm"]), 6), round(float(iv["end_cm"]), 6)])
            ibd_people.add(a)
            ibd_people.add(b)
            ibd_comps.add(person_meta[a]["full_comp"])
            ibd_comps.add(person_meta[b]["full_comp"])
    intervals.sort()

    all_sites = sorted({m["site"] for m in person_meta.values()})
    site_to_id = {s: i for i, s in enumerate(all_sites)}

    comp_members: dict[str, list[str]] = defaultdict(list)
    for gid in sorted(person_meta):
        comp_members[person_meta[gid]["full_comp"]].append(gid)

    assigned: dict[str, str] = {}
    remaining_units: dict[str, list[str]] = defaultdict(list)
    excluded_peers = 0

    for comp_id, members in sorted(comp_members.items()):
        if comp_id not in ibd_comps:
            slot = int(_hkey(SEED_NONIBD, comp_id), 16) % 100
            if slot < 20:
                for gid in members:
                    assigned[gid] = "reference"
                continue
            if slot < 40:
                rep = min(members, key=lambda u: _hkey(SEED_REP, u))
                assigned[rep] = "catalog"
                excluded_peers += len(members) - 1
                continue
        for gid in members:
            remaining_units[person_meta[gid]["close_unit"]].append(gid)

    for unit_id, members in sorted(remaining_units.items()):
        slot = int(_hkey(SEED_UNIFIED, unit_id), 16) % 100
        role = "fit" if slot < 50 else ("discovery" if slot < 75 else "evaluation")
        for gid in members:
            assigned[gid] = role

    roles: dict[str, list[list[Any]]] = {r: [] for r in ("reference", "catalog", "fit", "discovery", "evaluation")}
    ibd_counts: Counter[str] = Counter()
    for gid, role in sorted(assigned.items()):
        m = person_meta[gid]
        in_ibd = int(gid in ibd_people)
        if in_ibd:
            ibd_counts[role] += 1
        roles[role].append([
            m["row"], site_to_id[m["site"]], m["net_idx"], m["assay"],
            m["millennium"], m["master_id"], m["genetic_id"], in_ibd, m["close_unit"],
        ])

    plan = {
        "collection": rel["collection"],
        "release": rel["release"],
        "chroms": list(target_chroms),
        "nets": nets,
        "roles": roles,
        "intervals": intervals,
    }
    census = {
        "eligible": len(person_meta),
        "assigned": len(assigned),
        "catalog_excluded_peers": excluded_peers,
        "reference": len(roles["reference"]),
        "catalog": len(roles["catalog"]),
        "fit": len(roles["fit"]),
        "discovery": len(roles["discovery"]),
        "evaluation": len(roles["evaluation"]),
        "ibd_fit": ibd_counts["fit"],
        "ibd_discovery": ibd_counts["discovery"],
        "ibd_evaluation": ibd_counts["evaluation"],
        "intervals": len(intervals),
        "n_chroms": len(target_chroms),
    }
    return plan, census
