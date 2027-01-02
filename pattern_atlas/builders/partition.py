"""Unified five-role, nuclear-family-atomic partitioner for any target chromosome set."""
from __future__ import annotations

from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
from typing import Any, Iterable
import unicodedata

from ..adapters.discovery import (
    CATALOG_REVIEW_PRESETS,
    catalog_review_policy,
    load_catalog_release,
    load_screened_release,
)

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
    # Discovery binds every regional screen to one of these measured
    # links. Its endpoints are already in the component inventory.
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
            "site": _normalize_site(str(rec.get("site") or f"network:{net}")),
            "net_idx": int(net_to_idx[net]),
            "assay": _assay_code(str(rec.get("assay") or "")),
            "millennium": int(float(rec.get("mean_ce", 0.0)) // 1000),
            "full_comp": str(full_comp.get(gid, gid)),
            "close_unit": str(close_unit.get(gid, gid)),
        }

    intervals: list[list[Any]] = []
    ibd_people: set[str] = set()
    ibd_comps: set[str] = set()
    for rec in rel["regional_records"]:
        a, b = rec["a"], rec["b"]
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


def build_catalog_partition(
    release_dir: Path,
    roster_path: Path,
    chroms: Iterable[int],
    markers_path: Path | None = None,
    expected_collection: str | None = None,
    review_policy: str = "catalog",
    include_unassessed: bool = True,
    include_alternate_maps: bool = True,
    include_jewish_exploratory: bool = True,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Partition screened individuals into 3 fit-only descriptive roles (reference, catalog, fit)."""
    review_policy = catalog_review_policy(review_policy)
    if review_policy not in CATALOG_REVIEW_PRESETS:
        raise ValueError(f"Unknown review_policy {review_policy!r}; expected one of {sorted(CATALOG_REVIEW_PRESETS)}")
    reviews = CATALOG_REVIEW_PRESETS[review_policy]
    rel = load_catalog_release(
        release_dir=release_dir,
        roster_path=roster_path,
        markers_path=markers_path,
        expected_collection=expected_collection,
        reviews=reviews,
        include_unassessed=include_unassessed,
        include_alternate_maps=include_alternate_maps,
        include_jewish_exploratory=include_jewish_exploratory,
    )

    return partition_catalog_release(rel, chroms, review_policy=review_policy)


def partition_catalog_release(
    rel: dict[str, Any],
    chroms: Iterable[int],
    *,
    review_policy: str,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Assign the screened release, retaining the full graph for family isolation."""
    review_policy = catalog_review_policy(review_policy)
    if tuple(rel["reviews"]) != CATALOG_REVIEW_PRESETS[review_policy]:
        raise ValueError("Review policy differs from the screened release")
    target_chroms = tuple(sorted(int(c) for c in chroms))
    target_set = set(target_chroms)
    panel = rel["panel"]
    people = panel.people
    roster = rel["roster"]
    index = rel["index"]
    review_by_gid = rel["review_by_gid"]

    all_edges = list(rel["links"])
    all_edges.extend((r["a"], r["b"]) for r in rel["relationships"])
    full_comp = _connected_components(all_edges)

    close_edges = [
        (r["a"], r["b"])
        for r in rel["relationships"]
        if r["relationship"] in ("parent_child", "full_sibling", "akbari_screen_kin")
    ]
    close_unit = _connected_components(close_edges)

    nets = sorted({n for u in index for n in people[u]["source_networks"]})
    net_to_idx = {n: i for i, n in enumerate(nets)}

    person_meta: dict[str, dict[str, Any]] = {}
    person_review: dict[int, str] = {}
    component_site_keys: set[str] = set()
    for gid, row_idx in sorted(index.items(), key=lambda kv: kv[1]):
        rec = people[gid]
        net = min(rec["source_networks"])
        r_cls = review_by_gid[gid]
        person_review[int(row_idx)] = r_cls
        raw_site = str(rec.get("site") or "")
        comp_key = str(full_comp.get(gid, gid))
        if net == "akbari" and not raw_site:
            site_key = f"component:{comp_key}"
            component_site_keys.add(site_key)
        else:
            site_key = _normalize_site(raw_site or f"network:{net}")
        person_meta[gid] = {
            "row": int(row_idx),
            "genetic_id": gid,
            "master_id": str(roster[row_idx]["master_id"]),
            "site": site_key,
            "net_idx": int(net_to_idx[net]),
            "assay": _assay_code(str(rec.get("assay") or "")),
            "millennium": int(float(rec.get("mean_ce", 0.0)) // 1000),
            "full_comp": comp_key,
            "close_unit": str(close_unit.get(gid, gid)),
        }

    paired_intervals: list[tuple[list[Any], dict[str, Any]]] = []
    ibd_people: set[str] = set()
    ibd_comps: set[str] = set()
    layer_map_target: Counter[str] = Counter()
    for rec in rel["catalog_intervals"]:
        c = int(rec["chrom"])
        if c not in target_set:
            continue
        a, b = rec["a"], rec["b"]
        ra, rb = person_meta[a]["row"], person_meta[b]["row"]
        iv_core = [min(ra, rb), max(ra, rb), c, round(float(rec["start_cm"]), 6), round(float(rec["end_cm"]), 6)]
        iv_meta = {
            "source_layer": rec["source_layer"],
            "source_map": rec["source_map"],
            "pair_status": rec["pair_status"],
            "support": rec["support"],
            "orig_start_bp": rec["orig_start_bp"],
            "orig_end_bp": rec["orig_end_bp"],
            "target_marker_digest": rec["target_marker_digest"],
        }
        paired_intervals.append((iv_core, iv_meta))
        ibd_people.add(a)
        ibd_people.add(b)
        ibd_comps.add(person_meta[a]["full_comp"])
        ibd_comps.add(person_meta[b]["full_comp"])
        layer_map_target[f"{rec['source_layer']}:{rec['source_map']}"] += 1

    paired_intervals.sort(key=lambda item: (item[0], item[1]["source_layer"], item[1]["source_map"], item[1]["support"]))
    intervals = [item[0] for item in paired_intervals]
    interval_meta = [item[1] for item in paired_intervals]

    all_sites = sorted({m["site"] for m in person_meta.values()})
    site_to_id = {s: i for i, s in enumerate(all_sites)}

    comp_members: dict[str, list[str]] = defaultdict(list)
    for gid in sorted(person_meta):
        comp_members[person_meta[gid]["full_comp"]].append(gid)

    assigned: dict[str, str] = {}
    excluded_peers = 0

    for comp_id, members in sorted(comp_members.items()):
        if comp_id in ibd_comps:
            for gid in members:
                assigned[gid] = "fit"
            continue
        slot = int(_hkey(SEED_NONIBD, comp_id), 16) % 100
        if slot < 20:
            for gid in members:
                assigned[gid] = "reference"
        else:
            rep = min(members, key=lambda u: _hkey(SEED_REP, u))
            assigned[rep] = "catalog"
            excluded_peers += len(members) - 1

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
        "mode": "catalog",
        "collection": rel["collection"],
        "release": rel["release"],
        "chroms": list(target_chroms),
        "nets": nets,
        "roles": roles,
        "intervals": intervals,
        "interval_meta": interval_meta,
        "person_review": person_review,
        "policy": {
            "review_policy": review_policy,
            "reviews": list(rel["reviews"]),
            "include_unassessed": bool(rel["include_unassessed"]),
            "include_alternate_maps": bool(rel["include_alternate_maps"]),
            "include_jewish_exploratory": bool(rel["include_jewish_exploratory"]),
        },
    }
    if component_site_keys:
        plan["component_only_sites"] = sorted(site_to_id[s] for s in component_site_keys)
    census = {
        "mode": "catalog",
        "review_policy": review_policy,
        "reviews": list(rel["reviews"]),
        "eligible": len(person_meta),
        "eligible_by_review": rel["review_counts"],
        "assigned": len(assigned),
        "catalog_excluded_peers": excluded_peers,
        "reference": len(roles["reference"]),
        "catalog": len(roles["catalog"]),
        "fit": len(roles["fit"]),
        "discovery": 0,
        "evaluation": 0,
        "ibd_fit": ibd_counts["fit"],
        "intervals": len(intervals),
        "intervals_by_layer_map": dict(sorted(layer_map_target.items())),
        "dropped_empty_bp_projections": rel["dropped_empty_bp_projections"],
        "skipped_duplicate_exploratory": rel["skipped_duplicate_exploratory"],
        "n_chroms": len(target_chroms),
    }
    if component_site_keys:
        census["component_only_sites"] = len(component_site_keys)
    if "akbari_excluded_related" in rel:
        census["akbari_excluded_related"] = rel["akbari_excluded_related"]
        census["akbari_kin_edges"] = rel["akbari_kin_edges"]
    return plan, census


def check_partition(store, plan):
    expected = {pid: (role, store.family_unit(pid)) for pid, role in store.person_roles.items()}
    assignments = [(r[5], role, r[8]) for role, entries in plan["roles"].items() for r in entries]
    if len(assignments) != len(expected) or {p: (s, u) for p, s, u in assignments} != expected:
        raise ValueError("Screened roster, split role or family differs from the parent")
    if (plan["collection"] != store.metadata["source_collection"] or
            plan["release"] != store.metadata["source_release"]):
        raise ValueError("Wrong parent collection or graph release")


def representative_rows(entries):
    reps = {}
    for row in sorted(entries, key=lambda r: r[5]):
        reps.setdefault(row[8], row)
    return list(reps.values())
