"""Build the two leak-free pilot study views strictly from registry and roster metadata."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from pathlib import Path
import unicodedata

from records_io import (
    COLLECTION,
    PILOT_CHROMS,
    ROOT,
    SEED_VIEW1_REP,
    SEED_VIEW1_SITE,
    SEED_VIEW2_ROLE,
    bind,
    digest,
    dump_json,
    read,
    require,
    sha,
    table,
)
from select_routes import Cohort, key
from select_families import components


def normalize_site(label: str) -> str:
    return "".join(c for c in unicodedata.normalize("NFKD", label).casefold() if c.isalnum())


def _assay_code(assay: str) -> int:
    low = assay.casefold()
    if "1240k" in low:
        return 0
    if "shotgun" in low:
        return 1
    return 2


def partition_views(release: Path, roster_path: Path) -> tuple[dict, dict]:
    """Create both View 1 (unrelated_sites) and View 2 (ibd_clusters) without reading genotypes."""
    bind()
    cohort = Cohort(release, roster_path)
    panel = cohort.identity.layer.panel
    people = panel.people
    relationships = read(release / "context/merged/relationships.tsv")

    # Full connected components (all links, regional intervals, and recorded relationships)
    all_links = list(cohort.groups.items())
    all_links.extend((r["a"], r["b"]) for r in relationships)
    full_comp = components(all_links)

    # Close-relative atomic units (parent_child and full_sibling only)
    close_links = [
        (r["a"], r["b"])
        for r in relationships
        if r["relationship"] in ("parent_child", "full_sibling")
    ]
    close_unit = components(close_links)

    nets = sorted({n for u in cohort.index for n in cohort.membership[u]})
    net_to_idx = {n: i for i, n in enumerate(nets)}

    # Build person metadata table for all eligible individuals
    person_meta: dict[str, dict] = {}
    for gid, row_idx in sorted(cohort.index.items(), key=lambda kv: kv[1]):
        rec = people[gid]
        roster_row = cohort.roster[row_idx]
        mid = str(roster_row["master_id"])
        site_norm = normalize_site(rec["site"])
        net = min(cohort.membership[gid])
        person_meta[gid] = {
            "row": int(row_idx),
            "genetic_id": gid,
            "master_id": mid,
            "site": site_norm,
            "net_idx": int(net_to_idx[net]),
            "net": net,
            "assay": _assay_code(rec["assay"]),
            "mean_ce": float(rec["mean_ce"]),
            "millennium": int(float(rec["mean_ce"]) // 1000),
            "full_comp": str(full_comp.get(gid, gid)),
            "close_unit": str(close_unit.get(gid, gid)),
        }

    # --- View 1: unrelated_sites (1 representative per connected component, site-disjoint splits) ---
    candidates = sorted(cohort.index, key=lambda u: key(SEED_VIEW1_REP, u))
    one_per_comp: dict[str, str] = {}
    for u in candidates:
        one_per_comp.setdefault(person_meta[u]["full_comp"], u)

    by_site: dict[str, list[str]] = defaultdict(list)
    for u in one_per_comp.values():
        m = person_meta[u]
        if m["site"] not in ("", "none", "unknown", "na") and m["mean_ce"] < 1900.0:
            by_site[m["site"]].append(u)

    view1_roles: dict[str, list[list]] = {r: [] for r in ("reference", "catalog", "discovery", "evaluation")}
    view1_sites: dict[str, int] = Counter()
    for site_id, site in enumerate(sorted(by_site)):
        slot = int(key(SEED_VIEW1_SITE, site), 16) % 100
        if slot < 12:
            role = "reference"
        elif slot < 24:
            role = "catalog"
        elif slot < 62:
            role = "discovery"
        else:
            role = "evaluation"
        view1_sites[role] += 1
        for u in by_site[site][:8]:
            m = person_meta[u]
            # [row_idx, site_id, net_idx, assay, millennium, master_id, genetic_id]
            view1_roles[role].append([
                m["row"],
                site_id,
                m["net_idx"],
                m["assay"],
                m["millennium"],
                m["master_id"],
                m["genetic_id"],
            ])

    # Verify View 1 invariants
    v1_rows = [x[0] for grp in view1_roles.values() for x in grp]
    v1_masters = [x[5] for grp in view1_roles.values() for x in grp]
    require(len(set(v1_rows)) == len(v1_rows), "View 1 duplicate row")
    require(len(set(v1_masters)) == len(v1_masters), "View 1 duplicate master_id")
    require(sum(len({x[1] for x in grp}) for grp in view1_roles.values()) == len(by_site), "View 1 site reuse")

    # --- View 2: ibd_clusters (chr20-22 regional intervals, nuclear-family-grouped splits) ---
    import json

    pins = {r["file"]: r for r in read(release / "checksums.tsv")}
    reg_raw = (release / "context/merged/regional_intervals.jsonl").read_bytes()
    require(sha(reg_raw) == pins["context/merged/regional_intervals.jsonl"]["sha256"], "regional_intervals sha")
    lines = reg_raw.splitlines()
    header = json.loads(lines[0])
    require(header["release"] == cohort.identity.release, "Wrong regional release")

    pilot_set = set(PILOT_CHROMS)
    pilot_intervals: list[list] = []  # [row_a, row_b, chrom, start_cm, end_cm]
    pilot_comp_ids: set[str] = set()
    pilot_people: set[str] = set()
    for raw_line in lines[1:]:
        rec = json.loads(raw_line)
        require(rec["map_id"] == "grch37_1240k_std", "Wrong map_id")
        a, b = rec["a"], rec["b"]
        if a not in person_meta or b not in person_meta:
            continue
        ra, rb = person_meta[a]["row"], person_meta[b]["row"]
        for iv in rec["intervals"]:
            c = int(iv["chrom"])
            if c not in pilot_set:
                continue
            pilot_intervals.append([
                min(ra, rb),
                max(ra, rb),
                c,
                round(float(iv["start_cm"]), 6),
                round(float(iv["end_cm"]), 6),
            ])
            pilot_people.add(a)
            pilot_people.add(b)
            pilot_comp_ids.add(person_meta[a]["full_comp"])
            pilot_comp_ids.add(person_meta[b]["full_comp"])
    pilot_intervals.sort()

    # Map each nuclear-family unit to a unique View 2 split role
    unit_members: dict[str, list[str]] = defaultdict(list)
    for gid in sorted(person_meta):
        unit_members[person_meta[gid]["close_unit"]].append(gid)

    # Stable deterministic site_id registry across all eligible people
    all_sites = sorted({m["site"] for m in person_meta.values()})
    site_to_id = {s: i for i, s in enumerate(all_sites)}

    view2_roles: dict[str, list[list]] = {r: [] for r in ("reference", "fit", "discovery", "evaluation")}
    view2_ibd_counts: Counter[str] = Counter()
    for unit_id, members in sorted(unit_members.items()):
        has_pilot_comp = any(person_meta[u]["full_comp"] in pilot_comp_ids for u in members)
        if not has_pilot_comp and (int(key(SEED_VIEW2_ROLE, "ref", unit_id), 16) % 100) < 30:
            role = "reference"
        else:
            slot = int(key(SEED_VIEW2_ROLE, unit_id), 16) % 100
            if slot < 50:
                role = "fit"
            elif slot < 75:
                role = "discovery"
            else:
                role = "evaluation"
        for u in members:
            m = person_meta[u]
            in_pilot = int(u in pilot_people)
            if in_pilot:
                view2_ibd_counts[role] += 1
            # [row_idx, site_id, net_idx, assay, millennium, master_id, genetic_id, in_pilot_ibd, close_unit]
            view2_roles[role].append([
                m["row"],
                site_to_id[m["site"]],
                m["net_idx"],
                m["assay"],
                m["millennium"],
                m["master_id"],
                m["genetic_id"],
                in_pilot,
                m["close_unit"],
            ])

    # Verify View 2 invariants: unique rows, unique master_ids, and zero nuclear-family leakage
    v2_rows = [x[0] for grp in view2_roles.values() for x in grp]
    v2_masters = [x[5] for grp in view2_roles.values() for x in grp]
    require(len(set(v2_rows)) == len(v2_rows) == len(person_meta), "View 2 row coverage mismatch")
    require(len(set(v2_masters)) == len(v2_masters), "View 2 duplicate master_id")
    unit_role_check: dict[str, str] = {}
    for role, grp in view2_roles.items():
        for x in grp:
            u = x[8]
            if u in unit_role_check:
                require(unit_role_check[u] == role, f"Nuclear family {u} split across roles")
            unit_role_check[u] = role
    require(view2_ibd_counts["reference"] == 0, "Pilot IBD member leaked into View 2 reference")

    plan = {
        "collection": COLLECTION,
        "release": cohort.identity.release,
        "pilot_chroms": list(PILOT_CHROMS),
        "nets": nets,
        "view1_unrelated_sites": view1_roles,
        "view2_ibd_clusters": view2_roles,
        "pilot_intervals": pilot_intervals,
    }
    census = {
        "eligible": len(person_meta),
        "full_components": len(one_per_comp),
        "close_units": len(unit_members),
        "v1_sites": len(by_site),
        "v1_reference": len(view1_roles["reference"]),
        "v1_catalog": len(view1_roles["catalog"]),
        "v1_discovery": len(view1_roles["discovery"]),
        "v1_evaluation": len(view1_roles["evaluation"]),
        "v1_reference_sites": view1_sites["reference"],
        "v1_catalog_sites": view1_sites["catalog"],
        "v1_discovery_sites": view1_sites["discovery"],
        "v1_evaluation_sites": view1_sites["evaluation"],
        "v2_reference": len(view2_roles["reference"]),
        "v2_fit": len(view2_roles["fit"]),
        "v2_discovery": len(view2_roles["discovery"]),
        "v2_evaluation": len(view2_roles["evaluation"]),
        "v2_ibd_fit": view2_ibd_counts["fit"],
        "v2_ibd_discovery": view2_ibd_counts["discovery"],
        "v2_ibd_evaluation": view2_ibd_counts["evaluation"],
        "pilot_intervals": len(pilot_intervals),
    }
    return plan, census


def run(args: argparse.Namespace) -> None:
    plan, census = partition_views(args.release, args.roster)
    args.output.mkdir(parents=True, exist_ok=True)
    plan_path = args.output / "plan.json"
    dump_json(plan_path, plan)
    census.update(bytes=plan_path.stat().st_size, sha256=digest(plan_path))
    sel_bytes = table([census])
    (args.output / "selection.tsv").write_bytes(sel_bytes)
    committed_sel = ROOT / "selection.tsv"
    if committed_sel.exists():
        require(committed_sel.read_bytes() == sel_bytes, "Selection partition changed")
    print(census)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("release", "roster", "output"):
        parser.add_argument(name, type=Path)
    run(parser.parse_args())
