"""Build a unified five-role, zero-leakage partition across both biological scales."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path
import unicodedata

from cs_io import (
    COLLECTION,
    PILOT_CHROMS,
    ROOT,
    SEED_CS_NONIBD,
    SEED_CS_REP,
    SEED_CS_UNIFIED,
    bind,
    digest,
    dump_json,
    read,
    require,
    sha,
    table,
)
from select_families import components
from select_routes import Cohort, key


def normalize_site(label: str) -> str:
    return "".join(c for c in unicodedata.normalize("NFKD", label).casefold() if c.isalnum())


def _assay_code(assay: str) -> int:
    low = assay.casefold()
    if "1240k" in low:
        return 0
    if "shotgun" in low:
        return 1
    return 2


def build_unified_partition(release: Path, roster_path: Path) -> tuple[dict, dict]:
    """Partition all 11,215 eligible individuals into five strictly disjoint global roles.

    Roles:
      - reference: non-IBD components (~20% of non-IBD) for allele freqs and chr1-19 PCA
      - catalog:   non-IBD components (~20% of non-IBD, 1 rep per component) for 0.5 cM short-LD templates
      - fit:       50% of remaining atomic nuclear-family units (incl. ~50% of chr20-22 IBD participants)
      - discovery: 25% of remaining atomic nuclear-family units (incl. ~25% of chr20-22 IBD participants)
      - evaluation:25% of remaining atomic nuclear-family units (incl. ~25% of chr20-22 IBD participants)

    Zero biological individuals and zero nuclear-family units straddle any two roles.
    """
    bind()
    cohort = Cohort(release, roster_path)
    panel = cohort.identity.layer.panel
    people = panel.people
    relationships = read(release / "context/merged/relationships.tsv")

    all_links = list(cohort.groups.items())
    all_links.extend((r["a"], r["b"]) for r in relationships)
    full_comp = components(all_links)

    close_links = [
        (r["a"], r["b"])
        for r in relationships
        if r["relationship"] in ("parent_child", "full_sibling")
    ]
    close_unit = components(close_links)

    nets = sorted({n for u in cohort.index for n in cohort.membership[u]})
    net_to_idx = {n: i for i, n in enumerate(nets)}

    person_meta: dict[str, dict] = {}
    for gid, row_idx in sorted(cohort.index.items(), key=lambda kv: kv[1]):
        rec = people[gid]
        roster_row = cohort.roster[row_idx]
        site_norm = normalize_site(rec["site"])
        net = min(cohort.membership[gid])
        person_meta[gid] = {
            "row": int(row_idx),
            "genetic_id": gid,
            "master_id": str(roster_row["master_id"]),
            "site": site_norm,
            "net_idx": int(net_to_idx[net]),
            "assay": _assay_code(rec["assay"]),
            "mean_ce": float(rec["mean_ce"]),
            "millennium": int(float(rec["mean_ce"]) // 1000),
            "full_comp": str(full_comp.get(gid, gid)),
            "close_unit": str(close_unit.get(gid, gid)),
        }

    # Load verified chr20-22 regional intervals
    pins = {r["file"]: r for r in read(release / "checksums.tsv")}
    reg_raw = (release / "context/merged/regional_intervals.jsonl").read_bytes()
    require(sha(reg_raw) == pins["context/merged/regional_intervals.jsonl"]["sha256"], "regional_intervals sha")
    lines = reg_raw.splitlines()
    header = json.loads(lines[0])
    require(header["release"] == cohort.identity.release, "Wrong regional release")

    pilot_set = set(PILOT_CHROMS)
    pilot_intervals: list[list] = []
    pilot_people: set[str] = set()
    pilot_comp_ids: set[str] = set()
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

    all_sites = sorted({m["site"] for m in person_meta.values()})
    site_to_id = {s: i for i, s in enumerate(all_sites)}

    # Group by full_comp first to isolate reference and catalog strictly from chr20-22 IBD components
    comp_members: dict[str, list[str]] = defaultdict(list)
    for gid in sorted(person_meta):
        comp_members[person_meta[gid]["full_comp"]].append(gid)

    roles: dict[str, list[list]] = {r: [] for r in ("reference", "catalog", "fit", "discovery", "evaluation")}
    assigned_role: dict[str, str] = {}
    remaining_units: dict[str, list[str]] = defaultdict(list)
    catalog_dropped_comp_peers = 0

    for comp_id, members in sorted(comp_members.items()):
        if comp_id not in pilot_comp_ids:
            slot = int(key(SEED_CS_NONIBD, comp_id), 16) % 100
            if slot < 20:
                for gid in members:
                    assigned_role[gid] = "reference"
                continue
            if slot < 40:
                # Pick 1 representative per component for short_ld catalog; keep peers out of discovery/eval
                rep = min(members, key=lambda u: key(SEED_CS_REP, u))
                assigned_role[rep] = "catalog"
                catalog_dropped_comp_peers += len(members) - 1
                continue
        for gid in members:
            remaining_units[person_meta[gid]["close_unit"]].append(gid)

    # Allocate all remaining nuclear-family units into fit (50%), discovery (25%), evaluation (25%)
    for unit_id, members in sorted(remaining_units.items()):
        slot = int(key(SEED_CS_UNIFIED, unit_id), 16) % 100
        if slot < 50:
            role = "fit"
        elif slot < 75:
            role = "discovery"
        else:
            role = "evaluation"
        for gid in members:
            assigned_role[gid] = role

    ibd_counts: Counter[str] = Counter()
    for gid, role in sorted(assigned_role.items()):
        m = person_meta[gid]
        in_ibd = int(gid in pilot_people)
        if in_ibd:
            ibd_counts[role] += 1
        # [row_idx, site_id, net_idx, assay, millennium, master_id, genetic_id, in_pilot_ibd, close_unit]
        roles[role].append([
            m["row"],
            site_to_id[m["site"]],
            m["net_idx"],
            m["assay"],
            m["millennium"],
            m["master_id"],
            m["genetic_id"],
            in_ibd,
            m["close_unit"],
        ])

    # Strict invariants: zero person overlap, zero nuclear-family straddling, zero IBD in reference/catalog
    all_rows = [x[0] for grp in roles.values() for x in grp]
    all_masters = [x[5] for grp in roles.values() for x in grp]
    require(len(set(all_rows)) == len(all_rows), "Duplicate row across roles")
    require(len(set(all_masters)) == len(all_masters), "Duplicate master_id across roles")
    require(ibd_counts["reference"] == 0 and ibd_counts["catalog"] == 0, "Pilot IBD leaked into reference/catalog")

    unit_roles: dict[str, str] = {}
    for role, grp in roles.items():
        for x in grp:
            u = x[8]
            if u in unit_roles:
                require(unit_roles[u] == role, f"Nuclear family {u} straddles {unit_roles[u]} and {role}")
            unit_roles[u] = role

    plan = {
        "collection": COLLECTION,
        "release": cohort.identity.release,
        "pilot_chroms": list(PILOT_CHROMS),
        "nets": nets,
        "roles": roles,
        "pilot_intervals": pilot_intervals,
    }
    census = {
        "eligible": len(person_meta),
        "assigned": len(assigned_role),
        "catalog_excluded_peers": catalog_dropped_comp_peers,
        "reference": len(roles["reference"]),
        "catalog": len(roles["catalog"]),
        "fit": len(roles["fit"]),
        "discovery": len(roles["discovery"]),
        "evaluation": len(roles["evaluation"]),
        "ibd_fit": ibd_counts["fit"],
        "ibd_discovery": ibd_counts["discovery"],
        "ibd_evaluation": ibd_counts["evaluation"],
        "pilot_intervals": len(pilot_intervals),
    }
    return plan, census


def run(args: argparse.Namespace) -> None:
    plan, census = build_unified_partition(args.release, args.roster)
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
