"""Screen the archived measurements against the exact survey population."""
from __future__ import annotations

import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from pattern_atlas.adapters.discovery import read_intervals, related_components, unpack_dosage
from pattern_atlas.adapters.phase3 import digest
from pattern_atlas.builders.inputs import CHROMS, COLLECTION
from pattern_atlas.models.short_ld import single_draws
from pattern_atlas.research.core_inputs import representatives
from pattern_atlas.research.diploid_inputs import DESIGN, INVENTORY, check, survey, table, verify
from pattern_atlas.research.inputs import load_catalog


def period(date):
    return "early" if date <= -1000 else "late" if date >= 1 else "middle"


def linked_people(inv, cohort, release):
    source = read_intervals(release, COLLECTION)
    held = {i for pair in source.registry.layer.holds for i in pair}
    rows = inv["people"]
    by_id = {m.master_id: m for m in cohort.members}
    ids = {gid: p["master_id"] for gid, p in source.panel.people.items()}
    # Use a separate namespace for biological individuals and their assays.
    edges = [(g, "id|"+n) for g, n in ids.items()]
    edges.extend(("id|"+a, "id|"+b) for a, b in inv["links"])
    edges.extend((m.genetic_id, "family|"+m.family) for m in cohort.members)
    edges.extend(("id|"+r["name"], "id|"+r["name"]) for r in rows)
    group = related_components(source, edges)
    inside = {group[m.genetic_id] for m in cohort.members}
    excluded = {ids[g] for g in held if g in ids}
    seen = set()
    for row in sorted(rows, key=lambda r: (r["source"] != "DG", r["name"])):
        n = row["name"]
        g = group["id|"+n]
        if row["source"] == "reads":
            check(cohort.members[row["index"]].master_id == n, "Study 83 sample order")
        check(row["assay"] not in ids or ids[row["assay"]] == n, "Assay alias")
        row.update(component=g, held=n in excluded, atlas=n in by_id, period=period(row["date"]),
                   connected=g in inside, role=by_id[n].role if n in by_id else "outside",
                   representative=g not in seen and n not in excluded)
        if row["representative"]:
            seen.add(g)
    check(sum(r["atlas"] for r in rows) == 88, "Unexpected prior overlap")
    return rows, by_id


def prepare(args):
    _, ledger = survey(args.evidence)
    inv = json.loads(verify(args.prepared/"inventory.json", INVENTORY).read_text())
    check(inv["design"] == DESIGN, "Study mismatch")
    data = load_catalog(args.store, args.panel_dir, args.release_dir)
    check(data.versions == ledger["inputs"]["versions"], "Discovery version mismatch")
    cat, fit = representatives(data.cohort, args.release_dir)
    ordering = "\n".join(data.cohort.members[i].master_id for i in np.r_[cat, fit])
    check(sha256(ordering.encode()).hexdigest() == ledger["inputs"]["individuals_sha256"], "Ordering")
    people, atlas = linked_people(inv, data.cohort, args.release_dir)
    present = [i for i, r in enumerate(people) if r["atlas"]]
    use = np.array([atlas[people[i]["name"]].panel_row for i in present])
    idx = np.array([atlas[r["name"]].panel_row for r in people[68:]])
    counts = np.zeros((33, 2), dtype=int)
    cache = {}
    args.out.mkdir()
    for c in CHROMS:
        key = f"{c}.npz"
        with np.load(verify(args.prepared/key, inv["files"][key])) as z:
            old = single_draws(unpack_dosage(data.packed, idx, z["concordance_cols"])).T
            high = z["homozygous"]
            good = (old >= 0) & (high >= 0)
            counts[:, 0] += good.sum(0)
            counts[:, 1] += ((old != high) & good).sum(0)
            base = np.full((len(z["cols"]), len(people)), -1, np.int8)
            base[:, present] = single_draws(unpack_dosage(data.packed, use, z["cols"])).T
            path = args.out/f"{c}.npy"
            np.save(path, base)
            cache[path.name] = digest(path)
    qc = {r["sample"]: (int(r["tested"]), int(r["discordant"])) for r in table(args.meta, "archive_panel")}
    for row, pair in zip(people[68:], counts, strict=True):
        check(tuple(pair) == qc[row["name"]], f"Study 83 concordance {row['name']}")
    summary = dict(people=people, files=cache, counts=counts.sum(axis=0).tolist(), versions=data.versions,
                   inventory=INVENTORY)
    (args.out/"screen.json").write_text(json.dumps(summary, sort_keys=True, indent=2)+"\n")
    print(data.versions, summary["counts"], Counter((p["source"], p["period"], p["atlas"],
          p["connected"], p["representative"], p["held"]) for p in people))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("meta", "prepared", "store", "panel-dir", "release-dir", "evidence", "out"):
        parser.add_argument("--"+key, type=Path, required=True)
    prepare(parser.parse_args())
