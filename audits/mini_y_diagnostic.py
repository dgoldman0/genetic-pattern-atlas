"""Post-result check of frequency ascertainment versus the original pair screen."""
import argparse
from collections import Counter
import csv
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from pattern_atlas.adapters.discovery import read_intervals, reference_statistics, related_components, unpack_dosage
from pattern_atlas.adapters.phase3 import assay_sites, digest
from pattern_atlas.builders.inputs import CHROMS, COLLECTION, GRID
from pattern_atlas.builders.recurrence import Event, Matcher, mask, strata
from pattern_atlas.components import MarkerState, rare_components
from pattern_atlas.models.linked_cores import strict_calls
from pattern_atlas.models.baselines import fit_loco_pca_suite, project_pca_ridge
from pattern_atlas.models.short_ld import single_draws
from pattern_atlas.research.inputs import load_catalog


def samples(cohort, release_dir):
    links, first = [], {}
    for person in cohort.members:
        links.append((first.setdefault(person.family, person.genetic_id), person.genetic_id))
    cc = related_components(read_intervals(release_dir, COLLECTION), links)
    def group(i):
        return cc[cohort.members[i].genetic_id]
    seen = set()
    selected = []
    for role in (cohort.catalog, cohort.fit_only):
        for i in sorted(role, key=lambda j: cohort.members[j].master_id):
            if group(i) not in seen:
                selected.append(i)
                seen.add(group(i))
        if role is cohort.catalog:
            if len(selected) != 7999:
                raise ValueError("Discovery sample")
            seen.update(map(group, cohort.reference))
    if len(selected) != 8586:
        raise ValueError("Evaluation sample")
    return cohort.panel_rows[selected], np.array([cohort.members[i].region(prefer_registry=False)
                                                  for i in selected])


def run(args):
    data = load_catalog(args.store, args.panel_dir, args.release_dir)
    with args.cores.open() as f:
        cores = list(csv.DictReader(f, delimiter="\t"))
    edges = set()
    for cl in rare_components(data.store):
        edges.update((cl.cols[a], cl.cols[b]) for a, b in cl.pair_local_indices)
    roles = data.plan["roles"]
    ref = np.array([r[0] for r in roles["reference"]])
    cat = np.array([r[0] for r in roles["catalog"]])
    if (len(cores), len(cat), len(edges)) != (47, 8273, 7578):
        raise ValueError("Census")
    selected, regions = samples(data.cohort, args.release_dir)
    sites = assay_sites(args.panel_dir / "markers.snp", GRID,
                        {int(v) for row in cores for v in row["cols"].split(",")})
    axes = fit_loco_pca_suite(data.packed, data.tv, ref, CHROMS)
    rows, counts = [], Counter()
    for c in CHROMS:
        pcs, cover = project_pca_ridge(data.packed, cat, axes[c])
        halves, labels = strata(roles["catalog"], pcs, cover)
        matcher = Matcher(halves, labels)
        cm = {int(col): float(v) for v, col in zip(*data.tv[c])}
        for item in cores:
            if int(item["chrom"]) != c:
                continue
            cols = np.array(list(map(int, item["cols"].split(","))))
            stats = reference_statistics(unpack_dosage(data.packed, ref, cols))
            minor = stats.smoothed < .5
            maf = np.minimum(stats.smoothed, 1-stats.smoothed)
            if not stats.eligible.all() or item["first_allele"] != "".join(map(str, minor.astype(int))):
                raise ValueError("Marker polarity")
            calls = single_draws(unpack_dosage(data.packed, cat, cols))
            events = [Event(str(x), cm[x], cm[x], data.regions.get(x, 0),
                            mask(y >= 0), mask(y == a), data.positions[x])
                      for x, y, a in zip(cols, calls.T, minor)]
            groups = list(range(len(cols)))
            results, original = [], 0
            for i, j in combinations(groups.copy(), 2):
                a, b = events[i], events[j]
                k = [int(((a.match & b.match) & h).bit_count()) for h in matcher.halves]
                if b.start-a.start > .5 or a.region != b.region or a.bp == b.bp:
                    reason = "map"
                else:
                    before = matcher.counts["rare_pair"].copy()
                    matcher.select("rare_pair", (a, b))
                    (reason,) = sorted(set(matcher.counts["rare_pair"]-before)-{"tested"})
                if reason == "selected":
                    u, v = groups[i], groups[j]
                    groups = [u if x == v else x for x in groups]
                old = reason == "selected" and max(maf[i], maf[j]) < .03
                if old != ((int(cols[i]), int(cols[j])) in edges):
                    raise ValueError("Original edge mismatch")
                original += int(old)
                results.append([i, j, reason, k])
            if original != int(item["original_edges"]):
                raise ValueError("Edge census changed")
            kind = ("connected" if len(set(groups)) == 1 else
                    "none" if len(set(groups)) == len(groups) else "partial")
            no_joint = all(r[2] == "map" or min(r[3]) < 4 for r in results)
            if item["novel"] == "1":
                counts[kind] += 1
                counts["no_joint"] += no_joint
                counts["no_rare_pair"] += (maf < .03).sum() < 2
            positions = tuple(map(int, item["positions"].split(",")))
            if any(sites[j][:2] != (c, bp) for j, bp in zip(cols, positions, strict=True)):
                raise ValueError("Incorrect grid")
            sequence = "".join(sites[j][2 if m else 3] for j, m in zip(cols, minor))
            state = MarkerState("GRCh37", c, positions, sequence, GRID, tuple(map(int, cols)),
                                tuple(map(int, minor)), "mini_y_cores.tsv", item["id"])
            raw = single_draws(unpack_dosage(data.packed, selected, cols))
            x = np.where(raw < 0, -1, raw == minor).astype(np.int8).T
            strict = strict_calls(x, maf, 7999)
            exact = (x == 1).all(axis=0)
            if int(strict[7999:].sum()) != int(item["strict"]) or int(exact[7999:].sum()) != int(item["exact"]):
                raise ValueError("Different held-out carriers")
            rows.append(dict(id=item["id"], state=state.identifier, sequence=sequence,
                             catalog_regions=len(set(regions[:7999][exact[:7999]])),
                             evaluation_regions=len(set(regions[7999:][exact[7999:]])),
                             catalog_exact=int(exact[:7999].sum()), catalog_strict=int(strict[:7999].sum()),
                             maf=maf.tolist(), original=original, result=kind,
                             no_joint=no_joint, pairs=results))
    out = dict(counts={k:int(v) for k,v in counts.items()}, rows=rows, cores=digest(args.cores),
               design=digest(Path(__file__).with_name("MINI_Y_DIAGNOSTIC.md")))
    with args.out.open("x") as f:
        json.dump(out, f, sort_keys=True, indent=2)
        f.write("\n")
    print(out["counts"])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("store", "panel-dir", "release-dir", "cores", "out"):
        p.add_argument("--"+name, type=Path, required=True)
    run(p.parse_args())
