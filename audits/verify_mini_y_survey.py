"""Verify the compact Atlas supplement or recount its complete external evidence."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import gzip
from hashlib import sha256
import json
import math
from pathlib import Path

HERE = Path(__file__).parent
FILES = ("mini_y_survey.json", "mini_y_cores.tsv", "mini_y_pairs.tsv", "mini_y_branches.tsv")
LEVELS = ("target", "ancient", "phase", "joint", "block")
BOUNDS = {"target": .015, "ancient": .01, "phase": .015, "block": .005,
          "ancient_branch": .0025, "modern_branch": .0025}
EVIDENCE = "cd1452c8d8ee4a642397ec66f9266dadbddac9768e7181c57f5142b6c1e65e3f"
PLACEMENTS = "6f0f597d70db2c5c177167e4d4dc7e0a686d0802a2c9f7c68c084a2eef0c7974"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def check(valid, text):
    if not valid:
        raise ValueError(text)


def dump(path, rows):
    with path.open("x", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def prior(folder, manifest, store):
    from pattern_atlas.components import rare_components
    from pattern_atlas.store import AtlasStore

    def rows(name):
        path = folder/f"{name}.tsv"
        check(digest(path) == manifest["sources"][name], name)
        with path.open() as f:
            return list(csv.DictReader(f, delimiter="\t"))

    states, alt = rows("all_rare_haplotypes"), rows("patterns")
    leads = {r["cluster_id"] for r in states if r["regional_tier"] == "tier2_regional"
             and r["n_markers"] == "2" and int(r["n_pre_lgm_held_m2"]) == 0
             and (float(r["held_span_yr"] or 0) >= 2000 or int(r["bio_deep_persistent_global_rep"]))}
    census = dict(fitted=len(states), eligible=sum(int(r["n_markers"]) >= 3 for r in states),
                  tier1=sum(r["regional_tier"] == "tier1_mini_y" for r in states),
                  near=len(leads), independent=len(rows("states")), alternative=len(alt),
                  distinct_alternative=len({r["cols"] for r in alt}))
    check(list(census.values()) == [3204, 1140, 123, 271, 93, 957, 897], "Inherited cohort")
    check(digest(store/"manifest.json") == manifest["inputs"]["inputs"]["store_manifest"], "Wrong store")
    original = {c.cluster_id: frozenset(c.cols)
                for c in rare_components(AtlasStore.load(store, load_incidences=False))}
    grids = set(original.values())
    sites = set().union(*grids)
    check(len(grids) == 3131 and len(sites) == 8425 and
          all(len(original[r["cluster_id"]]) == int(r["n_markers"]) for r in states), "Original grids")
    others = [frozenset(map(int, r["cols"].split(","))) for r in alt]
    overlap = Counter("exact" if g in grids else "regrouped" if g <= sites else
                      "additional" if g & sites else "disjoint" for g in others)
    extended = sorted(k for k in leads if any(original[k] < g for g in others))
    check(overlap == {"exact": 765, "regrouped": 80, "additional": 104, "disjoint": 8}
          and len(extended) == 6, "Study 87 overlap")
    census.update(overlap=dict(overlap), extended=extended)
    return leads, census


def adjusted(records):
    """Holm step-down in sorted order, including p=1 for unsupported tests."""
    bound = 0.
    for i, (p, q) in enumerate(sorted(records)):
        check(0 <= p <= 1, "Invalid tail")
        bound = max(bound, min(1., (len(records)-i)*p))
        check(math.isclose(q, bound, rel_tol=1e-12, abs_tol=1e-250), "Adjusted tail mismatch")


def check_primary(r, families):
    cols, minor = r["cols"], r["minor"]
    code = str(r["chrom"])+"|"+",".join(f"{c}={m}" for c, m in zip(cols, minor, strict=True))
    check(r["id"] == "core_"+sha256(code.encode()).hexdigest()[:20], "Allele identity")
    check(len(set(r["bp"])) == len(cols) >= 3 and r["bp"] == sorted(r["bp"]), "Physical span")
    primary = r["tests"][str(r["hidden"])]
    check(primary["p"] == r["p"], "Wrong hidden site")
    def eligible(test):
        return test["hits"] >= 3 and test["sites"] >= 2 and test["gain"] > 0
    full = (max(t["p"] for t in r["tests"].values()) if len(r["tests"]) == len(cols)
            and all(map(eligible, r["tests"].values())) else 1.)
    check(r["full_p"] == full, "Missing or inconsistent reverse prediction")
    a, b, c = r["adjusted"]
    families["target"].append((r["p"], a))
    families["ancient"].append((full, b))
    families["phase"].append((r["modern"]["p"] if r["modern"] else 1., c))
    check((a <= .015 and eligible(primary)) == r["target"] and (b <= .01) == r["ancient"]
          and (c <= .015 and r["modern"]["copies"] >= 4) == r["phase"]
          and (r["phase"] and r["target"]) == r["joint"], "Test decision")
    for test in r["tests"].values():
        check(test["floor"] <= test["p"]+1e-14 and test["sites"] <= test["hits"]
              <= min(test["exposed"], test["target_minor"]) <= test["measured"] <= 587, "Target counts")


def compact_record(r):
    tests = list(r["tests"].values())
    gain = sum(t["over_single"] for t in tests)
    return dict(id=r["id"], chrom=r["chrom"], start_bp=r["bp"][0], end_bp=r["bp"][-1],
                positions=",".join(map(str, r["bp"])), cols=",".join(map(str, r["cols"])),
                first_allele="".join(map(str, r["minor"])), parents=",".join(r["parents"]),
                routes=",".join(r["routes"]), novel=int(r["novel"]), original_edges=r["old_edges"],
                all_adjusted=r["adjusted"][1], phase_adjusted=r["adjusted"][2],
                phased_copies=r["modern"]["copies"] if r["modern"] else "",
                phase=int(r["phase"]), block=int(r["block"]),
                min_hits=min(t["hits"] for t in tests), min_sites=min(t["sites"] for t in tests),
                strict=r["strict"]["n"], exact=r["exact"]["n"], first_mean_ce=r["exact"]["earliest"],
                last_mean_ce=r["exact"]["latest"], gain_over_single_nats=round(gain, 8),
                paired=sum(t["paired"] for t in tests))


def regions(rows):
    result = []
    for r in sorted(rows, key=lambda v: (v["chrom"], v["start_bp"])):
        if result and r["chrom"] == result[-1][0] and r["start_bp"] <= result[-1][2]:
            result[-1][2] = max(result[-1][2], r["end_bp"])
        else:
            result.append([r["chrom"], r["start_bp"], r["end_bp"]])
    return result


def resolution(tests, admitted):
    """How much precision can the observed paired tag counts provide?"""
    def summarize(rows):
        if not rows:
            return {"n": 0}
        return dict(n=len(rows), observations=dict(sorted(Counter(r["n"] for r in rows).items())),
                    largest=max(r["n"] for r in rows), best_conditional_tail=min(r["floor"] for r in rows),
                    best_observed_tail=min(r["p"] for r in rows),
                    both_states=sum(min(r["both"], r["neither"]) >= 2 for r in rows),
                    both_periods=sum(min(r["early"]+r["late"]) >= 1 for r in rows))

    return dict(all=summarize([t["ancient"] for _, t in tests]),
                admitted=summarize([t["ancient"] for key, t in tests if key in admitted]))


def branch_summary(tests, eligible, ancient):
    counts = Counter()
    for kind, level in (("modern", "modern_branch"), ("ancient", "ancient_branch")):
        ordered = sorted((t for _, t in tests if kind in t), key=lambda t: t[kind]["p"])
        bound = 0.
        for i, t in enumerate(ordered):
            d = t[kind]
            check(d["n"] == sum(d[k] for k in ("both", "neither", "left_only", "right_only")),
                  "Branch table")
            bound = max(bound, min(1., d["p"]*(len(ordered)-i)))
            d["adjusted"] = bound
            d["pass"] = min(d["both"], d["neither"]) >= 2 and bound <= BOUNDS[level]
            counts[kind+"_tests"] += 1
            counts[kind+"_four"] += d["n"] >= 4
            counts[kind+"_can_reach_first"] += d["floor"] <= BOUNDS[level]/len(ordered)
            counts[kind+"_supported"] += d["pass"]
    hits, splits = [], []
    for key, t in tests:
        if key in ancient:
            counts["admitted_tests"] += 1
            counts["admitted_four"] += t["ancient"]["n"] >= 4
        if t["route"] == "phased" and t["modern"]["pass"]:
            v = t["modern"]
            a = t["ancient"]
            splits.append(dict(id=key, left=t["tags"][0], right=t["tags"][1], same=t["tags"][2],
                               n=v["n"], both=v["both"], neither=v["neither"],
                               left_only=v["left_only"], right_only=v["right_only"],
                               adjusted=v["adjusted"], admitted=int(key in ancient),
                               ancient_n=a["n"], ancient_adjusted=a["adjusted"]))
        a = t["ancient"]
        if t["route"] == "phased":
            if not t["modern"]["pass"] or key not in eligible:
                continue
        elif key not in ancient:
            continue
        if a["pass"]:
            counts["replicated"] += 1
            if min(a["early"]+a["late"]) >= 1:
                hits.append([key, t])
    counts["persistent"] = len(hits)
    counts["modern_distinct_cores"] = len({r["id"] for r in splits})
    counts["modern_unique_tags"] = len({(r["left"], r["right"], r["same"]) for r in splits})
    counts["modern_on_admitted"] = sum(r["admitted"] for r in splits)
    return dict(counts), hits, splits


def collect(folder, arm, leads):
    census, win, dense, trees = Counter(), Counter(), Counter(), Counter()
    pools, families = defaultdict(Counter), defaultdict(list)
    accepted, pairs, branches, ids = [], [], [], set()
    linked, joint = set(), set()
    lead_hits, lead_floor, lead_aligned = set(), {}, set()
    for chrom in range(1, 23):
        with gzip.open(folder/f"cores-{arm}-{chrom}.json.gz") as f:
            doc = json.load(f)
        census.update(doc["counts"])
        win.update(doc["windows"])
        check(len(doc["rows"]) == doc["counts"]["nominated"], "Missing definitions")
        expanded, blocked = defaultdict(list), set()
        for d in doc["dense"]:
            dense["groups"] += 1
            families["block"].append((d["p"], d["adjusted"]))
            if d["adjusted"] <= .005:
                blocked.add(d["id"])
                dense["passes"] += 1
            if all(min(t["measured"]) >= 3 for t in d["stats"]):
                dense["all_doses"] += 1
                rates = [[v/n for v, n in zip(t["yes"], t["measured"])] for t in d["stats"]]
                dense["monotone"] += all(a < b < c for a, b, c in rates)
        expected_trees = set()
        for r in doc["rows"]:
            check_primary(r, families)
            check(r["id"] not in ids and chrom == r["chrom"] and r["block"] == (r["id"] in blocked),
                  "Duplicate or misbound definition")
            ids.add(r["id"])
            if "extended" in r["routes"]:
                for key in doc["pairs"].keys() & set(r["parents"]):
                    expanded[key].append(r)
                    if key in leads and not r["flag"]:
                        test = r["tests"][str(r["hidden"])]
                        if test["hits"] >= 3 and test["sites"] >= 2:
                            lead_hits.add(key)
                        if r["modern"]:
                            lead_aligned.add(key)
                        lead_floor[key] = min(lead_floor.get(key, 1.), test["floor"])
            groups = ["all"]
            if r["flag"]:
                groups.append("structural")
            else:
                groups.extend(["clear", "novel" if r["novel"] else "known", *r["routes"]])
                if r["novel"] and not r["old_edges"]:
                    groups.append("no_edge")
                if r["novel"] and max(r["maf"]) < .03:
                    groups.append("original_frequency")
                if r["joint"]:
                    joint.add(r["id"])
                if r["ancient"]:
                    accepted.append(compact_record(r))
                    linked.add(r["id"])
                if r["discovery"]["n"] >= 4 or r["phase"]:
                    expected_trees.add(r["id"])
            for group in groups:
                pool = pools[group]
                pool["n"] += 1
                pool["aligned"] += r["modern"] is not None
                pool["hits3"] += r["tests"][str(r["hidden"])]["hits"] >= 3
                for level in LEVELS:
                    pool[level] += r[level]
        for key, record in sorted(doc["pairs"].items()):
            v = expanded[key]
            check(len(v) == len(set(record["choices"].values())), "Missing pair test")
            counts = {k: sum(r[k] and not r["flag"] for r in v) for k in LEVELS}
            pairs.append(dict(component=key, chrom=chrom, near=int(key in leads),
                              tried=record["tried"], nominated=len(v), **counts))
        with gzip.open(folder/f"trees-{arm}-{chrom}.json.gz") as f:
            recon = json.load(f)
        check(expected_trees == {r["id"] for r in recon}, "Missing branch search")
        for rec in recon:
            for route in ("ancient", "phased"):
                if route not in rec:
                    continue
                windows = rec[route] if route == "ancient" else [rec[route]]
                trees[route+"_cores"] += 1
                trees[route+"_runs"] += sum(len(w["runs"]) for w in windows)
                trees[route+"_conflict_cores"] += any(w["conflicts"] for w in windows)
                trees[route+"_with_runs"] += any(w["runs"] for w in windows)
                trees[route+"_testable"] += any(t["route"] == route for t in rec["tests"])
            branches.extend((rec["id"], t) for t in rec["tests"])
    for family in families.values():
        adjusted(family)
    check(census["pairs"] == len(pairs) == 2064 and census["rare"] == 65451 and
          census["old_edges"] == 7578 and sum(v["near"] for v in pairs) == 271, "Baseline changed")
    bt, hits, splits = branch_summary(branches, linked | joint, linked)
    trees.update(bt)
    pair_counts = {name: {k: sum(v[k] > 0 for v in part) for k in ("tried", "nominated", *LEVELS)}
                   for name, part in (("all", pairs), ("near", [p for p in pairs if p["near"]]))}
    pair_counts["near"].update(sites_hits=len(lead_hits), aligned=len(lead_aligned),
                               attainable=sum(p <= .015/len(ids) for p in lead_floor.values()))
    gains = {}
    for key, subset in (("all", accepted), ("novel", [r for r in accepted if r["novel"]])):
        gains[key] = dict(merged=len(regions(subset)), phase=sum(r["phase"] for r in subset),
                          unaligned=sum(r["phased_copies"] == "" for r in subset),
                          paired=sum(r["paired"] for r in subset),
                          aggregate_nats=round(math.fsum(r["gain_over_single_nats"] for r in subset), 6),
                          positive=sum(r["gain_over_single_nats"] > 0 for r in subset),
                          negative=sum(r["gain_over_single_nats"] < 0 for r in subset),
                          span2000=sum(r["exact"] >= 2 and r["last_mean_ce"]-r["first_mean_ce"] >= 2000
                                       for r in subset))
    return dict(search=census, windows=win, dense=dense, trees=trees, strata=dict(pools),
                resolution=resolution(branches, linked),
                pairs=pair_counts, approved=gains, persistent=hits), accepted, pairs, splits


def build(evidence, inputs, output, store):
    check(digest(evidence/"manifest.json") == EVIDENCE, "Evidence manifest mismatch")
    check(digest(inputs/"placements.json") == PLACEMENTS, "Study 90 replay changed")
    manifest = json.loads((evidence/"manifest.json").read_text())
    check(digest(HERE/"MINI_Y_SURVEY_DESIGN.md") == manifest["design"], "Design mismatch")
    check(set(manifest["files"]) == {f"{kind}-{arm}-{c}.json.gz" for c in range(1, 23)
                                     for kind in ("cores", "trees") for arm in ("real", "shuffle")},
          "Evidence inventory")
    for name, expected in manifest["files"].items():
        check(digest(evidence/name) == expected, name)
    leads, inherited = prior(inputs, manifest, store)
    shuffle, _, _, _ = collect(evidence, "shuffle", leads)
    real, rows, pairs, splits = collect(evidence, "real", leads)
    for key in ("ancient", "joint", "block"):
        check(not shuffle["strata"]["novel"][key], "Control escalation required")
    check(not shuffle["persistent"] and not any(manifest["control"].values()), "Control failure")
    output.mkdir()
    dump(output/FILES[1], rows)
    dump(output/FILES[2], pairs)
    dump(output/FILES[3], splits)
    extra = inputs/"mini_y_diagnostic.json"
    diagnostic = json.loads(extra.read_text())
    check(diagnostic["cores"] == digest(output/FILES[1]) and
          diagnostic["design"] == digest(HERE/"MINI_Y_DIAGNOSTIC.md"), "Diagnostic pins")
    (output/extra.name).write_bytes(extra.read_bytes())
    check({d["id"] for d in diagnostic["rows"]} == {r["id"] for r in rows}, "Diagnostic definitions")
    from pattern_atlas.models.local_trees import branch_controls
    power = [dict(n=n, linked=linked, trials=len(ps), nominal=int(sum(ps <= .05)),
                  corrected=int(sum(ps <= .0025/real["trees"]["ancient_tests"])))
             for n, linked, ps in branch_controls()]
    out = dict(real=real, shuffle=shuffle, inherited=inherited, power=power,
               pair_diagnostic=diagnostic["counts"],
               placements=json.loads((inputs/"placements.json").read_text()),
               evidence=digest(evidence/"manifest.json"), bounds=BOUNDS,
               inputs=manifest["inputs"]["inputs"], design=manifest["design"],
               compact={name: digest(output/name) for name in (*FILES[1:], extra.name)})
    (output/FILES[0]).write_text(json.dumps(out, indent=2, sort_keys=True)+"\n")
    return out


def compact(folder):
    r = json.loads((folder/FILES[0]).read_text())
    check(r["bounds"] == BOUNDS and r["evidence"] == EVIDENCE, "Decision inputs")
    placement_text = json.dumps(r["placements"], sort_keys=True, indent=2)+"\n"
    check(sha256(placement_text.encode()).hexdigest() == PLACEMENTS, "Study 90 placement results")
    check(not r["shuffle"]["persistent"] and not any(r["shuffle"]["strata"]["novel"][k]
          for k in ("ancient", "joint", "block")), "Shuffled control failure")
    check(digest(HERE/"MINI_Y_SURVEY_DESIGN.md") == r["design"], "Design mismatch")
    data = []
    for name in FILES[1:]:
        check(digest(folder/name) == r["compact"][name], name)
        with (folder/name).open() as f:
            data.append(list(csv.DictReader(f, delimiter="\t")))
    rows, pairs, splits = data
    other = folder/"mini_y_diagnostic.json"
    check(digest(other) == r["compact"][other.name], "Changed diagnostic")
    diagnostic = json.loads(other.read_text())
    check(diagnostic["cores"] == r["compact"][FILES[1]] and
          diagnostic["design"] == digest(HERE/"MINI_Y_DIAGNOSTIC.md"), "Changed diagnostic inputs")
    positions = {v["id"]: v for v in rows}
    check({d["id"] for d in diagnostic["rows"]} == set(positions) and
          len(diagnostic["rows"]) == len(rows), "Missing assay check")
    counts = Counter()
    for item in diagnostic["rows"]:
        row = positions[item["id"]]
        m = len(item["maf"])
        check(len(item["pairs"]) == m*(m-1)//2 and len(item["sequence"]) == m, "Missing position")
        graph = [{i} for i in range(m)]
        for i, j, reason, halves in item["pairs"]:
            if reason == "selected":
                check(min(halves) >= 4, "Joint support")
                merged = graph[i] | graph[j]
                for k in merged:
                    graph[k] = merged
        components = len({min(g) for g in graph})
        kind = "connected" if components == 1 else "none" if components == m else "partial"
        check(kind == item["result"], "Connectivity")
        if row["novel"] == "1":
            counts[kind] += 1
            counts["no_joint"] += all(v[2] == "map" or min(v[3]) < 4 for v in item["pairs"])
            counts["no_rare_pair"] += sum(v < .03 for v in item["maf"]) < 2
    check(dict(counts) == r["pair_diagnostic"] == diagnostic["counts"], "Original rule totals")
    check(len(splits) == r["real"]["trees"]["modern_supported"] and
          all(float(v["adjusted"]) <= .0025 for v in splits), "Modern branch count")
    check(len({x["id"] for x in rows}) == len(rows) == r["real"]["strata"]["clear"]["ancient"],
          "Ancient core count")
    check(len({p["component"] for p in pairs}) == len(pairs) == 2064, "Pair count")
    check(sum(int(p["near"]) for p in pairs) == 271, "Near-qualifying pair count")
    for group in ("near", "all"):
        selected = [p for p in pairs if group == "all" or int(p["near"])]
        check(all(sum(int(p[k]) > 0 for p in selected) == r["real"]["pairs"][group][k]
                  for k in ("tried", "nominated", *LEVELS)), "Pair decisions")
    for group in ("novel", "all"):
        selected = [p for p in rows if group == "all" or int(p["novel"])]
        result = r["real"]["approved"][group]
        check(sum(int(p["phase"]) for p in selected) == result["phase"] and
              sum(not p["phased_copies"] for p in selected) == result["unaligned"] and
              sum(int(p["exact"]) > 1 and float(p["last_mean_ce"])-float(p["first_mean_ce"]) >= 2000
                  for p in selected) == result["span2000"], "Phase and date counts")
    check(sum(int(x["novel"]) for x in rows) == r["real"]["strata"]["novel"]["ancient"],
          "New core count")
    check(all(float(x["all_adjusted"]) <= .01 and int(x["min_hits"]) >= 3 and int(x["min_sites"]) >= 2
              for x in rows), "Ineligible core")
    return r


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--evidence", type=Path)
    p.add_argument("--prior", type=Path)
    p.add_argument("--store", type=Path)
    p.add_argument("--out", type=Path)
    args = p.parse_args()
    if any(vars(args).values()):
        if not all(vars(args).values()):
            p.error("Recount requires --evidence, --store, --prior and a new --out folder")
        build(args.evidence, args.prior, args.out, args.store)
    r = compact(args.out or HERE)
    for arm in ("shuffle", "real"):
        for k in ("search", "pairs", "approved", "dense", "trees"):
            print(arm, k, r[arm][k])
