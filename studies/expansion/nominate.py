"""Select 45-panel family tracks using Discovery 0.8.4 Registry screening. No genotypes are read."""
import argparse
from collections import Counter, defaultdict
from decimal import Decimal
import json
from pathlib import Path

from genetic_network.identity import Registry

from records import checked, load_pins, require, rows, table

COLLECTION = "a836c695d7c894c16a7893174d265b37286dad636b4b9d9513a86b7bc6a9509c"
MAP = "grch37_1240k_std"
TRACKS = ("triangles", "vtriples", "vtriples_free")


def key(a, b):
    return (a, b) if a < b else (b, a)


def spans_of(rec):
    out = defaultdict(list)
    for v in rec["intervals"]:
        out[v["chrom"]].append((Decimal(v["start_cm"]), Decimal(v["end_cm"])))
    return out


def overlap_lists(a_spans, b_spans, min_len):
    return [(c, max(s1, s2), min(e1, e2)) for c in set(a_spans) & set(b_spans)
            for s1, e1 in a_spans[c] for s2, e2 in b_spans[c] if min(e1, e2) - max(s1, s2) >= min_len]


def components(edges):
    graph = defaultdict(set)
    for a, b in edges:
        graph[a].add(b)
        graph[b].add(a)
    label = {}
    for v in sorted(graph):
        if v not in label:
            todo = [v]
            label[v] = v
            while todo:
                for u in graph[todo.pop()]:
                    if u not in label:
                        label[u] = v
                        todo.append(u)
    return label


def pilot_children(pilot_plan_path, pilot_roster_path):
    """Identify the 83 pilot children purely to partition unseen connected groups."""
    pins = load_pins()
    plan_pin = pins["pilot_plan.json"]
    roster_pin = pins["target_32panel_dated/panel.tsv"]
    plan_raw = pilot_plan_path.read_bytes()
    require(len(plan_raw) == int(plan_pin["bytes"]), "Pilot plan size")
    plan = json.loads(checked(plan_raw, plan_pin["sha256"], "pilot_plan.json"))
    roster_raw = pilot_roster_path.read_bytes()
    require(len(roster_raw) == int(roster_pin["bytes"]), "Pilot roster size")
    roster = rows(checked(roster_raw, roster_pin["sha256"], "pilot panel.tsv"))
    index = {(r["genetic_id"], r["master_id"]): r for r in roster}
    matched = [c for c in plan["cases"]
               if all(index[tuple(u)]["owning_panel"] == c["cohort"] for u in c["ids"])]
    donors = {tuple(u) for c in matched for u in c["ids"][1:]}
    kids = {c["ids"][0][0] for c in matched if tuple(c["ids"][0]) not in donors}
    require(len(kids) == 83, "Expected 83 pilot children")
    return kids


def read_sources(release_dir, roster_path):
    pins = load_pins()
    reg = Registry(release_dir, collection=COLLECTION)
    panel = reg.layer.panel
    rpin = pins["merged_45panel/panel.tsv"]
    raw_roster = roster_path.read_bytes()
    require(len(raw_roster) == int(rpin["bytes"]), "merged_45panel/panel.tsv size")
    roster = rows(checked(raw_roster, rpin["sha256"], "merged_45panel/panel.tsv"))
    require(len(roster) == 14471 and all(r["role"] == "PRIMARY" for r in roster), "Roster shape")
    # Verify checksums.tsv covers relationships.tsv and regional_intervals.jsonl
    manifest = {r["file"]: r for r in rows((release_dir / "checksums.tsv").read_bytes())}

    def load_ctx(name):
        pin = manifest[name]
        data = (release_dir / name).read_bytes()
        require(len(data) == int(pin["bytes"]), name)
        return checked(data, pin["sha256"], name)

    relationships = rows(load_ctx("context/merged/relationships.tsv"))
    reg_lines = load_ctx("context/merged/regional_intervals.jsonl").decode("utf-8").splitlines()
    header = json.loads(reg_lines[0])
    require(header["release"] == reg.release and header["build"] == "GRCh37", "Regional header")
    reg_records = [json.loads(line) for line in reg_lines[1:]]
    require(len(reg_records) == len({key(r["a"], r["b"]) for r in reg_records}), "Duplicate regional pair")
    return reg, panel, roster, relationships, reg_records


def nominate(reg, panel, roster, relationships, reg_records, pilot_kids):
    """Build Track 1 (triangles), Track 2 (nested vtriples) and secondary vtriples_free."""
    profiles = [(r["genetic_id"], r["master_id"]) for r in roster]
    sel_all = reg.screen(profiles)
    screen_counts = Counter(sel_all.reasons)
    roster_idx = {r["genetic_id"]: i for i, r in enumerate(roster)}
    roster_by_gid = {r["genetic_id"]: r for r in roster}

    eligible = {
        u for u, p in panel.people.items()
        if not p["reserved"] and u not in reg.held and p["review"] == "none"
        and u in roster_by_gid and roster_by_gid[u]["master_id"] == reg.masters[u]
        and roster_by_gid[u]["role"] == "PRIMARY"
    }
    net_sizes = Counter()
    for i in sel_all.indices:
        gid = roster[i]["genetic_id"]
        for net in panel.people[gid]["source_networks"]:
            net_sizes[net] += 1

    direct, parents, children, close = defaultdict(set), defaultdict(set), defaultdict(set), set()
    for r in relationships:
        a, b = key(r["a"], r["b"])
        if r["relationship"] in ("parent_child", "full_sibling"):
            direct[a].add(b)
            direct[b].add(a)
            close.add((a, b))
        if r["relationship"] == "parent_child" and r["parent"] != "unknown":
            p = r["parent"]
            require(p in (a, b), "Parent direction")
            c = b if p == a else a
            children[p].add(c)
            parents[c].add(p)

    edges, adj, pair_spans = {}, defaultdict(set), {}
    for r in reg_records:
        if r["map_id"] != MAP:
            continue
        p = key(r["a"], r["b"])
        edges[p] = r
        adj[p[0]].add(p[1])
        adj[p[1]].add(p[0])
        pair_spans[p] = spans_of(r)

    family_comp = components(close)
    cluster_comp = components(close.union(edges))
    pilot_groups = {cluster_comp.get(u, u) for u in pilot_kids}

    def enumerate_options(require_ab):
        choices = defaultdict(list)
        for parent, kids in children.items():
            if parent not in eligible:
                continue
            p_nets = set(panel.people[parent]["source_networks"])
            valid_kids = [k for k in kids if k in eligible and (p_nets & set(panel.people[k]["source_networks"]))]
            if not valid_kids:
                continue
            nbrs = [u for u in sorted(adj[parent])
                    if u in eligible and (p_nets & set(panel.people[u]["source_networks"]))]
            p_spans = {}
            for u in nbrs:
                sp = {c: [(s, e) for s, e in ivs if e - s >= 24]
                      for c, ivs in pair_spans[key(parent, u)].items()}
                sp = {c: ivs for c, ivs in sp.items() if ivs}
                if sp:
                    p_spans[u] = sp
            cand = sorted(p_spans)
            for i in range(len(cand)):
                a = cand[i]
                a_nets = set(panel.people[a]["source_networks"])
                for j in range(i + 1, len(cand)):
                    b = cand[j]
                    shared_d = p_nets & a_nets & set(panel.people[b]["source_networks"])
                    if not shared_d:
                        continue
                    has_ab = key(a, b) in pair_spans
                    if require_ab and not has_ab:
                        continue
                    ov = overlap_lists(p_spans[a], p_spans[b], Decimal(24))
                    if not ov:
                        continue
                    is_tri = False
                    if has_ab:
                        ab_sp = pair_spans[key(a, b)]
                        ov3 = [(c, max(lo, s3), min(hi, e3)) for c, lo, hi in ov
                               for s3, e3 in ab_sp.get(c, ()) if min(hi, e3) - max(lo, s3) >= 24]
                        if ov3:
                            is_tri = True
                        if require_ab:
                            ov = ov3
                            if not ov:
                                continue
                    for child in valid_kids:
                        if child in (a, b):
                            continue
                        shared_all = sorted(shared_d & set(panel.people[child]["source_networks"]))
                        if not shared_all:
                            continue
                        cohort = max(shared_all, key=lambda net: (net_sizes[net], net))
                        if len(parents[child].intersection({parent, a, b})) != 1:
                            continue
                        other = parents[child] - {parent}
                        if any({a, b} & direct[v] for v in other | {child}):
                            continue
                        for c, lo, hi in ov:
                            choices[child].append((lo - hi, int(c), lo, parent, a, b, cohort, int(is_tri)))
        prelim = {c: min(opts) for c, opts in sorted(choices.items())}
        donors = {u for opt in prelim.values() for u in opt[3:6]}
        no_reuse = {c: opt for c, opt in prelim.items() if c not in donors}
        return choices, prelim, no_reuse

    tri_choices, tri_prelim, tri_nr = enumerate_options(True)
    v_choices, v_prelim, v_nr = enumerate_options(False)

    # Track 2 (nested): keep every Track 1 non-reused case fixed, then greedily add conflict-free V-triples.
    nested = dict(tri_nr)
    used_children = set(nested)
    used_donors = {u for opt in nested.values() for u in opt[3:6]}
    require(used_children.isdisjoint(used_donors), "Track 1 child-donor overlap")
    rem_order = sorted((v_prelim[c][0], v_prelim[c][1], v_prelim[c][2], c)
                       for c in v_prelim if c not in nested)
    for _, _, _, child in rem_order:
        if child in used_donors:
            continue
        clean_opts = [opt for opt in sorted(v_choices[child]) if not (set(opt[3:6]) & used_children)]
        if not clean_opts:
            continue
        best = clean_opts[0]
        nested[child] = best
        used_children.add(child)
        used_donors.update(best[3:6])
    require(used_children.isdisjoint(used_donors), "Track 2 child-donor overlap")
    require(all(nested[c] == tri_nr[c] for c in tri_nr), "Track 1 not nested inside Track 2")

    # Exclude every connected component touched by ANY preliminary choice (across V-triples, which is a superset of triangles)
    # from all reference pools, then verify with Registry.screen for each track.
    def screen_track(track_name, prelim_map, selected_map):
        remove_grps = {cluster_comp.get(c, c) for c in prelim_map}
        excluded = {panel.people[u]["master_id"] for u, g in cluster_comp.items() if g in remove_grps}
        for c, opt in prelim_map.items():
            for u in (c, opt[3], opt[4], opt[5]):
                excluded.add(panel.people[u]["master_id"])
        roles = sorted({(u, reg.masters[u]) for c, opt in selected_map.items()
                        for u in (c, opt[3], opt[4], opt[5])})
        sel = reg.screen(profiles, roles=roles, excluded=excluded)
        pools = defaultdict(list)
        for i in sel.indices:
            gid = roster[i]["genetic_id"]
            for net in panel.people[gid]["source_networks"]:
                pools[net].append(i)
        # Re-index anonymous family and group labels deterministically within this track
        fam_labels = sorted({family_comp.get(c, c) for c in selected_map})
        grp_labels = sorted({cluster_comp.get(c, c) for c in selected_map})
        cases = []
        for idx_c, (child, opt) in enumerate(sorted(selected_map.items())):
            neg_w, chrom, start, parent, a, b, cohort, is_tri = opt
            ids = [[u, reg.masters[u]] for u in (child, parent, a, b)]
            order = [roster_idx[u] for u in (child, parent, a, b)]
            require(len(set(order)) == 4, "Repeated role")
            grp = cluster_comp.get(child, child)
            cases.append(dict(
                case=idx_c,
                ids=ids,
                order=order,
                cohort=cohort,
                chrom=int(chrom),
                midpoint=str(start - neg_w / 2),
                width=str(-neg_w),
                family=fam_labels.index(family_comp.get(child, child)),
                group=grp_labels.index(grp),
                is_triangle=int(is_tri),
                in_pilot83=int(child in pilot_kids),
                unseen=int(grp not in pilot_groups),
            ))
        needed_cohorts = sorted({c["cohort"] for c in cases})
        track_pools = {coh: pools[coh] for coh in needed_cohorts}
        role_rows = {i for c in cases for i in c["order"]}
        for coh, ref_rows in track_pools.items():
            require(role_rows.isdisjoint(ref_rows) and len(ref_rows) >= 10, f"Pool violation in {coh}")
        roster_row = dict(
            track=track_name,
            preliminary=len(prelim_map),
            reused=len(prelim_map) - len(cases),
            children=len(cases),
            triangles=sum(c["is_triangle"] for c in cases),
            v_only=sum(not c["is_triangle"] for c in cases),
            parents=len({c["order"][1] for c in cases}),
            families=len(fam_labels),
            groups=len(grp_labels),
            outside=sum(c["cohort"] != "carpathian_migration" for c in cases),
            unseen_children=sum(c["unseen"] for c in cases),
            unseen_groups=len({c["group"] for c in cases if c["unseen"]}),
            cohorts=len(needed_cohorts),
            excluded_masters=len(excluded),
        )
        return dict(cases=cases, pools=track_pools, excluded=sorted(excluded)), roster_row

    t1, r1 = screen_track("triangles", tri_prelim, tri_nr)
    t2, r2 = screen_track("vtriples", v_prelim, nested)
    t3, r3 = screen_track("vtriples_free", v_prelim, v_nr)

    plan = dict(
        collection=COLLECTION,
        release=reg.release,
        roster_sha256=load_pins()["merged_45panel/panel.tsv"]["sha256"],
        screen_summary=dict(kept=screen_counts["keep"], held=screen_counts["held"],
                            dropped=screen_counts["dropped"]),
        tracks=dict(triangles=t1, vtriples=t2, vtriples_free=t3),
    )
    return plan, [r1, r2, r3]


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("release", type=Path, help="Pinned genetic-networks release folder (a836c695)")
    cli.add_argument("roster", type=Path, help="merged_45panel/panel.tsv")
    cli.add_argument("pilot_plan", type=Path, help="Frozen pilot plan.json (for unseen-group partition)")
    cli.add_argument("pilot_roster", type=Path, help="Study 63 target_32panel_dated/panel.tsv")
    cli.add_argument("out", type=Path, help="New output folder for plan.json and roster.tsv")
    args = cli.parse_args()
    pilot_kids = pilot_children(args.pilot_plan, args.pilot_roster)
    sources = read_sources(args.release, args.roster)
    plan, roster_rows = nominate(*sources, pilot_kids)
    args.out.mkdir(parents=True, exist_ok=False)
    (args.out / "plan.json").write_text(json.dumps(plan, sort_keys=True) + "\n", encoding="utf-8")
    (args.out / "roster.tsv").write_bytes(table(roster_rows))
    print(f"Wrote {args.out / 'plan.json'} and {args.out / 'roster.tsv'}")


if __name__ == "__main__":
    main()
