"""Build the deterministic 45-panel multi-contributor carrier-search plan from metadata only.

Zero genotypes are read. Every external input digest is verified against inputs.tsv.
"""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
from pathlib import Path

from genetic_network.identity import Registry
from records import ROOT, checked, file_info, load_pins, require, table

WINDOW_CM = 16.0
GRID_CM = 4.0
MIN_CONTRIBS = 3
BINDING_FILES = (
    "DESIGN.md",
    "inputs.tsv",
    "records.py",
    "model.py",
    "nominate.py",
    "score.py",
    "summarize.py",
    "audit.py",
    "test_carriers.py",
)


def pair_key(a, b):
    return (a, b) if a < b else (b, a)


def bron_kerbosch(R, P, X, adj, out, min_size=4):
    if not P and not X:
        if len(R) >= min_size:
            out.append(frozenset(R))
        return
    pivot = max(P | X, key=lambda v: (len(P & adj[v]), v))
    for v in sorted(P - adj[pivot]):
        bron_kerbosch(R | {v}, P & adj[v], X & adj[v], adj, out, min_size)
        P.remove(v)
        X.add(v)


def read_sources(release_dir, roster_path):
    pins = load_pins()
    rel_pin = next(v for k, v in pins.items() if k.endswith("/checksums.tsv"))
    require(release_dir.name == rel_pin["sha256"], f"Expected release {rel_pin['sha256']}")
    reg = Registry(release_dir, collection=release_dir.name)
    panel = reg.layer.panel

    roster_pin = pins["merged_45panel/panel.tsv"]
    raw_roster = roster_path.read_bytes()
    require(len(raw_roster) == int(roster_pin["bytes"]), "panel.tsv byte size mismatch")
    checked(raw_roster, roster_pin["sha256"], "merged_45panel/panel.tsv")
    roster = list(csv.DictReader(raw_roster.decode("utf-8").splitlines(), delimiter="\t"))

    with (release_dir / "context/merged/relationships.tsv").open(encoding="utf-8", newline="") as f:
        relationships = list(csv.DictReader(f, delimiter="\t"))
    reg_lines = (release_dir / "context/merged/regional_intervals.jsonl").read_text(encoding="utf-8").splitlines()
    reg_recs = [json.loads(line) for line in reg_lines[1:]]
    return reg, panel, roster, relationships, reg_recs


def _parse_int(val):
    try:
        return int(float(val))
    except (TypeError, ValueError):
        return 0


def nominate(reg, panel, roster, relationships, reg_recs):
    roster_by_gid = {r["genetic_id"]: (idx, r) for idx, r in enumerate(roster)}

    eligible = sorted(
        u for u, p in panel.people.items()
        if not p["reserved"]
        and u not in reg.held
        and p["review"] == "none"
        and u in roster_by_gid
        and roster_by_gid[u][1]["master_id"] == reg.masters[u]
        and roster_by_gid[u][1]["role"] == "PRIMARY"
    )
    eligible_set = set(eligible)

    direct = defaultdict(set)
    parents = defaultdict(set)
    children = defaultdict(set)
    close_edges = set()
    for r in relationships:
        a, b = pair_key(r["a"], r["b"])
        if a not in eligible_set or b not in eligible_set:
            continue
        if r["relationship"] in ("parent_child", "full_sibling"):
            direct[a].add(b)
            direct[b].add(a)
            close_edges.add((a, b))
        if r["relationship"] == "parent_child" and r["parent"] != "unknown":
            p = r["parent"]
            c = b if p == a else a
            children[p].add(c)
            parents[c].add(p)

    reg_edges = set()
    by_chrom = defaultdict(list)
    for r in reg_recs:
        if r["map_id"] != "grch37_1240k_std":
            continue
        a, b = pair_key(r["a"], r["b"])
        if a not in eligible_set or b not in eligible_set:
            continue
        reg_edges.add((a, b))
        for iv in r["intervals"]:
            by_chrom[int(iv["chrom"])].append((float(iv["start_cm"]), float(iv["end_cm"]), a, b))

    # Global connected components across close-family + standard-map regional edges
    g_all = defaultdict(set)
    for a, b in close_edges | reg_edges:
        g_all[a].add(b)
        g_all[b].add(a)
    comp = {}
    for v in eligible:
        if v not in comp:
            todo = [v]
            comp[v] = v
            while todo:
                for u in sorted(g_all[todo.pop()]):
                    if u not in comp:
                        comp[u] = v
                        todo.append(u)

    coh_counts = Counter(net for u in eligible for net in panel.people[u]["source_networks"])

    nk_best = {}
    pw_best = {}
    for chrom in range(1, 23):
        ivs = by_chrom[chrom]
        if not ivs:
            continue
        max_cm = max(e for _, e, _, _ in ivs)
        pos = 0.0
        while pos + WINDOW_CM <= max_cm + 0.1:
            g = defaultdict(set)
            for s, e, a, b in ivs:
                if s <= pos + 1e-6 and e >= pos + WINDOW_CM - 1e-6:
                    g[a].add(b)
                    g[b].add(a)
            # Testbed B: non-immediate-kin held-out clique carriers
            nodes = [u for u, nb in g.items() if len(nb) >= MIN_CONTRIBS]
            if len(nodes) >= MIN_CONTRIBS + 1:
                node_set = set(nodes)
                sub = {u: g[u] & node_set for u in nodes}
                clqs = []
                bron_kerbosch(set(), set(nodes), set(), sub, clqs, min_size=MIN_CONTRIBS + 1)
                for clq in clqs:
                    for t in sorted(clq):
                        core = sorted(u for u in clq if u != t and u not in direct[t])
                        if len(core) < MIN_CONTRIBS:
                            continue
                        cohs = set.intersection(*(set(panel.people[u]["source_networks"]) for u in (*core, t)))
                        if not cohs:
                            continue
                        coh = max(cohs, key=lambda n: (coh_counts[n], n))
                        score = (len(core), coh_counts[coh], -chrom, -round(pos, 4), tuple(core))
                        if t not in nk_best or score > nk_best[t][0]:
                            nk_best[t] = (score, tuple(core), coh, chrom, round(pos, 4))

            # Testbed A: parent-withheld child carrier search (unbiased over child's own edges)
            for p, nb in sorted(g.items()):
                if p not in children or len(nb) < MIN_CONTRIBS:
                    continue
                p_nets = set(panel.people[p]["source_networks"])
                for ch in sorted(children[p]):
                    if ch not in eligible_set:
                        continue
                    other_p = parents[ch] - {p}
                    sh = p_nets & set(panel.people[ch]["source_networks"])
                    for coh in sorted(sh):
                        c_in = sorted(
                            u for u in nb
                            if u != ch
                            and u not in parents[ch]
                            and not any(u in direct[v] for v in other_p | {ch})
                            and coh in panel.people[u]["source_networks"]
                        )
                        if len(c_in) < MIN_CONTRIBS:
                            continue
                        e_ch = sum(1 for u in c_in if ch in g[u])
                        e_in = sum(
                            1 for i in range(len(c_in)) for j in range(i + 1, len(c_in))
                            if c_in[j] in g[c_in[i]]
                        )
                        max_e = len(c_in) * (len(c_in) - 1) // 2
                        density = round(e_in / max_e, 6)
                        score = (len(c_in), density, coh_counts[coh], -chrom, -round(pos, 4), p, tuple(c_in))
                        if ch not in pw_best or score > pw_best[ch][0]:
                            pw_best[ch] = (score, p, tuple(c_in), coh, chrom, round(pos, 4), e_ch, density)
            pos += GRID_CM

    clique_cases = []
    for idx, t in enumerate(sorted(nk_best)):
        _, core, coh, chrom, pos = nk_best[t]
        clique_cases.append(dict(
            case=idx,
            target=t,
            target_row=roster_by_gid[t][0],
            target_site=roster_by_gid[t][1]["site"],
            cohort=coh,
            component=comp[t],
            chrom=chrom,
            start_cm=pos,
            end_cm=round(pos + WINDOW_CM, 4),
            contributors=list(core),
            contributor_rows=[roster_by_gid[u][0] for u in core],
            prior_edges=len(core),
            contrib_density=1.0,
            withheld_parent="",
        ))

    parent_cases = []
    for idx, ch in enumerate(sorted(pw_best)):
        _, p, c_in, coh, chrom, pos, e_ch, density = pw_best[ch]
        parent_cases.append(dict(
            case=idx,
            target=ch,
            target_row=roster_by_gid[ch][0],
            target_site=roster_by_gid[ch][1]["site"],
            cohort=coh,
            component=comp[ch],
            chrom=chrom,
            start_cm=pos,
            end_cm=round(pos + WINDOW_CM, 4),
            contributors=list(c_in),
            contributor_rows=[roster_by_gid[u][0] for u in c_in],
            prior_edges=e_ch,
            contrib_density=density,
            withheld_parent=p,
        ))

    touched_comps = {c["component"] for c in clique_cases} | {c["component"] for c in parent_cases}
    cohorts_used = sorted({c["cohort"] for c in clique_cases} | {c["cohort"] for c in parent_cases})

    pools = {}
    pool_rows = []
    for coh in cohorts_used:
        outside = [u for u in eligible if coh in panel.people[u]["source_networks"] and comp[u] not in touched_comps]
        isolated = [u for u in outside if not g_all[u]]
        require(len(isolated) >= 3, f"Fewer than 3 isolated outside profiles in {coh}")
        iso_ranked = sorted(
            isolated,
            key=lambda u: (
                0 if _parse_int(roster_by_gid[u][1]["snps_1240k"]) >= 300_000 else 1,
                -_parse_int(roster_by_gid[u][1]["snps_1240k"]) if _parse_int(roster_by_gid[u][1]["snps_1240k"]) < 300_000 else 0,
                u,
            ),
        )
        reserve = iso_ranked[:3]  # [u_splice, u_half_contrib, u_out]
        reserve_set = set(reserve)

        # Group remaining outside profiles by connected component and stratify by dominant site
        by_comp = defaultdict(list)
        for u in outside:
            if u not in reserve_set:
                by_comp[comp[u]].append(u)

        comp_items = []
        for cid, members in by_comp.items():
            sites = Counter(roster_by_gid[u][1]["site"] for u in members if roster_by_gid[u][1]["site"])
            dom_site = sorted(sites.items(), key=lambda kv: (-kv[1], kv[0]))[0][0] if sites else ""
            comp_items.append((dom_site, -len(members), cid, sorted(members)))
        comp_items.sort()

        ref_ids, search_ids = [], []
        for i, (_, _, _, members) in enumerate(comp_items):
            if i % 2 == 0:
                ref_ids.extend(members)
            else:
                search_ids.extend(members)
        ref_ids.sort()
        search_ids.sort()

        require(len(ref_ids) >= 40 and len(search_ids) >= 40, f"Pool too small in {coh}")
        require(not (set(ref_ids) & set(search_ids)), f"Overlap in {coh}")
        require(not ({comp[u] for u in ref_ids} & {comp[u] for u in search_ids}), f"Component leak in {coh}")

        pools[coh] = dict(
            reserve_ids=reserve,
            reserve_rows=[roster_by_gid[u][0] for u in reserve],
            ref_ids=ref_ids,
            ref_rows=[roster_by_gid[u][0] for u in ref_ids],
            search_ids=search_ids,
            search_rows=[roster_by_gid[u][0] for u in search_ids],
            search_sites=[roster_by_gid[u][1]["site"] for u in search_ids],
        )
        pool_rows.append(dict(
            cohort=coh,
            outside_total=len(outside),
            reserve_n=len(reserve),
            ref_n=len(ref_ids),
            search_n=len(search_ids),
            clique_cases=sum(1 for c in clique_cases if c["cohort"] == coh),
            parent_cases=sum(1 for c in parent_cases if c["cohort"] == coh),
            parent_unlinked=sum(1 for c in parent_cases if c["cohort"] == coh and c["prior_edges"] == 0),
        ))

    roster_rows = []
    for name, cases in (("clique_carriers", clique_cases), ("parent_withheld", parent_cases)):
        same_site_n = sum(
            1 for c in cases
            if c["target_site"] and c["target_site"] in set(pools[c["cohort"]]["search_sites"])
        )
        roster_rows.append(dict(
            track=name,
            targets=len(cases),
            components=len({c["component"] for c in cases}),
            cohorts=len({c["cohort"] for c in cases}),
            outside_carpathian=sum(1 for c in cases if c["cohort"] != "carpathian_migration"),
            unlinked=sum(1 for c in cases if c["prior_edges"] == 0),
            unlinked_outside=sum(1 for c in cases if c["prior_edges"] == 0 and c["cohort"] != "carpathian_migration"),
            same_site_eligible=same_site_n,
            distinct_loci=len({(c["chrom"], c["start_cm"]) for c in cases}),
        ))

    plan = dict(
        window_cm=WINDOW_CM,
        grid_cm=GRID_CM,
        min_contribs=MIN_CONTRIBS,
        eligible_total=len(eligible),
        tracks=dict(clique_carriers=clique_cases, parent_withheld=parent_cases),
        pools=pools,
    )
    return plan, roster_rows, pool_rows


def write_plan(release_dir, roster_path, out_plan):
    sources = read_sources(release_dir, roster_path)
    plan, roster_rows, pool_rows = nominate(*sources)
    raw = (json.dumps(plan, sort_keys=True) + "\n").encode("utf-8")
    out_plan.parent.mkdir(parents=True, exist_ok=True)
    out_plan.write_bytes(raw)

    ev_dir = ROOT / "evidence"
    ev_dir.mkdir(parents=True, exist_ok=True)
    (ev_dir / "roster.tsv").write_bytes(table(roster_rows))
    (ev_dir / "pools.tsv").write_bytes(table(pool_rows))

    binding = [dict(file="plan.json", bytes=len(raw), sha256=hashlib.sha256(raw).hexdigest())]
    for name in BINDING_FILES:
        binding.append(file_info(ROOT / name))
    (ev_dir / "binding.tsv").write_bytes(table(binding))
    return plan, roster_rows, pool_rows


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--release", type=Path, required=True)
    cli.add_argument("--roster", type=Path, required=True)
    cli.add_argument("--out", type=Path, required=True)
    args = cli.parse_args()
    _, roster_rows, pool_rows = write_plan(args.release, args.roster, args.out)
    for row in roster_rows:
        print(row)
    print(f"Cohorts provisioned: {len(pool_rows)}")


if __name__ == "__main__":
    main()
