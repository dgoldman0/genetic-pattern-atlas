"""Prepare family inputs from the registry's identity decisions. No marker calls are read."""
import argparse
from collections import defaultdict
from dataclasses import dataclass
from hashlib import sha256
import json
from pathlib import Path

import nominate
import panel
from records import ROOT, checked, require, rows, table


@dataclass(frozen=True)
class Registry:
    masters: dict
    held: frozenset
    dropped: frozenset

    def independent(self, observations):
        """Count each eligible person once across publication, assay and path records."""
        people = set()
        for genetic, master in observations:
            if genetic in self.dropped:
                continue
            require(master and self.masters.get(genetic) == master, "Unresolved registry identity")
            if genetic not in self.held:
                people.add(master)
        return people

    def screen(self, plan, roster):
        """Keep exclusions global, even when a held partner belongs to another cohort."""
        for case in plan["cases"]:
            require(len(case["ids"]) == 4 and len(self.independent(case["ids"])) == 4,
                    "Family includes a held, dropped or repeated person")
        excluded = set(plan["excluded"])
        excluded.update(self.masters[u] for u in self.held)
        for r in roster:
            pair = r["genetic_id"], r["master_id"]
            if not self.independent([pair]):
                excluded.add(pair[1])
        return dict(plan, excluded=sorted(excluded))


def read_registry(folder):
    manifest = rows(checked((folder / "checksums.tsv").read_bytes(), nominate.RELEASE, "release"))
    pins = {r["file"]: r for r in manifest}

    def source(name):
        raw = (folder / name).read_bytes()
        require(len(raw) == int(pins[name]["bytes"]), name)
        return checked(raw, pins[name]["sha256"], name)

    people, neighbors = {}, defaultdict(set)
    for r in map(json.loads, checked(source("merged.jsonl"), nominate.GRAPH, "graph").splitlines()):
        if r["kind"] == "person":
            require(r["id"] not in people, "Repeated registry identifier")
            people[r["id"]] = r
        if r["kind"] == "link":
            a, b = r["a"], r["b"]
            neighbors[a].add(b)
            neighbors[b].add(a)
    masters = {u: r["master_id"] for u, r in people.items()}
    require(all(masters.values()) and len(set(masters.values())) == len(people), "Ambiguous registry")

    # A cross-panel listing already has one canonical row. Verify its source binding.
    shared = {u for u, r in people.items() if len(r["source_networks"]) > 1}
    for r in rows(source("identities.tsv")):
        u = r["id"]
        require(u in shared and masters[u] == r["master_id"] and people[u]["assay"] == r["assay"]
                and people[u]["source_networks"] == r["networks"].split(","), "Identity crosswalk")
        shared.remove(u)
    require(not shared, "Missing cross-panel reconciliation")

    # Cluster numbers are local to the source panel. Never substitute a dropped assay's calls.
    dropped, representatives = set(), set()
    for name in sorted(pins):
        if not name.startswith("context/") or not name.endswith("/duplicate_clusters.tsv"):
            continue
        owner = name.split("/")[1]
        for r in rows(source(name)):
            rep = r["representative"]
            members = set(r["dropped"].split(","))
            require(rep in people and owner in people[rep]["source_networks"]
                    and rep not in representatives, "Invalid representative")
            require("" not in members and len(members)+1 == int(r["size"])
                    and not members.intersection(people) and not members.intersection(dropped),
                    "Unresolved duplicate cluster")
            representatives.add(rep)
            dropped.update(members)

    # A hold is a restriction on use, never an assertion that the two people are identical.
    arms = map(json.loads, source("context/merged/pedigrees.jsonl").splitlines())
    holds = set()
    for r in arms:
        if r.get("evidence") == "hold":
            a, b = nominate.key(r)
            require(r["kind"] == "arm" and r["release"] == nominate.GRAPH
                    and a in people and b in people and a != b, "Hold binding")
            holds.add((a, b))
    header, *pairs = map(json.loads, source("context/merged/validation.jsonl").splitlines())
    reviewed = {nominate.key(r) for r in pairs if r["kind"] == "pair" and r["status"] == "held"}
    require(header["release"] == nominate.GRAPH and reviewed == holds, "Inconsistent holds")
    held = frozenset(u for pair in holds for u in pair)
    registry = Registry(masters, held, frozenset(dropped))
    common = [neighbors[a] & neighbors[b] for a, b in holds]
    counts = dict(cross_panel=sum(len(r["source_networks"]) > 1 for r in people.values()),
                  representatives=len(representatives), dropped=len(dropped),
                  held_pairs=len(holds), held_profiles=len(held),
                  pairs_with_common_neighbors=sum(bool(x) for x in common),
                  common_neighbor_occurrences=sum(map(len, common)))
    return registry, holds, counts


def prepare(release, plan_file, roster_file):
    """Return a screened plan for panel.bind and a compact audit of the original inputs."""
    registry, holds, counts = read_registry(release)
    plan = json.loads(checked(plan_file.read_bytes(), panel.PLAN, "pilot plan"))
    require(plan["release"] == nominate.RELEASE, "Nomination release")
    inputs = rows(checked((ROOT.parent / "calibration/inputs.tsv").read_bytes(), panel.INPUTS, "inputs"))
    pin, = [r for r in inputs if r["file"] == "target_32panel_dated/panel.tsv"]
    raw = roster_file.read_bytes()
    require(len(raw) == int(pin["bytes"]), "Roster size")
    roster = rows(checked(raw, pin["sha256"], "roster"))

    screened = registry.screen(plan, roster)
    screened["identity"] = dict(policy="family-independence-v1", original_plan=panel.PLAN,
                                roster=pin["sha256"], release=nominate.RELEASE)
    original, old_pools, _ = panel.bind(plan, roster)
    cases, pools, _ = panel.bind(screened, roster)
    require(cases == original, "Family choices changed")
    roles = {i for c in cases for i in c["order"]}
    cohorts = sorted({c["cohort"] for c in cases})
    counts.update(children=len(cases), family_profiles=len(roles),
                  held_family_profiles=len(registry.held & {roster[i]["genetic_id"] for i in roles}),
                  original_held_profiles=0, original_pairs_in_same_pool=0)
    for cohort in cohorts:
        before, after = set(old_pools[cohort]), set(pools[cohort])
        old_ids = {roster[i]["genetic_id"] for i in before}
        counts["original_held_profiles"] += len(old_ids & registry.held)
        counts["original_pairs_in_same_pool"] += sum(a in old_ids and b in old_ids for a, b in holds)
        ids = [(roster[i]["genetic_id"], roster[i]["master_id"]) for i in after]
        require(after <= before and not after & roles and len(registry.independent(ids)) == len(after),
                "Reference admission")
        counts[cohort + "_original"] = len(before)
        counts[cohort + "_screened"] = len(after)
    payload = (json.dumps(screened, sort_keys=True) + "\n").encode()
    counts["screened_plan_sha256"] = sha256(payload).hexdigest()
    return payload, table([counts])


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("release", type=Path)
    cli.add_argument("plan", type=Path)
    cli.add_argument("roster", type=Path)
    cli.add_argument("--out", type=Path, help="New working file for the screened family plan")
    args = cli.parse_args()
    payload, audit = prepare(args.release, args.plan, args.roster)
    require(audit == (ROOT / "evidence/independence.tsv").read_bytes(), "Identity audit mismatch")
    if args.out:
        with args.out.open("xb") as stream:
            stream.write(payload)
    print("Verified family roles and screened frequency references. No predictions were scored.")


if __name__ == "__main__":
    main()
