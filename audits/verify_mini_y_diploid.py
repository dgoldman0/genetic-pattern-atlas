"""Recount the diploid supplement with the standard library, without genotypes."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import gzip
from hashlib import sha256
import json
from pathlib import Path

from pattern_atlas.diploid import (
    ARCHIVE, DIRECT, EVIDENCE, SURVEY, DiploidEvidence, checked, distinct, individuals,
)

HERE = Path(__file__).parent
SUMMARY = "mini_y_diploid.json"
CORES = "mini_y_diploid_cores.tsv"
TAGS = "mini_y_diploid_branches.tsv"
PAIRS = "mini_y_diploid_pairs.tsv"
DESIGN = "3536aab0da665c9358565f04519fc1ce001b8c386c48b29f4cd2003220abfd1e"
REPORT = "25901b931ad1f8e08bee9a1a965154ea369dacec595abb8d477eecb5b2a3b121"
SUMMARY_PIN = "2c5688de52adb3c7af3371d4a11306c453f289e36ebb0c625ce8d251a74c8492"
ARMS = ("real", "shuffle")
CLASSES = ("flagged", "clear", "admitted", "novel_admitted", "phase", "target", "joint",
           "main", "extensions", "regional_grid", "requalified_grid")
MASK = DIRECT | ARCHIVE
# Zero-based positions of I3949 and I6714 in the pinned direct-call order.
SONS = (30, 59)


def check(ok, message):
    if not ok:
        raise ValueError(message)


def read_table(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_table(path, rows):
    with path.open("x") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def count_cores(k, ev, item):
    complete, compatible, forced = item["bounds"]
    called, exact = item["old"]
    ic, ih = item["inferred"]
    check(not (forced & ~compatible or compatible & ~complete or complete & ~MASK
               or ih & ~ic or exact & ~called), "Core mask")
    keep = ev.reps
    imputed = individuals(ih)
    old = exact & ev.prior
    values = dict(complete=complete, possible=compatible, forced=forced, ambiguous=compatible ^ forced,
                  dg=forced & DIRECT, reads=forced & ARCHIVE, outside=forced & ev.ext,
                  outside_possible=compatible & ev.ext, early=forced & ev.early, late=forced & ev.late,
                  old_exact=old, old_excluded=old & complete & ~compatible, old_certain=old & forced,
                  old_ambiguous=old & (compatible ^ forced), old_missing=old & ~complete,
                  additional=forced & ev.prior & ~old, inferred=imputed,
                  inferred_excluded=imputed & complete & ~compatible)
    k["definitions"] += 1
    k["all_people_forced"] += bool(forced)
    k["all_people_compatible"] += bool(compatible)
    for name, bits in values.items():
        n = (bits & keep).bit_count()
        k[name] += int(n > 0)
        k[name+"_observations"] += n
    k["two_periods"] += int(bool(forced & ev.early and forced & ev.late))
    k["two_periods_possible"] += int(bool(compatible & ev.early and compatible & ev.late))
    k["repeated"] += int((forced & keep).bit_count() >= 2)


def correct(rows, arm, level, ev):
    ordered = sorted(rows, key=lambda x: x[arm]["independent"]["p"])
    adj = 0.
    for i, r in enumerate(ordered):
        s = r[arm]
        d = s["independent"]
        adj = max(adj, min(1., d["p"]*(len(ordered)-i)))
        s["adjusted"] = adj
        a, b = [s["certain"][j] & ev.ext & s["resolved"] for j in (0, 3)]
        check(a.bit_count() == d["neither"] and b.bit_count() == d["both"], "Oriented split")
        s["qualified"] = bool(adj <= level and min(d["both"], d["neither"]) >= 2
                              and r["eligible"] and a & ev.early and b & ev.early
                              and a & ev.late and b & ev.late)


def corrected_old(tests):
    records = [r["corrected"] for r in tests]
    flipped = [r for r in tests if r["flipped"]]
    return dict(reversed=len(flipped), pairs=len({(r["left"], r["right"]) for r in flipped}),
                paired=sum(r["corrected"]["n"] for r in flipped),
                changed_counts=sum(r["original"] != r["corrected"] for r in tests),
                old_agree=sum(r["original"]["both"]+r["original"]["neither"] for r in flipped),
                now_agree=sum(r["corrected"]["both"]+r["corrected"]["neither"] for r in flipped),
                both_periods=sum(all(t["early"]+t["late"]) for t in records),
                both_states=sum(min(t["both"], t["neither"]) >= 2 for t in records),
                nominal=sum(t["p"] <= .05 for t in records), best_tail=min(t["p"] for t in records),
                best_floor=min(t["floor"] for t in records))


def branch_counts(ev, tests, arm):
    k = Counter()
    rows = [r[arm] for r in tests]
    pairs, observed = set(), set()
    for r, s in zip(tests, rows, strict=True):
        tag = (r["left"], r["right"], r["same"])
        pairs.add(tag)
        certain = [x & ev.reps for x in s["certain"]]
        possible = [x & ev.reps for x in s["possible"]]
        check(all(not a & ~b for a, b in zip(certain, possible)), "Split phase bound")
        check((possible[0] | possible[1] | possible[2] | possible[3]) == s["paired"] & ev.reps,
              "Split possible mask")
        resolved = s["resolved"] & ev.reps
        check(resolved.bit_count() == s["descriptive"]["n"], "Resolved observations")
        a, b = certain[0], certain[3]
        left, right = possible[0], possible[3]
        if a or b:
            observed.add(tag)
        k["comparisons"] += 1
        k["eligible"] += int(r["eligible"])
        k["measured"] += bool(s["complete"] & ev.reps)
        k["measured_observations"] += (s["complete"] & ev.reps).bit_count()
        k["compatible"] += bool(s["paired"] & ev.reps)
        k["compatible_observations"] += (s["paired"] & ev.reps).bit_count()
        k["resolved"] += bool(resolved)
        k["resolved_observations"] += resolved.bit_count()
        k["certain_concordant"] += bool(a | b)
        k["certain_conflict"] += bool(certain[1] | certain[2])
        k["certain_either"] += bool(a | b | certain[1] | certain[2])
        k["both_certain"] += distinct(a, b)
        k["both_possible"] += distinct(left, right)
        k["both_eras_possible"] += all(distinct(left & e, right & e) for e in (ev.early, ev.late))
        k["both_eras_certain"] += all(distinct(a & e, b & e) for e in (ev.early, ev.late))
        k["inferred_both"] += distinct(individuals(s["inferred"][0]), individuals(s["inferred"][3]))
        k["inferred_conflict"] += bool(s["inferred"][1] | s["inferred"][2])
        if arm == "real":
            k["transmitted"] += any(s["transmitted"])
            k["direct_or_family"] += bool(a | b or s["transmitted"][0] or s["transmitted"][3])
        k["qualified"] += s["qualified"]
    return dict(k, pairs=len(pairs), observed_pairs=len(observed),
                max_compatible=max((s["paired"] & ev.reps).bit_count() for s in rows),
                max_resolved=max(s["descriptive"]["n"] for s in rows),
                max_external=max(s["independent"]["n"] for s in rows),
                min_external_floor=min(s["independent"]["floor"] for s in rows),
                min_external_optimistic=min(s["independent"]["optimistic"] for s in rows),
                min_adjusted=min(s["adjusted"] for s in rows),
                min_pooled_optimistic=min(s["descriptive"]["optimistic"] for s in rows))


def tagged(ev, row):
    record = ev.split(row)
    ref = dict(id=row["id"], chrom=row["chrom"], left_bp=row["bp"][0], right_bp=row["bp"][1],
               route=row["route"], primary=row["primary"], admitted=int(row["admitted"]),
               joint=int(row["joint"]), same=row["same"])
    for label in ("old_recorded", "old_corrected", "independent", "all_representatives"):
        t = record.pop(label)
        for k in ("both", "neither", "left_only", "right_only", "floor"):
            ref[label+"_"+k] = t[k]
    for name, value in record.items():
        ref[name] = ",".join(map(str, value)) if isinstance(value, list) else value
    ref["adjusted"] = row["real"]["adjusted"]
    ref["passes"] = int(row["real"]["qualified"])
    return ref


def recount(folder, original, output):
    checked(HERE/"MINI_Y_DIPLOID_DESIGN.md", DESIGN)
    report = json.loads(checked(HERE/"mini_y_survey.json", REPORT))
    ev = DiploidEvidence(folder, SURVEY)
    m = ev.meta
    check(m["design"] == DESIGN and m["report"] == REPORT, "Survey pins")
    manifest = json.loads(checked(original/"manifest.json", SURVEY))
    for name, pin in report["compact"].items():
        checked(HERE/name, pin)
    old_primary = read_table(HERE/"mini_y_branches.tsv")
    main = {r["id"] for r in old_primary}
    near = {r["component"] for r in read_table(HERE/"mini_y_pairs.tsv") if r["near"] == "1"}
    regional, requalified = set(m["regional"].values()), set(m["requalified"].values())
    seen = set()
    cohorts = {key: {arm: Counter() for arm in ARMS} for key in CLASSES}
    tests, observations, controls = [], [], []
    qc = Counter()
    proposals = {p: defaultdict(list) for p in near}
    for chrom in range(1, 23):
        doc = ev.chromosome(chrom)
        qc.update(doc["qc"])
        controls.extend(doc["controls"])
        def original_file(kind):
            name = f"{kind}-real-{chrom}.json.gz"
            return json.loads(gzip.decompress(checked(original/name, manifest["files"][name])))
        prior = original_file("cores")
        trees = [(x["id"], t) for x in original_file("trees") for t in x["tests"]]
        by_key = {}
        for r, item in zip(prior["rows"], doc["cores"], strict=True):
            key = r["id"]
            check(item["id"] == key and key not in seen and r["chrom"] == chrom, "Grid join")
            seen.add(key)
            by_key[key] = r
            parents = set(r["parents"])
            groups = ["flagged"] if r["flag"] else ["clear"]
            if not r["flag"]:
                groups.extend(k for k in ("joint", "target", "phase") if r[k])
                if r["ancient"]:
                    groups.append("admitted")
                    if r["novel"]:
                        groups.append("novel_admitted")
                if key in main:
                    groups.append("main")
                if "archived" in r["routes"]:
                    if parents & regional:
                        groups.append("regional_grid")
                    if parents & requalified:
                        groups.append("requalified_grid")
                if "extended" in r["routes"] and parents & near:
                    groups.append("extensions")
                    for p in parents & near:
                        proposals[p]["screened"].append(key)
                        for q, label in ((1, "compatible"), (2, "forced")):
                            if item["real"]["bounds"][q] & ev.reps:
                                proposals[p][label].append(key)
                                if r["phase"]:
                                    proposals[p][label+"_phase"].append(key)
                if r["ancient"] or key in main:
                    observations.append(dict(chrom=chrom, admitted=int(r["ancient"]),
                                             modern_branch=int(key in main), **ev.core(item)))
            elif "extended" in r["routes"]:
                for p in parents & near:
                    proposals[p]["flagged"].append(key)
            for group in groups:
                for arm in ARMS:
                    count_cores(cohorts[group][arm], ev, item[arm])
                real = cohorts[group]["real"]
                real["direct_or_family"] += bool(item["real"]["bounds"][2] & ev.reps or
                                                 item["transmitted"][1])
                real["family_matches"] += bool(item["transmitted"][1])
                real["family_copies"] += item["transmitted"][1].bit_count()
                real["family_rescues"] += sum(
                    bool(item["transmitted"][1] & (3 << (2*i))) and
                    not (item["real"]["bounds"][2] & (1 << SONS[i]))
                    for i in range(2))
        for (key, t), s in zip(trees, doc["splits"], strict=True):
            r = by_key[key]
            check((s["id"], s["left"], s["right"], s["route"]) == (key, *t["tags"][:2], t["route"])
                  and t["ancient"] == s["original"] and not r["flag"], "Split join")
            check(s["corrected"]["n"] == s["original"]["n"], "Carrier counts changed")
            s.update(chrom=chrom, admitted=r["ancient"], joint=r["joint"],
                     eligible=r["ancient"] or r["joint"])
            tests.append(s)
    main_tests = [r for r in tests if r["primary"]]
    remaining = [r for r in tests if not r["primary"]]
    check({(r["id"], r["left"], r["right"], r["same"]) for r in main_tests} ==
          {(x["id"], int(x["left"]), int(x["right"]), int(x["same"])) for x in old_primary},
          "Primary family changed")
    check(len(tests) == 38669 and len(seen) == 157974 and len(main_tests) == 35, "Comparison census")
    for arm in ARMS:
        correct(main_tests, arm, .04, ev)
        correct(remaining, arm, .01, ev)
    groups = {"all": tests, "primary": main_tests, "admitted": [r for r in tests if r["admitted"]],
              "other": remaining, "eligible": [r for r in tests if r["eligible"]]}
    splits = {g: {arm: branch_counts(ev, items, arm) for arm in ARMS} for g, items in groups.items()}
    check(not splits["all"]["shuffle"]["qualified"], "A shuffled split qualified")
    selected = []
    for s in tests:
        a, _, _, b = s["real"]["certain"]
        if s["primary"] or s["eligible"] or distinct(a & ev.reps, b & ev.reps):
            selected.append(tagged(ev, s))
    checks = {}
    for label in ("core", "combined"):
        values = [r[2] for r in controls if (r[1] == "core") == (label == "core")]
        n, yes, certain, ambiguous = map(sum, zip(*values, strict=True))
        check(n == 498*len(values) and certain <= yes <= certain+ambiguous, "Modern phase controls")
        checks[label] = dict(strings=len(values), trials=n, exact=yes, certain=certain,
                             ambiguous=ambiguous, trans=certain+ambiguous-yes)
    output.mkdir()
    write_table(output/CORES, observations)
    write_table(output/TAGS, selected)
    names = ("screened", "flagged", "compatible", "forced", "compatible_phase", "forced_phase")
    pairs = [dict(component=p, screened=len(t["screened"]), flagged=len(t["flagged"]),
                  compatible=len(t["compatible"]), forced_ids=",".join(t["forced"]),
                  forced=len(t["forced"]), compatible_phase=len(t["compatible_phase"]),
                  forced_phase_ids=",".join(t["forced_phase"]), forced_phase=len(t["forced_phase"]))
             for p, t in sorted(proposals.items())]
    for p in read_table(HERE/"mini_y_pairs.tsv"):
        if p["component"] in proposals:
            v = proposals[p["component"]]
            check(len(v["screened"])+len(v["flagged"]) == int(p["nominated"]), "Missing extension")
    write_table(output/PAIRS, pairs)
    totals = dict(evidence=EVIDENCE, survey=SURVEY, design=DESIGN, base=REPORT,
                  people=len(m["people"]), representatives=ev.reps.bit_count(),
                  outside=ev.ext.bit_count(), outside_late=(ev.ext & ev.late).bit_count(),
                  counts=m["counts"], qc=qc, calibration=checks, cores=cohorts, splits=splits,
                  old={k: corrected_old(v) for k, v in groups.items()},
                  pair_leads={k: sum(bool(t[k]) for t in pairs) for k in names},
                  only_flagged=sum(not t["screened"] for t in pairs),
                  tables={name:sha256((output/name).read_bytes()).hexdigest() for name in (CORES, TAGS, PAIRS)})
    (output/SUMMARY).write_text(json.dumps(totals, sort_keys=True, indent=2, allow_nan=False)+"\n")
    return totals


def compact():
    checked(HERE/"MINI_Y_DIPLOID_DESIGN.md", DESIGN)
    checked(HERE/"mini_y_survey.json", REPORT)
    info = json.loads(checked(HERE/SUMMARY, SUMMARY_PIN))
    check((info["design"], info["evidence"], info["survey"], info["base"]) ==
          (DESIGN, EVIDENCE, SURVEY, REPORT), "Study provenance")
    for name in (CORES, TAGS, PAIRS):
        checked(HERE/name, info["tables"][name])
    cores = read_table(HERE/CORES)
    splits = read_table(HERE/TAGS)
    check(len(cores) == len({r["id"] for r in cores}) == 80, "Unlisted or repeated core")
    check({r["id"] for r in cores if r["admitted"] == "1"} ==
          {r["id"] for r in read_table(HERE/"mini_y_cores.tsv")}, "Admission changed")
    admitted = [r for r in cores if r["admitted"] == "1"]
    direct = {r["id"] for r in admitted if int(r["direct_unambiguous"]) + int(r["reads_unambiguous"])}
    family = {r["id"] for r in admitted if int(r["family_copies"])}
    outside = {r["id"] for r in admitted if int(r["external_unambiguous"])}
    check((len(direct), len(family), len(direct | family), len(outside)) == (9, 2, 10, 1)
          and outside <= direct, "Core observations")
    primary = [r for r in splits if r["primary"] == "True"]
    check(len(primary) == 35 and len({r["id"] for r in primary}) == 33, "Primary set")
    check(sum(int(r["single_state"]) for r in primary) == 2 and
          all(r["admitted"] == "0" for r in primary), "Modern splits")
    check(len(splits) == 86 and not any(int(r["passes"]) for r in splits), "Branch decisions")
    leads = read_table(HERE/PAIRS)
    check(len(leads) == 271 and {r["component"] for r in leads} ==
          {r["component"] for r in read_table(HERE/"mini_y_pairs.tsv") if r["near"] == "1"},
          "Regional pairs")
    check(info["counts"] == [2205146, 681] and info["outside_late"] == 0, "QC")
    check(info["splits"]["all"]["real"]["comparisons"] == 38669, "Split count")
    check(info["cores"]["clear"]["real"]["definitions"] == 143557, "Definition count")
    check(all(info["splits"]["all"][arm]["qualified"] == 0 for arm in ARMS), "Persistence")
    return info


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("diploid", "survey", "out"):
        p.add_argument("--"+key, type=Path)
    a = p.parse_args()
    if any(vars(a).values()):
        if not all(vars(a).values()):
            p.error("Supply all three paths together")
        result = recount(a.diploid, a.survey, a.out)
    else:
        result = compact()
    print("Verified diploid study", result["evidence"])
