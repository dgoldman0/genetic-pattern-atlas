"""Recount adjusted quartet calls and retrieve a pattern's comparisons without genotypes."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import gzip
from hashlib import sha256
import json
from math import comb
from pathlib import Path
from statistics import median


AUDITS = Path(__file__).resolve().parent
STATES = {-3: "low_rows", -2: "low_variation", -1: "unresolved",
          0: "AB|CD", 1: "AC|BD", 2: "AD|BC"}


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def recount(rows, expected):
    """Use integer ledger calls, including every abstention, independently of the scorer."""
    picks = [r["measurements"]["discovery"][0] for r in rows]
    nominations = Counter(p for p in picks if p >= 0)
    mode = max(range(3), key=lambda p: nominations[p])
    require([nominations[p] for p in range(3)] == expected["discovery"]["pairings"], "Wrong pairings")
    for stage in ("discovery", "early", "late"):
        observed = Counter()
        delta = []
        for row, early in zip(rows, picks, strict=True):
            if stage != "discovery" and early < 0:
                continue
            code, n, margin, d = row["measurements"][stage]
            require(code in STATES and (code == -3) == (n < 80), "Wrong coverage code")
            if code >= -1:
                # Margins are rounded to seven decimals in the external table.
                require(margin <= .02 if code < 0 else margin >= .02, "Wrong separation code")
            if d is not None:
                require(code >= -1 and 0 <= d <= 1, "Invalid quartet distance")
                delta.append(d)
            observed["n"] += 1
            if code < 0:
                observed[STATES[code]] += 1
            else:
                observed["decisive"] += 1
                if stage != "discovery":
                    observed["agree" if code == early else "disagree"] += 1
                    observed["geometry_agree"] += int(code == mode)
        observed["delta_n"] = len(delta)
        report = expected[stage]
        for key in report.keys() - {"median_delta", "pairings", "site_score"}:
            require(observed[key] == report[key], f"Mismatch for {stage}/{key}")
        target = report["median_delta"]
        require((target is None and not delta) or
                (target is not None and delta and abs(median(delta) - target) <= 5.6e-7),
                "Wrong median quartet distance")


def verify(history: Path, ledger: Path, pattern: str | None = None):
    summary = json.loads((AUDITS / "concordance.json").read_bytes())
    raw = (history / "graph.json").read_bytes()
    require(sha256(raw).hexdigest() == summary["pins"]["history"], "Wrong history graph")
    graph = json.loads(raw)
    require(graph["catalog_manifest_sha256"] == summary["pins"]["store_manifest"], "Wrong store")
    require(all(summary["pins"][k] == v for k, v in graph["sources"].items()), "Wrong reports")
    require(sha256(ledger.read_bytes()).hexdigest() == summary["quartets_sha256"], "Wrong quartet ledger")
    definitions = graph["patterns"]
    partial = {t["pattern_id"] for t in graph["timelines"]
               if t["evidence"].get("membership") == "diagnostics_only"}
    require(not pattern or pattern in definitions, "Unknown pattern")
    groups = defaultdict(list)
    seen = set()
    counts = Counter()
    matches = []
    with gzip.open(ledger, "rt", encoding="utf-8") as rows:
        for line in rows:
            row = json.loads(line)
            group = row["group"]
            members = tuple(row["members"])
            require(len(set(members)) == len(members) == 4, "Malformed quartet")
            require((group, members) not in seen, "Repeated quartet")
            seen.add((group, members))
            owners = row.get("pattern_ids", [])
            require(len(set(owners)) == len(owners), "Duplicate pattern reference")
            require(bool(owners) == (group in ("selected", "diagnostics")), "Wrong study group")
            for pid in owners:
                require(set(members) <= set(definitions[pid]), "Quartet outside its pattern")
                require((pid in partial) == (group == "diagnostics"), "Partial definition in main test")
                counts[pid] += 1
            if pattern in owners:
                calls = row["measurements"]
                matches.append({"members": members, "calls": {k: STATES[v[0]] for k, v in calls.items()},
                                "complete_families": {k: v[1] for k, v in calls.items()},
                                "nominated": calls["discovery"][0] >= 0})
            groups[group].append(row)
    require(len(counts) == summary["graph_quartet_owners"], "Missing pattern references")
    for pid, members in definitions.items():
        require(counts[pid] == min(16, comb(len(members), 4)), f"Wrong sample size for {pid}")
    require(set(groups) == set(summary["primary"]) | {"diagnostics"}, "Missing or extra group")
    for group, rows in groups.items():
        recount(rows, summary["comparison"][group]["adjusted"])
    result = {"verified_rows": len(seen), "definitions": len(counts),
              "groups": {k: len(v) for k, v in groups.items()}}
    if pattern:
        result.update(pattern=pattern, diagnostics_only=pattern in partial, comparisons=matches)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--history", type=Path, required=True)
    parser.add_argument("--ledger", type=Path, required=True)
    parser.add_argument("--pattern", help="List this pattern's adjusted comparisons in member order")
    print(json.dumps(verify(**vars(parser.parse_args())), indent=2, sort_keys=True))
