"""Attach the observed family and network evidence to existing pattern identities.

The numerical models and presentation files are not needed to read these records.
Each empirical timeline references the exact evolution timeline it examines.
"""
from __future__ import annotations

from dataclasses import asdict
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from statistics import median

from ..history import HistoryGraph, Period, Timeline
from . import lives

SUMMARY = "pattern_lives.json"
SUMMARY_SHA256 = "c741fd49bbc06e897d87bde45ece96a08e1e58ff03691c0e6dbf7ba759bd4a59"
MODES = {"adjusted": "adjusted_split", "raw": "unadjusted_split", "whole": "adjusted_full"}


def _read(path: Path, expected: str) -> bytes:
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != expected:
        raise ValueError(f"Biography evidence digest mismatch for {path.name}")
    return raw


def _range(values):
    return {"min": min(values), "median": median(values), "max": max(values)}


def _decisions(row, t):
    states = {tuple(pair): "below" for pair in row["tested"][t]}
    states.update({tuple(pair): "passed" for pair in row["passed"][t]})
    return states


def biography_timeline(source, index, entry, chroms, pairs, trials):
    """Translate positional study columns into named evidence for a single pattern."""
    pid = entry["id"]
    analyses = {label: trials[mode, 0][pid] for mode, label in MODES.items()}
    evidence = {
        "evolution_timeline": source.key,
        "scope": entry["scope"],
        "members_by_chromosome": {str(c): m for c, m in zip(chroms, entry["members"], strict=True)},
        "evidence_scope": "exploratory_reuse_of_selected_families",
        "member_flags": "full_marker_posterior_ge_0.80_or_two_minor_calls_in_rare_cluster",
        "association_counts": {},
        "shuffles": lives.SHUFFLES,
    }
    for mode, label in MODES.items():
        controls = [lives.describe(trials[mode, i][pid]) for i in range(1, lives.SHUFFLES+1)]
        counts = lives.describe(analyses[label])
        evidence["association_counts"][label] = {
            "observed": counts,
            "shuffled": {key: _range([c[key] for c in controls]) for key in counts},
        }

    periods = []
    for t, (period, obs, values) in enumerate(zip(source.periods, entry["periods"], pairs, strict=True)):
        measures = {k: obs[k] for k in (
            "families", "measured", "hits", "four_measured", "four", "observed_minor",
            "active_hits", "regions", "countries", "sites", "largest_site",
        )}
        measures.update(
            date_draws=_range(obs["date_counts"]), shuffled=_range(obs["shuffled"]),
            members={m: {"measured": n, "flagged": f} for m, n, f in zip(
                entry["members"], obs["member_measured"], obs["member_hits"], strict=True)},
            pairs={}, groups={},
        )
        states = {label: _decisions(row, t) for label, row in analyses.items()}
        for (i, j), (n, hits, minor, sites) in zip(combinations(range(len(chroms)), 2), values, strict=True):
            measures["pairs"][f"{chroms[i]}+{chroms[j]}"] = {
                "measured": n, "both_flagged": hits, "both_minor": minor, "sites": sites,
                **{label: choices.get((i, j), "unsupported") for label, choices in states.items()},
            }
        for label, row in analyses.items():
            measures["groups"][label] = {
                "chromosomes": [[chroms[i] for i in group] for group in row["groups"][t]],
                "overlap_checks": [
                    {"panel": [chroms[i] for i in panel["index"]],
                     "choice": [chroms[panel["index"][j]] for j in check["choice"]] if check["choice"] else None,
                     "joint": check["joint"], "strict": check["strict"], "eligible": check["eligible"],
                     "reason": check["reason"], "score": check["score"]}
                    for panel in row["panels"] for check in [panel["checks"][t]]
                ],
            }
        periods.append(Period(period.start, period.end, "tested", measures=measures))
    return Timeline("biographies:" + entry["scope"], pid, tuple(periods), SUMMARY,
                    f"observations.json#/lives/{index}", evidence)


def attach_biographies(graph: HistoryGraph, reports: Path, folder: Path) -> None:
    """Verify the entire archive and stage all timelines before changing the graph."""
    summary = json.loads(_read(reports / SUMMARY, SUMMARY_SHA256))
    _read(folder / "summary.json", SUMMARY_SHA256)
    if graph.digest() != summary["pins"]["graph"] or graph.catalog.manifest_sha256 != summary["pins"]["store_manifest"]:
        raise ValueError("Biographies require their original history graph and catalog")
    data = json.loads(_read(folder / "observations.json", summary["observations_sha256"]))
    if data["pins"] != summary["pins"] or data["ledger_sha256"] != summary["ledger_sha256"]:
        raise ValueError("Wrong biography inputs")
    sources = {k: asdict(r) for k, r in graph.timelines.items() if r.context.startswith("evolution:")}
    entries = data["lives"]
    if len(entries) != len(sources) or {e["key"] for e in entries} != set(sources):
        raise ValueError("Incomplete coverage of evolution timelines")
    rows = lives.read_networks(data, (folder / "networks.jsonl.gz").read_bytes())
    counts = summary["pair_counts"]
    pairs = lives.read_pairs(entries, _read(folder / "pairs.json.gz", counts["sha256"]),
                             summary["observations_sha256"], counts["design"])
    staged = []
    for i, entry in enumerate(entries):
        lives.verify_entry(entry, sources, data)
        pid = entry["id"]
        if graph.catalog.identify(tuple(entry["members"])) != pid:
            raise ValueError("Biography membership mismatch")
        chroms = [graph.catalog.members[m].chrom for m in entry["members"]]
        if chroms != [data["members"][m]["chrom"] for m in entry["members"]]:
            raise ValueError("Biography chromosome mismatch")
        staged.append(biography_timeline(graph.timelines[entry["key"]], i, entry, chroms, pairs[pid], rows))
    graph.sources[SUMMARY] = SUMMARY_SHA256
    for row in staged:
        graph.add_timeline(row)
    graph.validate()


def pair_history(graph: HistoryGraph, pattern: str, chromosomes, context=None) -> dict:
    """Read an exact pair in one fixed definition, including every unsupported period."""
    a, b = sorted(chromosomes)
    matches = [r for r in graph.timelines.values() if r.pattern_id == pattern and r.source == SUMMARY
               and (context is None or r.context == context)]
    if len(matches) != 1:
        raise ValueError("Select a pattern with one empirical biography in this graph and context")
    row, = matches
    members = row.evidence["members_by_chromosome"]
    if a == b or str(a) not in members or str(b) not in members:
        raise ValueError("Choose two distinct chromosomes in this definition")
    selected = [members[str(a)], members[str(b)]]
    original = graph.timelines[row.evidence["evolution_timeline"]]
    periods = []
    for obs, earlier in zip(row.periods, original.periods, strict=True):
        periods.append({
            "start": obs.start, "end": obs.end, "earlier_state": earlier.state,
            "earlier_active": None if earlier.active_members is None else
                              [m in earlier.active_members for m in selected],
            **obs.measures["pairs"][f"{a}+{b}"],
        })
    return {"timeline": row.key, "evolution_timeline": original.key,
            "source": row.source, "record": row.record, "scope": row.evidence["scope"],
            "chromosomes": [a, b], "members": selected, "periods": periods,
            "member_flags": row.evidence["member_flags"], "evidence_scope": row.evidence["evidence_scope"]}
