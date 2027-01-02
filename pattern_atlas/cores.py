"""Resolve exact predictive mini-Y cores against the verified Atlas catalog."""
from __future__ import annotations

from collections import Counter
from collections.abc import Iterable
import csv
from dataclasses import asdict
import gzip
from hashlib import sha256
import json
from math import floor
from pathlib import Path
import re

from .components import MarkerState
from .history import Catalog, HistoryGraph, Period, Timeline


def branch_family_names(definitions: Iterable[tuple[int, str]]) -> dict[str, str]:
    """Map full br_ identifiers to display names for a complete family catalogue.

    Supply (chromosome, identifier) pairs before filtering by region or evidence.
    Repeated observations of a definition share its name. Only names that still
    coincide on the same chromosome need another hexadecimal digit.
    """
    chromosomes = {}
    for chrom, key in definitions:
        if type(chrom) is not int or not 1 <= chrom <= 22:
            raise ValueError(f"Invalid autosome {chrom!r}")
        if not isinstance(key, str) or not re.fullmatch(r"br_[0-9a-f]{20}", key):
            raise ValueError(f"Expected a full branched family identifier, got {key!r}")
        if chromosomes.setdefault(key, chrom) != chrom:
            raise ValueError(f"Conflicting chromosomes for {key}")

    names = {}
    pending = chromosomes
    for width in range(8, 21):
        if not pending:
            break
        labels = {key: f"{chrom}-{key[3:3+width]}" for key, chrom in pending.items()}
        counts = Counter(labels.values())
        names.update((key, label) for key, label in labels.items() if counts[label] == 1)
        pending = {key: chrom for key, chrom in pending.items() if key not in names}
    return names


class CoreCatalog:
    """Read the survey supplement without changing catalog vertices or earlier histories."""

    def __init__(self, catalog: Catalog, report: Path):
        info = json.loads(report.read_text())
        if info["inputs"]["store_manifest"] != catalog.manifest_sha256:
            raise ValueError("Core definitions require the original catalog")
        files = info["compact"]
        for name in ("mini_y_cores.tsv", "mini_y_pairs.tsv", "mini_y_branches.tsv", "mini_y_diagnostic.json"):
            if sha256((report.parent/name).read_bytes()).hexdigest() != files[name]:
                raise ValueError(f"Wrong companion table {name}")
        extra = json.loads((report.parent/"mini_y_diagnostic.json").read_text())
        if extra["cores"] != files["mini_y_cores.tsv"]:
            raise ValueError("Allele table refers to a different survey")
        markers = {row["id"]: row for row in extra["rows"]}
        self.sources = files
        self.catalog = catalog
        self.evidence = info["evidence"]
        self.records = {}
        self.states = {}
        with (report.parent/"mini_y_cores.tsv").open() as f:
            for row in csv.DictReader(f, delimiter="\t"):
                key = row["id"]
                detail = markers[key]
                state = MarkerState("GRCh37", int(row["chrom"]), tuple(map(int, row["positions"].split(","))),
                                    detail["sequence"], info["inputs"]["markers_snp"],
                                    tuple(map(int, row["cols"].split(","))), tuple(map(int, row["first_allele"])),
                                    "mini_y_diagnostic.json", key)
                if state.identifier != detail["state"] or key in self.states:
                    raise ValueError("Inconsistent core sequence")
                self.states[key] = state
                self.records[key] = dict(id=key, admitted=True, state=state.identifier, **asdict(state),
                                         novel=row["novel"] == "1",
                                         phase=row["phase"] == "1" if row["phased_copies"] else None,
                                         routes=row["routes"].split(","), parents=row["parents"].split(",") if row["parents"] else [],
                                         adjusted=float(row["all_adjusted"]),
                                         exact_observations=int(row["exact"]),
                                         first_mean_ce=float(row["first_mean_ce"]) if row["first_mean_ce"] else None,
                                         last_mean_ce=float(row["last_mean_ce"]) if row["last_mean_ce"] else None,
                                         strict_calls=int(row["strict"]),
                                         modern_copies=int(row["phased_copies"]) if row["phased_copies"] else None,
                                         evaluation_regions=detail["evaluation_regions"],
                                         gain_over_single_nats=float(row["gain_over_single_nats"]))
        if len(self.states) != info["real"]["strata"]["clear"]["ancient"] or set(markers) != set(self.states):
            raise ValueError("Incomplete core supplement")
        self.pairs = {}
        with (report.parent/"mini_y_pairs.tsv").open() as f:
            for row in csv.DictReader(f, delimiter="\t"):
                name = row.pop("component")
                if name in self.pairs:
                    raise ValueError("Duplicate original component")
                self.pairs[name] = {k: int(v) for k, v in row.items()}
        if len(self.pairs) != info["real"]["search"]["pairs"]:
            raise ValueError("Incomplete list of original pairs")
        for name, row in self.pairs.items():
            if catalog.members[name+":h1"].chrom != row["chrom"]:
                raise ValueError("Incompatible original component")

    def graph(self):
        """Record only observed date endpoints. No activity is assigned between them."""
        graph = HistoryGraph(self.catalog, self.sources.copy())
        for key, state in self.states.items():
            pattern = graph.define([graph.add_marker_state(state)])
            row = self.records[key]
            if not row["exact_observations"]:
                continue
            dates = sorted({row["first_mean_ce"], row["last_mean_ce"]})
            years = sorted({floor(d) for d in dates})
            periods = tuple(Period(y, y+1, "tested", measures={"exact_mean_ce": [d for d in dates if floor(d) == y]})
                            for y in years)
            graph.add_timeline(Timeline("mini_y_exact_endpoints", pattern, periods, "mini_y_cores.tsv", key,
                                        {"exact_observations": row["exact_observations"]}))
        graph.validate()
        return graph

    def find(self, *, chrom=None, start=None, end=None, novel=False, phased=False):
        for key, row in self.records.items():
            if chrom is not None and row["chrom"] != chrom:
                continue
            if start is not None and row["positions"][-1] < start:
                continue
            if end is not None and row["positions"][0] > end:
                continue
            if (novel and not row["novel"]) or (phased and not row["phase"]):
                continue
            yield key, row

    def inspect(self, name, evidence=None, *, chrom=None, diploid=None):
        """Look up screened definitions without conferring catalog status on them."""
        if name in self.pairs:
            result = {"component": name, **self.pairs[name]}
        elif name in self.records:
            result = self.records[name].copy()
        elif (evidence or diploid) and chrom in range(1, 23):
            result = {"id": name, "admitted": False, "chrom": chrom}
        else:
            raise ValueError("Unknown core or pair. For other candidates use --chrom with --evidence or --diploid")
        if chrom is not None and chrom != result["chrom"]:
            raise ValueError("Chromosome mismatch")
        if diploid:
            from .diploid import DiploidEvidence
            if name in self.pairs:
                raise ValueError("Choose a proposed extension ID for diploid observations")
            results = DiploidEvidence(diploid, self.evidence)
            result["diploid"] = results.inspect(result["chrom"], name)
        if not evidence:
            return result
        path = evidence/"manifest.json"
        if sha256(path.read_bytes()).hexdigest() != self.evidence:
            raise ValueError("Survey evidence manifest mismatch")
        hashes = json.loads(path.read_text())["files"]

        def read(kind):
            file = f"{kind}-real-{result['chrom']}.json.gz"
            if sha256((evidence/file).read_bytes()).hexdigest() != hashes[file]:
                raise ValueError(f"Altered survey evidence {file}")
            with gzip.open(evidence/file) as f:
                return json.load(f)

        doc = read("cores")
        if name in self.pairs:
            result["choices"] = doc["pairs"][name]["choices"]
            result["extensions"] = [r for r in doc["rows"]
                                    if "extended" in r["routes"] and name in r["parents"]]
            if len(result["extensions"]) != result["nominated"]:
                raise ValueError("Incomplete extension evidence")
            return result
        result["cores"] = next((r for r in doc["rows"] if r["id"] == name), None)
        if result["cores"] is None:
            raise ValueError("No such definition on this chromosome")
        result["trees"] = next((r for r in read("trees") if r["id"] == name), None)
        return result
