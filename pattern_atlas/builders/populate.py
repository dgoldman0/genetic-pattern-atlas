"""Build the descriptive pattern graph or run its independent, frozen benchmark audit."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from hashlib import sha256
from itertools import chain
import json
import multiprocessing
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np

from .. import AtlasStore, canonical_json, __version__
from ..adapters.discovery import (
    estimate_reference_frequencies, file_sha256, load_packed_panel, physical_regions,
    reference_counts, toolkit_versions, unpack_dosage,
)
from ..models.baselines import fit_loco_pca_suite, project_pca_ridge
from ..models.short_ld import MIN_OBS_WINDOW, project_templates, single_draws
from .bindings import rebind
from .partition import build_catalog_partition, build_partition
from .recurrence import (
    Event, Matcher, endpoints, events, mask, permuted_order, search_rare, search_templates, strata,
)

CHROMS = tuple(range(1, 23))
COLLECTION = "5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b"
VERSIONS = {"adaptive_kinship": "0.4.1", "genetic_network": "0.8.5", "genetic_kinship": "0.2.5"}
PINS = {
    "catalog": {
        "parent": "5763ba50159e509afbb05b06bdb8907b73e14f7e8d13509e118ccf2d7992292c",
        "merge_manifest.tsv": "8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33",
        "panel.tsv": "2ef43b5927511c870bd68a6b56a82037a7723942233d4c96e307359027ee9302",
        "panel.npz": "f5c8f489ee9fa5c58b0970fbf0a49df093371b66f1750d52e92f1b3e5c70d98a",
    },
    "benchmark": {
        "parent": "caed6da65274db685350b4c4fc249fb5df8c9a285abb53b2c208adc7d3434aa1",
        "merge_manifest.tsv": "c8691e68fa17d422c22fa9d8fb837d7513ba1277d013c2606e8c0263f2624d76",
        "panel.tsv": "5891eb01b8ab02977fdcabad42f08533cc66adf627b4add344416d077c655e72",
        "panel.npz": "a70bafe04caf12dee94dc919898215ea4ba70a474bead531a4d26774a3589510",
    },
}
GRID = "8ded7425997160914c2f9b6e31350a6c1d9a6b9467daaca06fb66043f9a406d0"


def check_inputs(parent, panel, mode):
    pins = PINS[mode]
    for name, expected in {**pins, "markers.snp": GRID}.items():
        path = parent / "manifest.json" if name == "parent" else panel / name
        if file_sha256(path) != expected:
            raise ValueError(f"Wrong input for {mode}: {name}")


def check_partition(store, plan):
    expected = {pid: (role, store.family_unit(pid)) for pid, role in store.person_roles.items()}
    assignments = [(r[5], role, r[8]) for role, entries in plan["roles"].items() for r in entries]
    if len(assignments) != len(expected) or {p: (s, u) for p, s, u in assignments} != expected:
        raise ValueError("Screened roster, split role or family differs from the parent")
    if (plan["collection"] != store.metadata["source_collection"] or
            plan["release"] != store.metadata["source_release"]):
        raise ValueError("Wrong parent collection or graph release")


def write_json(path, obj):
    path.write_text(canonical_json(obj) + "\n", encoding="utf-8")


def project(packed, rows, cols, seq, p_ref, mass, n_catalog):
    draws = single_draws(unpack_dosage(packed, rows, cols))
    n = int(((draws[:n_catalog] >= 0).sum(axis=1) >= MIN_OBS_WINDOW).sum())
    prior = np.r_[max(0, n - sum(mass)), mass] + 1.
    weights, valid, obs = project_templates(draws, p_ref, seq, prior / prior.sum())
    if not np.isfinite(weights[:, valid]).all() or np.any(obs > 65535):
        raise ValueError("Invalid template projection")
    scores = np.full(weights.shape, 65535, dtype="<u2")
    scores[:, valid] = np.rint(65534 * weights[:, valid]).astype("<u2")
    return obs, scores


@dataclass
class Inputs:
    packed: np.ndarray
    tv: dict
    pcs: dict
    groups: dict
    profiles: dict
    catalog: list
    reference: list
    rows: np.ndarray
    positions: dict
    regions: dict
    folder: Path
    benchmark: bool
    evaluation: list | None = None
    seal: dict | None = None


# Linux workers share the read-only packed matrix and PC loadings via fork.
_shared: Inputs | None = None


def windows(data, chrom, labels, rows, spool=None, evaluation=False):
    """Project all competitors together. The optional extra rows never set the mixture prior."""
    n = len(data.catalog)
    out, shuffled, index = [], [], []
    census = Counter()
    for (start, end), group in sorted(data.groups[chrom].items()):
        ordered = sorted(group, key=lambda v: v.metadata["template_rank"])
        keys = [v.vertex_id for v in ordered]
        payloads = [data.profiles[v.profile_digest] for v in ordered]
        cols, p_ref = payloads[0]["cols"], payloads[0]["p_ref"]
        seq = np.stack([entry["seq"] for entry in payloads])
        if any(v.metadata["template_rank"] != j or v.metadata["k_in_window"] != len(keys)
               for j, v in enumerate(ordered)):
            raise ValueError("Incomplete template group")
        mass = [v.eff_mass_fit for v in ordered]
        obs, codes = project(data.packed, rows, cols, seq, p_ref, mass, n)
        if spool is not None:
            spool.write(obs.astype("<u2").tobytes())
            spool.write(codes.tobytes())
            index.append(keys)
        regions = {data.regions.get(int(col), 0) for col in cols}
        side = next(iter(regions)) if len(regions) == 1 else -1
        census["masked_break_windows"] += int(side < 0)
        census["short_windows"] += 1
        census["short_templates"] += len(keys)
        census["supported_windows"] += int((obs >= MIN_OBS_WINDOW).sum())
        census["unassessed_windows"] += int((obs < MIN_OBS_WINDOW).sum())
        census["zero_marker_windows"] += int((obs == 0).sum())
        last = slice(n, None) if evaluation else slice(0, n)
        valid = obs[last] >= MIN_OBS_WINDOW
        matches = (codes[:, last] > 32767) & valid
        args = keys, (start, end), side, valid, matches
        out.append(events(*args))
        if not evaluation:
            shuffled.append(events(*args, order=permuted_order(chrom, keys[0], labels)))
    return out, shuffled, index, census


def rare_events(data, chrom, labels):
    cm, cols = data.tv[chrom]
    ref_rows = np.array([r[0] for r in data.reference])
    cat_rows = data.rows[:len(data.catalog)]
    observed, shuffled, meta = [], [], {}
    for begin in range(0, len(cols), 512):
        batch = cols[begin:begin+512]
        raw = unpack_dosage(data.packed, ref_rows, batch)
        eligible, mean, _, _ = estimate_reference_frequencies(raw)
        freq = reference_counts(raw).smoothed
        picked = np.flatnonzero(eligible & (np.minimum(freq, 1-freq) < .03))
        if not len(picked):
            continue
        calls = single_draws(unpack_dosage(data.packed, cat_rows, batch[picked])).T
        for j, x in zip(picked, calls):
            col = int(batch[j])
            key, pos = str(col), float(cm[begin+j])
            side = data.regions.get(col, 0)
            minor = int(freq[j] < .5)
            meta[key] = dict(col=col, bp=data.positions[col], cm=pos, draw=minor,
                             p_ref=float(freq[j]), integrated=float(mean[j]))
            order = permuted_order(chrom, key, labels)
            for target, draw in ((observed, x), (shuffled, x[order])):
                target.append(Event(key, pos, pos, side, mask(draw >= 0), mask(draw == minor),
                                    data.positions[col]))
    return observed, shuffled, meta


def project_rare(data, markers, hits, spool):
    for hit in hits:
        if hit["search"] != "rare_pair":
            continue
        pair = [markers[key] for key in hit["parts"]]
        hit["markers"] = pair
        raw = single_draws(unpack_dosage(data.packed, data.rows, np.array([m["col"] for m in pair])))
        count = (raw >= 0).sum(axis=1)
        matches = (raw == np.array([m["draw"] for m in pair])).all(axis=1)
        codes = np.where(count < 2, 65535, np.where(matches, 65534, 0))
        if int(matches[:len(data.catalog)].sum()) != hit["joint"]:
            raise ValueError("Low-frequency pair does not reproduce its nomination")
        spool.write(count.astype("<u2").tobytes())
        spool.write(codes.astype("<u2").tobytes())
        yield [hit["key"]]


def population_chromosome(chrom):
    data = _shared
    n = len(data.catalog)
    pcs, cov = project_pca_ridge(data.packed, data.rows[:n], data.pcs[chrom])
    halves, labels = strata(data.catalog, pcs, cov)
    spool_path = data.folder / f"{chrom}.bin"
    with spool_path.open("xb") as spool:
        observed, null, index, census = windows(data, chrom, labels, data.rows, None if data.benchmark else spool)
        markers, shuffled, meta = ([], [], {}) if data.benchmark else rare_events(data, chrom, labels)
        result = {"chrom": chrom, "coverage": dict(census, low_frequency_markers=len(meta)),
                  "strata": int(labels.max()+1), "site_halves": np.bincount(halves).tolist()}
        for kind, groups, rare in (("observed", observed, markers), ("shuffle", null, shuffled)):
            matcher = Matcher(halves, labels)
            hits = list(chain(search_templates(groups, matcher), search_rare(rare, groups, matcher)))
            result[kind] = dict(matcher.counts)
            if kind == "observed" and not data.benchmark:
                index.extend(project_rare(data, meta, hits, spool))
            write_json(data.folder / f"{kind}-{chrom}.json", hits)
            result[kind + "_sha256"] = file_sha256(data.folder / f"{kind}-{chrom}.json")
        write_json(data.folder / f"index-{chrom}.json", index)
    return result


def evaluation_chromosome(chrom):
    data = _shared
    # The complete nomination files have already been written and sealed for all chromosomes.
    evaluation = data.evaluation
    erows = np.array([r[0] for r in evaluation])
    pcs, cov = project_pca_ridge(data.packed, erows, data.pcs[chrom])
    halves, labels = strata(evaluation, pcs, cov, split=False)
    matcher = Matcher(halves, labels)
    groups = windows(data, chrom, labels, np.r_[data.rows, erows], evaluation=True)[0]
    lookup = {x.key: x for group in groups for x in group}
    results = {}
    ledger = []
    for kind in ("observed", "shuffle"):
        path = data.folder / f"{kind}-{chrom}.json"
        if file_sha256(path) != data.seal[chrom][kind + "_sha256"]:
            raise ValueError("Changed nominations")
        counts = defaultdict(Counter)
        for hit in json.loads(path.read_text()):
            stats = matcher.stats(*endpoints([lookup[k] for k in hit["parts"]]))[0]
            label = ("unassessable" if stats["callable"] < 64 or stats["z"] is None
                     else "positive" if stats["z"] > 0 else "nonpositive")
            counts[hit["search"]][label] += 1
            ledger.append(dict(control=kind, chrom=chrom, nomination=hit, outcome=label, evaluation=stats))
        results[kind] = dict(counts)
    write_json(data.folder / f"evaluation-{chrom}.json", ledger)
    return results


def grouped_templates(store):
    groups = defaultdict(lambda: defaultdict(list))
    for v in store.vertices.values():
        if v.builder == "short_ld":
            groups[v.chrom][(v.start_cm, v.end_cm)].append(v)
    if sorted(groups) != list(CHROMS):
        raise ValueError("Incomplete autosomal coverage")
    return groups


def representative_rows(entries):
    reps = {}
    for row in sorted(entries, key=lambda r: r[5]):
        reps.setdefault(row[8], row)
    return list(reps.values())


def summarize(rows):
    total = {}
    for key in ("observed", "shuffle"):
        groups = defaultdict(Counter)
        for row in rows:
            for cat, counts in row[key].items():
                groups[cat].update(counts)
        for counts in groups.values():
            if counts["tested"] != sum(v for k, v in counts.items() if k != "tested"):
                raise ValueError("Unreconciled nomination counts")
        total[key] = dict(groups)
    total["review"] = [
        cat for cat in sorted(total["observed"].keys() | total["shuffle"].keys())
        if total["shuffle"].get(cat, {}).get("selected", 0) > 0 and
        20 * total["shuffle"][cat]["selected"] >= total["observed"].get(cat, {}).get("selected", 0)
    ]
    return total


def parallel(target, workers):
    if workers == 1:
        return [target(c) for c in CHROMS]
    with ProcessPoolExecutor(max_workers=workers, mp_context=multiprocessing.get_context("fork")) as pool:
        return list(pool.map(target, CHROMS))


def run(args):
    global _shared
    mode = args.mode
    benchmark = mode == "benchmark"
    versions = toolkit_versions()
    print(f"pattern_atlas={__version__} toolkit={versions} numpy={np.__version__}", flush=True)
    if versions != VERSIONS:
        raise ValueError("Install the pinned compute extra")
    if not 1 <= args.workers <= 8:
        raise ValueError("Expected one to eight chromosome workers")
    check_inputs(args.parent, args.panel_dir, mode)
    store = AtlasStore.load(args.parent, load_profiles=True, repair_profile_manifest=PINS[mode]["parent"])
    kwargs = dict(release_dir=args.release_dir, roster_path=args.panel_dir / "panel.tsv",
                  chroms=CHROMS, expected_collection=COLLECTION)
    if benchmark:
        plan, census = build_partition(**kwargs)
    else:
        plan, census = build_catalog_partition(**kwargs, markers_path=args.panel_dir / "markers.snp",
                                               review_policy="catalog_with_udg_damage")
    check_partition(store, plan)
    roles = plan["roles"]
    catalog, reference = roles["catalog"], roles["reference"]
    people = catalog if benchmark else catalog + reference + roles["fit"]
    rows = np.array([r[0] for r in people])
    packed, roster, tv = load_packed_panel(args.panel_dir)
    if any(roster[r[0]]["genetic_id"] != r[6] or roster[r[0]]["master_id"] != r[5] for r in people):
        raise ValueError("Panel identity mismatch")
    groups = grouped_templates(store)
    binding = rebind(store, groups, packed, tv, np.array([r[0] for r in reference]))
    print("Verified all marker grids", binding, flush=True)
    positions, regions = physical_regions(args.panel_dir / "markers.snp")
    print("Verified input pins and roster. Fitting leave-one-chromosome-out controls.", flush=True)
    pcs = fit_loco_pca_suite(packed, tv, np.array([r[0] for r in reference]), CHROMS)
    args.out_dir.mkdir(parents=True, exist_ok=False)
    report = {"mode": mode, "pins": dict(PINS[mode], collection=COLLECTION, markers=GRID),
              "toolkit": versions, "numpy": np.__version__, "pattern_atlas": __version__,
              "python": sys.version.split()[0], "partition": census, "binding": binding}
    with TemporaryDirectory(dir=args.out_dir) as work:
        folder = Path(work)
        _shared = Inputs(packed, tv, pcs, groups, store.profiles,
                         catalog, reference, rows, positions, regions, folder, benchmark)
        print("Searching 22 autosomes with matched controls.", flush=True)
        results = parallel(population_chromosome, args.workers)
        report["chromosomes"] = results
        report["totals"] = summarize(results)
        seal = {r["chrom"]: {k: r[k] for k in ("observed_sha256", "shuffle_sha256")} for r in results}
        write_json(args.out_dir / "seal.json", seal)
        print("Nominations sealed", file_sha256(args.out_dir / "seal.json"), flush=True)
        if benchmark:
            _shared.seal = seal
            _shared.evaluation = representative_rows(roles["evaluation"])
            report["evaluation_families"] = len(_shared.evaluation)
            checks = parallel(evaluation_chromosome, args.workers)
            with (args.out_dir / "evaluation.jsonl").open("x", encoding="utf-8") as f:
                for chrom in CHROMS:
                    for entry in json.loads((folder / f"evaluation-{chrom}.json").read_text()):
                        f.write(canonical_json(entry) + "\n")
            for row, check in zip(results, checks):
                row["evaluation"] = check
                for kind in ("observed", "shuffle"):
                    for category, counts in row[kind].items():
                        if counts.get("selected", 0) != sum(check[kind].get(category, {}).values()):
                            raise ValueError("Evaluation selection mismatch")
        else:
            from .local_graph import assemble
            report["store_census"] = assemble(store, people, folder, args.out_dir, seal, report)
        _shared = None
    write_json(args.out_dir / "population.json", report)
    print(canonical_json(report["totals"]), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("parent", "panel-dir", "release-dir", "out-dir"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--mode", choices=("catalog", "benchmark"), required=True)
    parser.add_argument("--workers", type=int, default=1)
    run(parser.parse_args())


if __name__ == "__main__":
    main()
