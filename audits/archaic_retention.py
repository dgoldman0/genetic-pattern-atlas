"""Rebuild the pre-specified matched comparisons in ARCHAIC_RETENTION_DESIGN.md."""
from __future__ import annotations

import argparse
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
import gzip
from hashlib import sha256
import json
import multiprocessing as mp
from pathlib import Path
import platform
import time
import zipfile

import numpy as np

from pattern_atlas import canonical_json
from pattern_atlas.adapters.discovery import (
    file_sha256, in_masked_region, read_intervals, related_components, unpack_dosage,
)
from pattern_atlas.builders.inputs import CHROMS, COLLECTION, VERSIONS
from pattern_atlas.models.archaic import (
    classify_archaic_sites, polarize_ancestral_tier1, validate_tier2_ancestral,
)
from pattern_atlas.models.baselines import fit_loco_pca_suite, project_pca_ridge
from pattern_atlas.models.recognition import polarize_minor_draws
from pattern_atlas.models.retention import later_links, match_triples, nominate, placements
from pattern_atlas.models.short_ld import single_draws
from pattern_atlas.research.cohorts import MACRO_REGIONS
from pattern_atlas.research.inputs import catalog_pins, load_catalog
from pattern_atlas.research.retention import recount

GRAPH = "864a166452afc27435d96c154f44186f61eca4661d46756f2ae4a7568a5b6301"
PINS = {
    "archaic.json": "a85b71ddd99551a64220a2a89412d90d6fabcc9555b98bedaf2a51caf9947d98",
    "archaic_trajectories.json": "94fd8e571170926c5ad5973f39ede1c7c9a67fed04e557abf51020e03762e08a",
    "archaic_panel.npz": "b8eb3382d1cb740c4a7145cd524646a0fb727c3ac408466b22bf36f89f1ebed0",
    "epo_e71_grid.npz": "1d54a62f642a5a65c510024014133d90fb4da5d12495e3734694b9d3ed87b2d1",
    "ncbiRefSeq.txt.gz": "25d7be987073d8ecadb042da87837bfc469e432ec044353a5f28c8e9fa893238",
    "ReactomePathways.gmt.zip": "5d1d7a6c316359035c6b8398dba11a91ec12219cbb26232f16539e118b791b0b",
    "ReactomePathwaysRelation.txt": "2c679b887dd53faa3fd80f095e08633cd778cfaf2a5c5fbb89e4aa488df078f0",
}
NEAN = ("AltaiNeanderthal.DG", "Vindija.DG", "Chagyrskaya8.DG")
DEN = ("Denisova3.DG", "Denisova25.SG")
EXTRA = ("Denisova11.SG", "Mandrin_1600.WGC.SG", "Mezmaiskaya1.SG")
SSA = {
    "Cameroon", "Ethiopia", "Kenya", "Malawi", "South Africa", "Tanzania", "Uganda",
    "Botswana", "Zambia", "Congo", "Democratic Republic of the Congo", "Nigeria",
    "Sudan", "Somalia", "Mali", "Ghana", "Senegal", "Angola", "Namibia", "Zimbabwe",
    "Mozambique", "Sierra Leone", "Gambia", "Burkina Faso", "Benin", "Rwanda",
}
OTHER = {"Egypt", "Morocco", "Tunisia", "Algeria", "Libya", "Spain", "Canary Islands"}
STATE = {}


def verified_inputs(args):
    paths = {}
    for name, digest in PINS.items():
        directory = args.reactome if name.startswith("Reactome") else args.ledger
        path = args.refseq if name == "ncbiRefSeq.txt.gz" else directory / name
        if file_sha256(path) != digest:
            raise ValueError(f"Incorrect source or cache for {name}")
        paths[name] = path
    previous = json.loads(paths["archaic_trajectories.json"].read_text())
    if not catalog_pins().items() <= previous["pins"].items():
        raise ValueError("Different catalog from the trajectory study")
    rows = previous["all_73_dossiers"]
    if len(rows) != 73 or sum(r["maf_band"] != "<3%" for r in rows) != 50:
        raise ValueError("Unexpected target count")
    return paths, rows


def pathways(paths):
    edges = [line.split() for line in paths["ReactomePathwaysRelation.txt"].read_text().splitlines()
             if line.startswith("R-HSA-")]
    roots = sorted({a for a, b in edges} - {b for a, b in edges})
    masks = defaultdict(int)
    names = {}
    with zipfile.ZipFile(paths["ReactomePathways.gmt.zip"]) as z:
        for line in z.read("ReactomePathways.gmt").decode().splitlines():
            name, stable, *symbols = line.rstrip().split("\t")
            if stable in roots:
                names[stable] = name
                for sym in symbols:
                    masks[sym] |= 1 << roots.index(stable)
    if len(roots) != 29 or sorted(names) != roots:
        raise ValueError("Incomplete Reactome hierarchy")
    return names, dict(masks)


def refseq(path):
    gene_spans = defaultdict(dict)
    coding = defaultdict(set)
    with gzip.open(path, "rt") as f:
        for line in f:
            t = line.rstrip("\n").split("\t")
            if not t[1].startswith("NM_") or t[2][3:] not in {str(c) for c in CHROMS}:
                continue
            ch, symbol = int(t[2][3:]), t[12]
            start, end = int(t[4])+1, int(t[5])
            a, b = gene_spans[ch].get(symbol, (start, end))
            gene_spans[ch][symbol] = min(start, a), max(end, b)
            for lo, hi in zip(t[9].strip(",").split(","), t[10].strip(",").split(","), strict=True):
                s, e = max(int(lo), int(t[6]))+1, min(int(hi), int(t[7]))
                if s <= e:
                    coding[ch].add((s, e))
    return {ch: Annotation(gene_spans[ch], coding[ch]) for ch in CHROMS}


class Annotation:
    def __init__(self, spans, coding):
        self.genes = sorted((a, b, s) for s, (a, b) in spans.items())
        self.starts = [a for a, b, s in self.genes]
        self.ends = np.maximum.accumulate([b for a, b, s in self.genes]).tolist()
        cstart, cend = zip(*sorted(coding))
        self.cstart, self.cend = np.array(cstart), np.maximum.accumulate(cend)

    def symbols(self, start, end):
        left = bisect_left(self.ends, start)
        right = bisect_right(self.starts, end)
        return sorted(s for a, b, s in self.genes[left:right] if b >= start)

    def translated(self, starts, offsets):
        hit = np.zeros(len(starts), dtype=bool)
        for offset in offsets:
            p = starts + offset
            last = np.searchsorted(self.cstart, p, side="right") - 1
            hit |= (last >= 0) & (self.cend[last] >= p)
        return hit


def pathway_mask(genes):
    mask = 0
    for symbol in genes:
        mask |= STATE["pathways"].get(symbol, 0)
    return mask


def gene_bin(n):
    return bisect_left([0, 1, 2, 5, 10], n)


def place_targets(ch, bp, cm):
    annot = STATE["annotations"][ch]
    loci = [r for r in STATE["dossiers"] if r["chrom"] == ch]
    exclude = [(r["start_bp"], r["end_bp"]) for r in loci]
    out = []
    for r in loci:
        if r["maf_band"] == "<3%":
            continue
        a, b = r["start_bp"], r["end_bp"]
        offsets = np.array(r["marker_bps"]) - a
        if min(offsets) != 0 or max(offsets) != b-a or not np.isin(r["marker_bps"], bp).all():
            raise ValueError("Marker geometry differs from dossier")
        starts, target, features = placements(ch, bp, cm, a, b, exclude)
        symbols = annot.symbols(a, b)
        if symbols != r["gene_annotation"]["overlapping_protein_coding"]:
            raise ValueError("Gene list differs from dossier")
        exon = bool(annot.translated(np.array([a]), offsets)[0])
        loc, functional = Counter(), Counter()
        for x, ex in zip(starts.tolist(), annot.translated(starts, offsets)):
            genes = annot.symbols(x, x+b-a)
            loc[int(bool(genes)) + 2*int(ex)] += 1
            if gene_bin(len(genes)) == gene_bin(len(symbols)):
                functional[pathway_mask(genes)] += 1
        diag = r["bait_diagnostics"]
        ordinary = diag["centered_500kb_total_1240k_tv_le_p90"] and diag["flank_1mb_arch_tv_le_p90"]
        out.append(dict(chrom=ch, start=a, end=b, genes=symbols, markers=r["marker_bps"],
                        novel=r["novel_vs_atlas"], ordinary=ordinary, map_features=target.tolist(),
                        mean_control=features.mean(0).tolist() if len(starts) else None,
                        max_difference=np.max(abs(features-target), axis=0).tolist() if len(starts) else None,
                        starts_sha256=sha256(starts.astype("<i8").tobytes()).hexdigest(),
                        location_mask=int(bool(symbols))+2*int(exon), location_hist=sorted(loc.items()),
                        path_mask=pathway_mask(symbols), path_hist=sorted(functional.items())))
    return out


def cohorts(members, source):
    """Pick stable representatives before consulting any genotypes."""
    families = defaultdict(list)
    for m in members:
        families[m.family].append(m.genetic_id)
    edges = [(ids[0], other) for ids in families.values() for other in ids[1:]]
    cc = related_components(source, edges)
    allocated = set()
    discovery_sites = set()
    groups = {"african": [], "early": [], "late": []}
    ordered = sorted(range(len(members)), key=lambda i: members[i].master_id)
    for group, ids in groups.items():
        for i in ordered:
            m = members[i]
            if (m.registry.get("review") or "none") != "none":
                continue
            component = cc.get(m.genetic_id, "single:" + m.master_id)
            if component in allocated:
                continue
            country = m.country(prefer_registry=False)
            panel = m.primary_panel.lower()
            screened = (country in SSA or "africa" in panel or "swahili" in panel) and country not in OTHER
            if group == "african":
                if not screened:
                    continue
            elif screened:
                continue
            elif group == "early":
                if not -10000 <= m.mean_ce < -1000:
                    continue
                discovery_sites.add(m.site_id)
            elif m.mean_ce < 0 or m.site_id in discovery_sites:
                continue
            ids.append(i)
            allocated.add(component)
    return {k: np.array(v, dtype=int) for k, v in groups.items()}


def describe(members, ids):
    group = [members[i] for i in ids]
    return dict(people=len(group), sites=len({m.site_id for m in group}),
                regions=dict(Counter(MACRO_REGIONS[m.region(prefer_registry=False)] for m in group)),
                assays=dict(Counter(("1240k", "shotgun", "twist", "other")[m.assay] for m in group)),
                roles=dict(Counter(m.role for m in group)),
                mean_date_range=[min(m.mean_ce for m in group), max(m.mean_ce for m in group)])


def grid(cat, ch):
    cm, cols = cat.tv[ch]
    bp = np.array([cat.positions[int(c)] for c in cols], dtype=np.int64)
    keep = np.array([not in_masked_region(ch, x, x) for x in bp])
    ids = np.flatnonzero(keep)
    ids = ids[np.argsort(bp[ids], kind="stable")]
    if np.any(np.diff(bp[ids]) <= 0):
        raise ValueError(f"Duplicate physical locations on chromosome {ch}")
    return bp[ids], cm[ids], cols[ids]


def reference(paths, columns):
    with np.load(paths["archaic_panel.npz"], allow_pickle=False) as z:
        doses = dict(zip(z["names"].tolist(), z["dosages"], strict=True))
    with np.load(paths["epo_e71_grid.npz"], allow_pickle=False) as z:
        anc2 = z["anc_highconf"]
    anc1, _ = polarize_ancestral_tier1(doses["Chimp.REF"], doses["Gorilla.REF"])
    anc = np.full_like(anc1, -1)
    anc[columns], _, stats = validate_tier2_ancestral(anc1[columns], anc2[columns])
    groups = [np.stack([doses[name] for name in names]) for names in (NEAN, DEN, EXTRA)]
    return anc, groups, stats


def frequency(d):
    n = (d >= 0).sum(0)
    return (d == 1).sum(0) / np.maximum(n, 1), n


def discover(ch):
    """Use only the comparison and early samples to build the matched search pools."""
    cat, groups = STATE["cat"], STATE["groups"]
    bp, cm, cols = STATE["maps"][ch]
    result = dict(chrom=ch, intervals=place_targets(ch, bp, cm), counts=dict(grid=len(cols)))

    def calls(label):
        return single_draws(unpack_dosage(cat.packed, cat.cohort.panel_rows[groups[label]], cols))

    pa, na = frequency(calls("african"))
    early = calls("early")
    pe, ne = frequency(early)
    d1, d2, ext = (d[:, cols] for d in STATE["doses"])
    sd = classify_archaic_sites(STATE["anc"][cols], d1, d2, pa, pe, extra_archaic_doses=ext,
                                min_ssa_obs=na, min_ssa_n=20)
    eligible = sd["both_lineages_callable"] & (ne >= 0.3 * len(early))
    for label, mask in (("case", sd["archaic_derived"]),
                        ("control", sd["human_derived"] & (sd["p_ssa_derived"] <= 0.10))):
        use = eligible & mask
        d = polarize_minor_draws(early[:, use], sd["derived_bit"][use])
        edges, triples = nominate(ch, bp[use], cm[use], d.T, STATE["half"], sd["p_ssa_derived"][use], bp)
        result["counts"][label] = dict(markers=int(use.sum()), edges=edges, triples=len(triples))
        result[label] = triples
    return result


def evaluate(ch):
    cat, late = STATE["cat"], STATE["groups"]["late"]
    rows = cat.cohort.panel_rows[late]
    anot = STATE["annotations"][ch]
    model = STATE["models"][ch]
    bp, cm, cols = STATE["maps"][ch]
    if np.intersect1d(model.cols, cols).size:
        raise ValueError("Ancestry projection includes a focal column")
    pcs, cover = project_pca_ridge(cat.packed, rows, model)
    if pcs.shape[1] != 10:
        raise ValueError("Incomplete ancestry adjustment")
    members = [cat.cohort.members[i] for i in late]
    sites = np.array([m.site_id for m in members])
    regions = np.array([m.region(prefer_registry=False) for m in members])
    assays = np.array([m.assay for m in members])
    western = regions == 0
    nuisance = np.column_stack([np.ones(len(rows)), pcs, cover, np.eye(5)[regions], np.eye(4)[assays]])
    results = []
    for i, role, triple in STATE["tasks"][ch]:
        idx = np.searchsorted(bp, triple["markers"])
        if not np.array_equal(bp[idx], triple["markers"]):
            raise ValueError("Focal markers missing")
        lookup = cols[idx]
        d = single_draws(unpack_dosage(cat.packed, rows, lookup))
        derived = polarize_minor_draws(d, (STATE["anc"][lookup] == 0).astype(np.int8)).T
        genes = anot.symbols(triple["start"], triple["end"])
        scores = dict(genes=genes, path_mask=pathway_mask(genes),
                      all=later_links(derived, nuisance, sites),
                      west=later_links(derived[:, western], nuisance[western], sites[western]))
        results.append((i, role, scores))
    return results


def parallel(func, chroms, workers):
    with mp.get_context("fork").Pool(workers) as pool:
        rows = dict(zip(chroms, pool.map(func, chroms, chunksize=1), strict=True))
    checked = {}
    for ch in (21, 22):
        if ch in rows:
            serial = canonical_json(func(ch))
            if serial != canonical_json(rows[ch]):
                raise ValueError(f"Worker-count discrepancy in {func.__name__} on {ch}")
            checked[str(ch)] = sha256(serial.encode()).hexdigest()
    return rows, checked


def save(path, obj):
    with path.open("x", encoding="utf-8") as f:
        f.write(canonical_json(obj) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("store", "release-dir", "panel-dir", "ledger", "refseq", "reactome", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    start = time.monotonic()

    def log(message):
        print(f"{time.monotonic()-start:.1f}s {message}", flush=True)

    args.output.mkdir(parents=True, exist_ok=False)
    paths, rows = verified_inputs(args)
    roots, masks = pathways(paths)
    STATE.update(dossiers=rows, annotations=refseq(args.refseq), pathways=masks)
    log("Verified study inputs and loaded annotations")
    cat = load_catalog(args.store, args.panel_dir, args.release_dir, collection=COLLECTION)
    source = read_intervals(args.release_dir, COLLECTION)
    if source.registry.release != GRAPH or source.panel.digest != GRAPH or cat.versions != VERSIONS:
        raise ValueError("Graph or analysis environment mismatch")
    members = cat.cohort.members
    groups = cohorts(members, source)
    half_sites = np.array([members[i].site_id for i in groups["early"]])
    half = np.isin(half_sites, np.unique(half_sites)[::2])
    if set(half_sites).intersection(members[i].site_id for i in groups["late"]):
        raise ValueError("Study sites cross discovery and evaluation")
    maps = {ch: grid(cat, ch) for ch in CHROMS}
    anc, doses, stats = reference(paths, np.concatenate([m[2] for m in maps.values()]))
    STATE.update(cat=cat, maps=maps, groups=groups, anc=anc, doses=doses, half=half)
    source_code = Path(__file__).resolve().parents[1]
    scripts = ["audits/archaic_retention.py", "pattern_atlas/research/retention.py",
               "pattern_atlas/models/retention.py"]
    evidence = dict(pins=dict(**catalog_pins(), graph=GRAPH, **PINS),
                    input_bytes={k: p.stat().st_size for k, p in paths.items()},
                    scripts={k: file_sha256(source_code / k) for k in scripts},
                    software=dict(python=platform.python_version(), numpy=np.__version__, **cat.versions),
                    cohorts={k: describe(members, v) for k, v in groups.items()},
                    site_halves=[int(half.sum()), int((~half).sum())], ancestry=stats, roots=roots)
    log("Verified catalog, split families and sites, checked outgroups")
    initial, check1 = parallel(discover, CHROMS, args.workers)
    archive = args.output / "discovery.json.gz"
    with archive.open("xb") as f:
        f.write(gzip.compress(canonical_json(list(initial.values())).encode(), mtime=0))
    evidence["discovery_archive"] = dict(bytes=archive.stat().st_size, sha256=file_sha256(archive))
    evidence["intervals"] = [r for item in initial.values() for r in item["intervals"]]
    evidence["counts"] = {str(ch): row["counts"] for ch, row in initial.items()}
    cases = [t for item in initial.values() for t in item["case"]]
    controls = [t for item in initial.values() for t in item["control"]]
    pairs, missing = match_triples(cases, controls)
    lock = args.output / "matched.json"
    save(lock, dict(pairs=pairs, unmatched=missing))
    evidence["pre_evaluation_sha256"] = file_sha256(lock)
    log(f"Locked {len(pairs)} pairs and recorded {len(missing)} unmatched cases before evaluation")
    tasks = defaultdict(list)
    for i, pair in enumerate(pairs):
        for role in ("case", "control"):
            tasks[pair[role]["chrom"]].append((i, role, pair[role]))
    check2 = {}
    if tasks:
        chroms = sorted(tasks)
        ref = cat.cohort.panel_rows[cat.cohort.reference]
        models = fit_loco_pca_suite(cat.packed, cat.tv, ref, chroms, n_components=10)
        STATE.update(tasks=tasks, models=models)
        log(f"Fitted ancestry components for {len(chroms)} chromosomes")
        later, check2 = parallel(evaluate, chroms, args.workers)
        for group in later.values():
            for i, role, result in group:
                pairs[i][role].update(result)
    evidence.update(pairs=pairs, unmatched=missing, serial=dict(discovery=check1, evaluation=check2))
    log("Scored later observations and checked worker determinism")
    evidence["summary"] = recount(evidence)
    save(args.output / "archaic_retention.json", evidence)
    log("Saved compact evidence")


if __name__ == "__main__":
    main()
