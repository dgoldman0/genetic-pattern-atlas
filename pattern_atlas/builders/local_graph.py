"""Materialize ordered local combinations as vertices in a new descriptive store."""
from __future__ import annotations

from collections import defaultdict
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from ..adapters.discovery import MARKER_MAP, file_sha256
from ..format import EvidenceBlock, PatternEdge, PatternVertex, canonical_json, content_id
from ..projections import Projections, write_projections


def evidence(hit, review):
    out = {**{k: hit[k] for k in ("search", "halves", "joint", "callable", "expected", "z", "excess_fraction")},
           "status": "review" if hit["search"] in review else "descriptive"}
    if "replication_provenance" in hit:
        out["replication_provenance"] = hit["replication_provenance"]
    return out


def local_vertex(store, chrom, hit, parts, review):
    low = hit["search"] == "rare_pair"
    builder = "rare_pair" if low else "local_combination"
    metadata = {"max_review_tier": "damage_recorded", "source_maps": [MARKER_MAP],
                "support": evidence(hit, review)}
    if low:
        recipe = hit["markers"]
        metadata["markers"] = recipe
        start, end = (m["cm"] for m in recipe)
        cols = [m["col"] for m in recipe]
        # One immutable block per marker lets shared evidence survive different pairings.
        blocks = []
        for m in recipe:
            digest = sha256(m["col"].to_bytes(8, "little")).hexdigest()
            block = content_id("blk", [builder, chrom, m["cm"], digest])
            store.add_block(EvidenceBlock(
                block_id=block, build="GRCh37", map_id=MARKER_MAP, chrom=chrom,
                start_cm=m["cm"], end_cm=m["cm"], n_markers=1, marker_digest=digest,
                source_release=store.metadata["source_release"],
                source_panel=store.metadata.get("source_panel", "merged_45panel_tarrega"),
                view_name="non_ibd_catalog", split_role="catalog",
                provenance={"column": m["col"], "bp": m["bp"], "max_review_tier": "damage_recorded"}))
            blocks.append(block)
        bids = tuple(blocks)
        alternatives = cols
    else:
        recipe = [p.vertex_id for p in parts]
        metadata["parts"] = recipe
        start, end = parts[0].start_cm, parts[-1].end_cm
        bids = tuple(b for p in parts for b in p.evidence_block_ids)
        alternatives = [p.competing_set_id for p in parts]
    digest = sha256(canonical_json(recipe).encode()).hexdigest()
    v = PatternVertex(
        vertex_id=content_id("vtx", [builder, chrom, digest, store.metadata["local_population"]["parent"]]),
        version=1, kind="observed_pair" if low else "compound_branch", builder=builder,
        fit_view="non_ibd_catalog", chrom=chrom, chroms=(chrom,), start_cm=start, end_cm=end,
        left_boundary_ci=None, right_boundary_ci=None, evidence_block_ids=bids,
        competing_set_id=content_id("cset", [builder, chrom, alternatives]),
        copy_resolution="unresolved_pseudohaploid", profile_digest=digest,
        n_fit_carriers=hit["joint"], eff_mass_fit=float(hit["joint"]), ll_gain=0.0,
        metadata=metadata)
    store.add_vertex(v)
    return v


def link(store, a, b, relation, composite):
    support = composite.metadata["support"]
    direct = relation == "local_cooccurrence"
    alt = "independent_within_strata" if direct else "unextended"
    store.add_edge(PatternEdge(
        edge_id=content_id("edg", [a.vertex_id, b.vertex_id, relation]),
        src_vertex_id=a.vertex_id, dst_vertex_id=b.vertex_id,
        relation=relation, builder="local_combination", view_name="non_ibd_catalog",
        split_role="catalog", evidence_block_ids=composite.evidence_block_ids,
        n_shared=support["joint"], eff_mass_joint=float(support["joint"]),
        effect_size=support["excess_fraction"] if direct else 0.,
        competing_alternatives=({"alt_id": alt},),
        metrics={"combination": composite.vertex_id, "status": support["status"],
                 **({"expected": support["expected"], "callable": support["callable"],
                     "z": support["z"]} if direct else {})}))


def add_hits(store, chrom, hits, review):
    rare = {}
    compounds = {}
    for hit in hits:
        if hit["search"] == "rare_pair":
            rare[hit["key"]] = local_vertex(store, chrom, hit, [], review).vertex_id
            continue
        path = tuple(rare.get(key, key) for key in hit["parts"])
        parts = [store.vertices[key] for key in path]
        v = local_vertex(store, chrom, hit, parts, review)
        compounds[path] = v
        if len(parts) == 2:
            link(store, parts[0], parts[1], "local_cooccurrence", v)
        for p in parts:
            link(store, v, p, "contains", v)
    for path, v in compounds.items():
        for shorter, rel in ((path[1:], "left_branch"), (path[:-1], "right_branch")):
            if shorter in compounds:
                link(store, compounds[shorter], v, rel, v)
    # Index exact evidence reuse. This structural relation makes no joint-carriage claim.
    sharing = defaultdict(list)
    for vid in rare.values():
        for bid in store.vertices[vid].evidence_block_ids:
            sharing[bid].append(vid)
    for bid, ids in sharing.items():
        for a, b in combinations(sorted(ids), 2):
            store.add_edge(PatternEdge(
                edge_id=content_id("edg", [a, b, "overlaps", bid]), src_vertex_id=a, dst_vertex_id=b,
                relation="overlaps", builder="rare_pair", view_name="non_ibd_catalog", split_role="catalog",
                evidence_block_ids=(bid,), n_shared=0, eff_mass_joint=0., effect_size=0.,
                metrics={"status": "shared_marker_only", "joint_carriage_tested": False}))
    return rare


def assemble(store, people, folder: Path, output: Path, seal, report):
    store.name = "atlas-catalog"
    store.metadata["review_policy"] = report["partition"]["review_policy"]
    review = report["totals"]["review"]
    store.metadata["local_population"] = {
        **report["pins"], "selection": "local-v1", "review": review,
        "nomination_digest": file_sha256(output / "seal.json"),
    }

    def columns():
        for chrom in sorted(seal):
            path = folder / f"observed-{chrom}.json"
            if file_sha256(path) != seal[chrom]["observed_sha256"]:
                raise ValueError("Changed nomination file")
            rare = add_hits(store, chrom, json.loads(path.read_text()), review)
            index = json.loads((folder / f"index-{chrom}.json").read_text())
            with (folder / f"{chrom}.bin").open("rb") as f:
                for keys in index:
                    size = 2 * (1 + len(keys)) * len(people)
                    yield [rare.get(key, key) for key in keys], f.read(size)
                if f.read(1):
                    raise ValueError("Trailing projection data")

    path = folder / "projections.zip"
    write_projections(path, [[row[5], row[6]] for row in people], columns())
    store.projections = Projections(path, store)
    return store.save(output / "store")["census"]
