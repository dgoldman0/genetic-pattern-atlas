"""Read-only verification and inspection CLI for schema: 1 Genetic Pattern Atlas stores.

Runs strictly on the Python 3.10+ standard library with zero side effects on store files.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

from .format import REVIEW_ORDER
from .store import AtlasStore, StoreInvariantError


def _cmd_verify(args: argparse.Namespace) -> int:
    store = AtlasStore.load(args.store, verify_digests=True, load_profiles=False)
    census = store.validate()
    if store.projections:
        census["projection_support"] = store.projections.audit()
    if args.json:
        print(json.dumps(census, indent=2, sort_keys=True))
    else:
        print(
            f"Verified schema:{census['schema']} store '{census['name']}': "
            f"{census['blocks']} blocks, {census['vertices']} vertices, "
            f"{census['incidences']} incidences ({census['incidences_supported']} supported), "
            f"{census['edges']} edges ({census['cross_scale_edges']} cross-scale)."
        )
        if store.projections:
            counts = census["projection_support"]
            print(f"Local observations include {counts['supported']} supported and "
                  f"{counts['unassessed']} unassessed projections.")
    return 0


def _cmd_find(args: argparse.Namespace) -> int:
    store = AtlasStore.load(
        args.store, verify_digests=not args.no_verify, load_profiles=False, load_incidences=False
    )
    hits = store.find_vertices(
        chrom=args.chrom,
        start_cm=args.start_cm,
        end_cm=args.end_cm,
        builder=args.builder,
        kind=args.kind,
        min_fit_carriers=args.min_fit_carriers,
        core_tier=args.core_tier,
        max_review_tier=args.max_review_tier,
        source_map=args.source_map,
        exclude_exploratory=args.exclude_exploratory,
        exclude_alt_map=args.exclude_alt_map,
        strict_standard=args.strict_standard,
    )
    if args.min_parts is not None:
        hits = [v for v in hits if len(v.metadata.get("parts", ())) >= args.min_parts]
    if args.limit:
        hits = hits[: args.limit]
    print("vertex_id\tbuilder\tkind\tchrom\tstart_cm\tend_cm\tn_fit\teff_mass\tcompeting_set")
    for v in hits:
        print(
            f"{v.vertex_id}\t{v.builder}\t{v.kind}\t{v.chrom if v.chrom is not None else '.'}\t"
            f"{v.start_cm if v.start_cm is not None else '.'}\t{v.end_cm if v.end_cm is not None else '.'}\t"
            f"{v.n_fit_carriers}\t{v.eff_mass_fit:.3f}\t{v.competing_set_id}"
        )
    return 0


def _cmd_inspect(args: argparse.Namespace) -> int:
    store = AtlasStore.load(
        args.store, verify_digests=not args.no_verify, load_profiles=False, load_incidences=False
    )
    if args.vertex not in store.vertices:
        raise StoreInvariantError(f"Unknown vertex_id {args.vertex}")
    v = store.vertices[args.vertex]
    comp = store.competing_vertices(args.vertex)
    edges = store.vertex_edges(args.vertex, relation=args.relation)
    payload = {
        "vertex": v.to_dict(),
        "evidence_blocks": [store.blocks[bid].to_dict() for bid in v.evidence_block_ids if bid in store.blocks],
        "competing_vertices": [c.vertex_id for c in comp],
        "edges": [e.to_dict() for e in edges[: args.limit]],
        "total_edges": len(edges),
    }
    if args.supplement is not None:
        from .supplements import SupplementCatalog

        supp = SupplementCatalog.open(args.store, args.supplement)
        payload["supplement"] = supp.for_vertex(store, args.vertex)
    print(json.dumps(payload, indent=2, sort_keys=True))
    return 0


def _cmd_person(args: argparse.Namespace) -> int:
    store = AtlasStore.load(args.store, verify_digests=not args.no_verify, load_profiles=False)
    incs = store.person_incidences(args.person_id, supported_only=not args.include_unsupported)
    if args.limit:
        incs = incs[: args.limit]
    print("person_id\tsplit_role\tvertex_id\tbuilder\tkind\tllr\tposterior_any\tn_obs\tsupported\trelation_class")
    for inc in incs:
        v = store.vertices[inc.vertex_id]
        p_str = f"{inc.posterior_any:.4f}" if inc.posterior_any is not None else "."
        print(
            f"{inc.person_id}\t{inc.split_role}\t{inc.vertex_id}\t{v.builder}\t{v.kind}\t"
            f"{inc.llr:.4f}\t{p_str}\t{inc.n_obs_markers}\t{int(inc.supported)}\t{inc.relation_class}"
        )
    return 0


def _cmd_observations(args: argparse.Namespace) -> int:
    store = AtlasStore.load(args.store, load_incidences=False)
    if not store.projections:
        raise StoreInvariantError("This store has no local projections")
    if args.vertex not in store.vertices:
        raise StoreInvariantError("Unknown vertex")
    if args.person_id and args.person_id not in store.projections.roles:
        raise StoreInvariantError("Unknown person")
    emitted = 0
    for row in store.projections.observations(args.vertex):
        if args.role and row["split_role"] != args.role:
            continue
        if args.person_id and row["person_id"] != args.person_id:
            continue
        if not (args.all or args.person_id or row["match"]):
            continue
        print(json.dumps(row, sort_keys=True))
        emitted += 1
        if args.limit and emitted >= args.limit:
            break
    return 0


def _cmd_history(args: argparse.Namespace) -> int:
    from .history import Catalog, HistoryGraph

    graph = HistoryGraph.load(args.graph, Catalog.open(args.store), sources=args.sources)
    if args.pair:
        from .research.biographies import pair_history
        if not args.pattern or args.scenario:
            raise ValueError("--pair requires --pattern and cannot select a scenario")
        result = pair_history(graph, args.pattern, args.pair, args.context)
    elif args.node:
        if not args.context or not args.scenario:
            raise ValueError("Tracing a node requires --context and --scenario")
        scenario = graph.scenarios[args.context, args.scenario]
        if not any(args.node in e.before + e.after for e in scenario.events):
            raise ValueError("Node does not occur in this scenario")
        result = {
            "node": args.node, "context": args.context, "scenario": args.scenario,
            "ancestors": scenario.relatives(args.node, ancestors=True),
            "descendants": scenario.relatives(args.node),
            "shape": scenario.shape(),
        }
    elif args.scenario:
        raise ValueError("--scenario requires --node")
    elif args.pattern or args.context or args.vertex or args.member:
        result = graph.inspect(pattern=args.pattern, vertex=args.vertex,
                               member=args.member, context=args.context)
    else:
        result = graph.census()
    print(json.dumps(result, sort_keys=True, indent=2))
    return 0


def _cmd_cores(args: argparse.Namespace) -> int:
    from .cores import CoreCatalog
    from .history import Catalog

    if args.evidence and not args.id:
        raise ValueError("Select a core or pair with --id for detailed evidence")
    if args.diploid and not args.id:
        raise ValueError("Select a definition with --id for diploid observations")
    if args.id and (args.novel or args.phased or args.start_bp is not None or args.end_bp is not None):
        raise ValueError("Range and support filters apply to the list. Remove them for --id")
    if (args.start_bp is not None or args.end_bp is not None) and args.chrom is None:
        raise ValueError("A physical interval requires --chrom")
    if args.start_bp is not None and args.end_bp is not None and args.start_bp > args.end_bp:
        raise ValueError("Reversed physical interval")
    survey = CoreCatalog(Catalog.open(args.store), args.report)
    if args.id:
        result = survey.inspect(args.id, args.evidence, chrom=args.chrom, diploid=args.diploid)
        print(json.dumps(result, sort_keys=True, indent=2))
        return 0
    print("core\tchrom\tstart_bp\tend_bp\tsequence\tnovel\tphase\tstrict_calls\texact_observations")
    for key, r in survey.find(chrom=args.chrom, start=args.start_bp, end=args.end_bp,
                              novel=args.novel, phased=args.phased):
        print(key, r["chrom"], r["positions"][0], r["positions"][-1], r["sequence"],
              int(r["novel"]), "NA" if r["phase"] is None else int(r["phase"]),
              r["strict_calls"], r["exact_observations"], sep="\t")
    return 0


def _cmd_supplement(args: argparse.Namespace) -> int:
    from .supplements import SupplementCatalog

    if (args.start_bp is not None or args.end_bp is not None) and args.chrom is None:
        raise ValueError("A physical interval requires --chrom")
    if args.start_bp is not None and args.end_bp is not None and args.start_bp > args.end_bp:
        raise ValueError("Reversed physical interval")

    supp = SupplementCatalog.open(args.store, args.supplement)
    if args.census:
        print(json.dumps(supp.census(), indent=2, sort_keys=True))
        return 0

    anns = (
        supp.find_annotations(
            target_id=args.target_id,
            annotation_id=args.id,
            target_kind=args.target_kind,
            category=args.category,
            chrom=args.chrom,
            start_bp=args.start_bp,
            end_bp=args.end_bp,
        )
        if args.section in ("all", "annotations")
        else []
    )
    comps = (
        supp.find_companion(
            pattern_id=args.id,
            category=args.category,
            chrom=args.chrom,
            start_bp=args.start_bp,
            end_bp=args.end_bp,
            novel_only=args.novel,
        )
        if args.section in ("all", "companion")
        else []
    )
    if args.limit:
        anns = anns[: args.limit]
        comps = comps[: args.limit]

    if args.json:
        print(
            json.dumps(
                {
                    "census": supp.census(),
                    "annotations": anns,
                    "companion_patterns": comps,
                },
                indent=2,
                sort_keys=True,
            )
        )
        return 0

    if anns:
        print("section\tid\ttarget_kind\ttarget_id\tchrom\tstart_bp\tend_bp\tcategory")
        for r in anns:
            print("annotation", r["annotation_id"], r["target_kind"], r["target_id"],
                  r["chrom"], r["start_bp"], r["end_bp"], r["category"], sep="\t")
    if comps:
        print("section\tpattern_id\tchrom\tstart_bp\tend_bp\tcategory\tnovel_vs_catalog")
        for r in comps:
            print("companion", r["pattern_id"], r["chrom"], r["start_bp"], r["end_bp"],
                  r["category"], int(bool(r.get("novel_vs_catalog", False))), sep="\t")
    if not anns and not comps:
        print(json.dumps(supp.census(), indent=2, sort_keys=True))
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="pattern-atlas", description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)

    p_ver = sub.add_parser("verify", help="Verify manifest digests and all store invariants")
    p_ver.add_argument("store", type=Path)
    p_ver.add_argument("--json", action="store_true", help="Print full census as JSON")
    p_ver.set_defaults(func=_cmd_verify)

    p_find = sub.add_parser("find", help="Search pattern vertices by locus, builder, or kind")
    p_find.add_argument("store", type=Path)
    p_find.add_argument("--chrom", type=int)
    p_find.add_argument("--start-cm", type=float)
    p_find.add_argument("--end-cm", type=float)
    p_find.add_argument("--builder")
    p_find.add_argument("--kind")
    p_find.add_argument("--min-parts", type=int, help="Minimum number of ordered components")
    p_find.add_argument("--min-fit-carriers", type=int)
    p_find.add_argument("--core-tier", choices=("multi_ge3", "pair_2"))
    p_find.add_argument("--max-review-tier", choices=REVIEW_ORDER)
    p_find.add_argument("--source-map")
    p_find.add_argument("--exclude-exploratory", action="store_true")
    p_find.add_argument("--exclude-alt-map", action="store_true")
    p_find.add_argument("--strict-standard", action="store_true", help="Filter to >=3 contributors, max review pass, standard map, non-exploratory")
    p_find.add_argument("--limit", type=int, default=50)
    p_find.add_argument("--no-verify", action="store_true")
    p_find.set_defaults(func=_cmd_find)

    p_ins = sub.add_parser("inspect", help="Inspect a vertex, its competing copies, and incident edges")
    p_ins.add_argument("store", type=Path)
    p_ins.add_argument("--vertex", required=True)
    p_ins.add_argument("--relation")
    p_ins.add_argument("--supplement", type=Path, help="Optional manifest-pinned external supplement JSON")
    p_ins.add_argument("--limit", type=int, default=25)
    p_ins.add_argument("--no-verify", action="store_true")
    p_ins.set_defaults(func=_cmd_inspect)

    p_per = sub.add_parser("person", help="List long-core incidences for a biological person (master_id)")
    p_per.add_argument("store", type=Path)
    p_per.add_argument("--person-id", required=True)
    p_per.add_argument("--include-unsupported", action="store_true")
    p_per.add_argument("--limit", type=int, default=50)
    p_per.add_argument("--no-verify", action="store_true")
    p_per.set_defaults(func=_cmd_person)

    p_obs = sub.add_parser("observations", help="Read local support and missing data for a pattern")
    p_obs.add_argument("store", type=Path)
    p_obs.add_argument("--vertex", required=True)
    p_obs.add_argument("--person-id", help="Include this person's result even when unsupported")
    p_obs.add_argument("--role", choices=("catalog", "fit", "reference"))
    p_obs.add_argument("--all", action="store_true", help="Include nonmatches and abstentions")
    p_obs.add_argument("--limit", type=int, default=25, help="Maximum rows (0 for all)")
    p_obs.set_defaults(func=_cmd_observations)

    history = sub.add_parser("history", help="Verify a companion graph and query pattern histories")
    history.add_argument("store", type=Path)
    history.add_argument("graph", type=Path, help="Companion directory")
    history.add_argument("--sources", type=Path, help="Also verify the original report files")
    history.add_argument("--context", help="Limit results to one analysis")
    history.add_argument("--pair", type=int, nargs=2, metavar=("CHR_A", "CHR_B"),
                         help="With --pattern, compare joint family evidence and association tests over time")
    target = history.add_mutually_exclusive_group()
    target.add_argument("--pattern", help="Show the timeline and links of a composite pattern")
    target.add_argument("--vertex", help="Find timelines referring to a catalog vertex")
    target.add_argument("--member", help="Find timelines using an exact constituent state")
    target.add_argument("--node", help="Trace proposed ancestry of a dated node in one scenario")
    history.add_argument("--scenario", help="Name of one alternative network for --node")
    history.set_defaults(func=_cmd_history)
    cores = sub.add_parser("cores", help="Query the ancient predictive mini-Y supplement")
    cores.add_argument("store", type=Path)
    cores.add_argument("report", type=Path, help="Path to mini_y_survey.json")
    cores.add_argument("--chrom", type=int, choices=range(1, 23))
    cores.add_argument("--start-bp", type=int)
    cores.add_argument("--end-bp", type=int)
    cores.add_argument("--novel", action="store_true", help="Exclude subsets of previously fitted grids")
    cores.add_argument("--phased", action="store_true", help="Require independent modern linkage")
    cores.add_argument("--id", help="Inspect a core or an original two-marker component")
    cores.add_argument("--evidence", type=Path, help="Read extension tests or local trees. Add --chrom for unlisted candidates")
    cores.add_argument("--diploid", type=Path, help="Read direct bounds, inferred copies and oriented tag evidence")
    cores.set_defaults(func=_cmd_cores)

    supp = sub.add_parser("supplement", help="Verify and query a manifest-pinned external annotation supplement")
    supp.add_argument("store", type=Path)
    supp.add_argument("supplement", type=Path, help="Path to a supplement_schema: 1 JSON file")
    supp.add_argument("--section", choices=("all", "annotations", "companion"), default="all")
    supp.add_argument("--census", action="store_true", help="Print supplement summary counts as JSON")
    supp.add_argument("--id", help="Exact annotation_id or companion pattern_id")
    supp.add_argument("--target-id", help="Filter annotations by target_id (vertex, cluster, or core ID)")
    supp.add_argument("--target-kind", choices=("vertex", "rare_cluster", "mini_y_core", "interval"))
    supp.add_argument("--category", help="Filter by external category label")
    supp.add_argument("--chrom", type=int, choices=range(1, 23))
    supp.add_argument("--start-bp", type=int)
    supp.add_argument("--end-bp", type=int)
    supp.add_argument("--novel", action="store_true", help="Restrict companion patterns to novel_vs_catalog")
    supp.add_argument("--limit", type=int, default=50, help="Maximum rows per section (0 for all)")
    supp.add_argument("--json", action="store_true", help="Emit JSON output")
    supp.set_defaults(func=_cmd_supplement)
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        return int(args.func(args))
    except (OSError, ValueError, KeyError, StoreInvariantError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
