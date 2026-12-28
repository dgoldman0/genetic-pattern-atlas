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
