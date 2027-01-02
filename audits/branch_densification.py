"""Stage D: Genome-wide native-map TV and Stage-C-calibrated partial-UDG transition densification
across all 71 Akbari-replicated Tier 2B branched loci.

See BRANCH_DENSIFICATION_DESIGN.md. Uses only the 3-way split of the 4,909 Akbari test reps
(Roles 0 and 1 discover independently; Role 2 evaluates). Zero Akbari reserve groups are accessed.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
import gzip
from hashlib import sha256
import io
import json
import multiprocessing
import os
from pathlib import Path
import platform
import time

import numpy as np
import scipy

from pattern_atlas.adapters.discovery import (
    file_sha256,
    load_packed_panel,
    read_tsv,
    toolkit_versions,
    unpack_dosage,
)
from pattern_atlas.builders.inputs import VERSIONS
from pattern_atlas.models import branch_configurations as bc
from pattern_atlas.models.baselines import fit_loco_pca_suite
from pattern_atlas.models.branch_history import Predictor, hypotheses
from pattern_atlas.models.linked_cores import holm, shuffle_rows
from pattern_atlas.models.sampling import deterministic_seed
from pattern_atlas.models.short_ld import single_draws
from pattern_atlas.research import akbari as ak_lib
from pattern_atlas.research.akbari import canonical, check, verify
from pattern_atlas.research.chromosomes import reference_markers
from pattern_atlas.research.cohorts import classify_assay
from pattern_atlas.research.core_inputs import representatives
from pattern_atlas.research.inputs import catalog_pins, load_catalog

HERE = Path(__file__).resolve().parent
DESIGN_PIN = "cec889404b02eddb409c6685bedfda0624765c51ddd375a522782c82edfc1b99"
INTAKE_PIN = "f180b64764f96ba637d90f2ecbd3f563f2133bd144721aea4e12047e0f51ee02"
AKBARI_PEOPLE_PIN = "f6a1a6824b78c6d5404759ac43cac09df230d538eda43476e215d8e7247e2331"
PARTITION_PIN = "b2bfe54e85d154800983709d486e66333bd9dac5632a48207df31d220f0e0bd7"
SURVEY_PIN = "e473e0b0e98e00b484f8cdf54d0f1e5d236eb8f966a437ca47344068f0a9980a"

TV_PAIRS = frozenset({b"AC", b"AT", b"CA", b"CG", b"GC", b"GT", b"TA", b"TG"})
PAL_PAIRS = frozenset({b"AT", b"TA", b"CG", b"GC"})
PREV5_ANCHORS = {1: 198351821, 7: 12128599, 10: 26333859, 11: 83837260, 16: 51751492}
SHUFFLE_REPEATS = 5
ALPHA_ARM = 0.025

STATE: dict = {}


def _rng(*keys):
    return np.random.default_rng(deterministic_seed("|".join(map(str, ("densify", *keys)))))


def _native_rows(path: Path, rows: list[int], cols: list[int], total_ind: int) -> np.ndarray:
    """Read (len(cols), len(rows)) single draws {-1, 0, 1} from packed TGENO."""
    width = 308254
    check(path.stat().st_size == 48 + total_ind * width, "Unexpected TGENO.geno dimensions")
    mat = np.memmap(path, mode="r", dtype=np.uint8, offset=48, shape=(total_ind, width))
    ix = np.asarray(cols, dtype=np.int64)
    y = (mat[np.ix_(rows, ix >> 2)] >> (6 - 2 * (ix & 3)).astype(np.uint8)) & 3
    check(not (y == 1).any(), "Heterozygous call in capture TGENO")
    return single_draws(y).T  # (M, N)


def _shared_all_key_to_col(hist_map: Path) -> dict[tuple[bytes, bytes, bytes, bytes, bytes], int]:
    out = {}
    with hist_map.open("rb") as f:
        for i, line in enumerate(f):
            sid, cs, _, bp, a, b = line.split()
            if 1 <= int(cs) <= 22:
                out[(sid, cs, bp, a, b)] = i
    return out


def _collect_loci(ledger_path: Path, ann_path: Path, shared_tv_cols: set[int]) -> list[dict]:
    ab_full = {r["id"]: r for r in read_tsv(HERE / "akbari_branches.tsv")}
    ab_part = {r["id"]: r for r in read_tsv(HERE / "akbari_partial_branches.tsv")}
    ann = json.loads(ann_path.read_bytes())
    ann_map = {r["id"]: r for tier in ann["tier2b_catalog"].values() for r in tier}

    with gzip.open(ledger_path) as f:
        led = json.loads(f.read())
    union = {}
    for dname in ("AB|real", "BA|real"):
        for tier in ("tier2b_clear", "coldspot_t2b"):
            for r in led[dname][tier]:
                union.setdefault(r["id"], r)

    passing_defs = []
    for rid, r in sorted(union.items()):
        src = ab_full.get(rid) or ab_part.get(rid)
        if src is None:
            continue
        pp = src["prediction_pass"] == "1"
        cp = src["competition_pass"] == "1"
        if not (pp or cp):
            continue
        cols_all = r["core_cols"] + r["ext_a_cols"] + r["ext_b_cols"]
        st_all = r["core_states"] + r["ext_a_states"] + r["ext_b_states"]
        bp_all = r["core_bp"] + r["ext_a_bp"] + r["ext_b_bp"]
        mc, ma = len(r["core_cols"]), len(r["ext_a_cols"])
        keep = [i for i, c in enumerate(cols_all) if c in shared_tv_cols]
        mc_s = sum(1 for i in keep if i < mc)
        ma_s = sum(1 for i in keep if mc <= i < mc + ma)
        mb_s = sum(1 for i in keep if i >= mc + ma)
        check(mc_s >= 1 and ma_s >= 1 and mb_s >= 1, f"Missing branch on {rid}")
        passing_defs.append({
            "id": rid,
            "chrom": int(r["chrom"]),
            "start_bp": int(r["span_bp"][0]),
            "end_bp": int(r["span_bp"][1]),
            "coldspot": bool(r["flag"]),
            "source": "full_36" if rid in ab_full else "partial_172",
            "pred_pass": pp,
            "comp_pass": cp,
            "phase3_aligned": bool(ann_map[rid]["phase"].get("partial_aligned")),
            "diploid_both": bool(
                ann_map[rid]["diploid_real"]["branch_a"]["certain_rep97"] > 0
                and ann_map[rid]["diploid_real"]["branch_b"]["certain_rep97"] > 0
            ),
            "shared_cols": [cols_all[i] for i in keep],
            "shared_bp": [bp_all[i] for i in keep],
            "shared_states": [st_all[i] for i in keep],
            "shared_counts": [mc_s, ma_s, mb_s],
        })

    # Merge overlapping passing definitions into distinct physical loci
    passing_defs.sort(key=lambda d: (d["chrom"], d["start_bp"], d["end_bp"], d["id"]))
    loci: list[dict] = []
    for d in passing_defs:
        c, s, e = d["chrom"], d["start_bp"], d["end_bp"]
        if loci and loci[-1]["chrom"] == c and s <= loci[-1]["end_bp"]:
            loci[-1]["end_bp"] = max(loci[-1]["end_bp"], e)
            loci[-1]["defs"].append(d)
        else:
            loci.append({"chrom": c, "start_bp": s, "end_bp": e, "defs": [d]})

    for i, loc in enumerate(loci):
        c, s, e = loc["chrom"], loc["start_bp"], loc["end_bp"]
        loc["locus_id"] = f"loc_{i+1:02d}_c{c:02d}_{s}"
        loc["in_prev5"] = bool(c in PREV5_ANCHORS and s <= PREV5_ANCHORS[c] <= e)
        loc["any_both"] = any(d["pred_pass"] and d["comp_pass"] for d in loc["defs"])
        loc["any_pred"] = any(d["pred_pass"] for d in loc["defs"])
        loc["any_comp"] = any(d["comp_pass"] for d in loc["defs"])
        loc["any_coldspot"] = any(d["coldspot"] for d in loc["defs"])
        loc["any_phase3"] = any(d["phase3_aligned"] for d in loc["defs"])
        loc["any_diploid_both"] = any(d["diploid_both"] for d in loc["defs"])
        loc["def_bps"] = sorted({p for d in loc["defs"] for p in d["shared_bp"]})
    return loci


def _process_chrom(chrom: int) -> dict:
    """Nominate (Roles 0 & 1) and evaluate (Role 2) native TV and partial-UDG Ti markers on one chrom."""
    s = STATE
    loci = s["loci_by_chrom"][chrom]
    cands = s["cands_by_chrom"][chrom]
    if not loci or not cands:
        return {"chrom": chrom, "tv_tests": [], "ti_tests": [], "tv_shuf": [[] for _ in range(SHUFFLE_REPEATS)],
                "ti_shuf": [[] for _ in range(SHUFFLE_REPEATS)], "cand_counts": {"tv": 0, "ti": 0}}

    # Reference frequencies & minor orientation for defining markers
    data = s["data"]
    ref_mks = {
        m.col: m
        for m in reference_markers(data.packed, s["reference"], data.tv[chrom], data.positions, data.regions)
        if m.maf < 0.25
    }

    # Matched-stratum assignment on Akbari test reps and historical 45-panel Atlas reps
    ak_g, ak_absent = ak_lib.strata(s["ak_packed"], s["test_rows"], s["axes"][chrom], s["test_assay"])
    atlas_g, atlas_absent = ak_lib.strata(data.packed, s["old_rows"], s["axes"][chrom], s["old_assay"])
    roles = s["roles"]  # 0, 1, 2 for the 4,909 test reps
    partial_mask = s["partial_mask"]  # True iff udg == "partial" and tv_only_guard == "0"

    # Unpack defining markers + candidate markers directly from native TGENO
    cand_by_bp = {m["bp"]: m for m in cands}
    for loc in loci:
        for d in loc["defs"]:
            for bp, sc in zip(d["shared_bp"], d["shared_cols"], strict=True):
                check(bp in cand_by_bp, f"Defining bp {bp} missing from native map on chr{chrom}")
                check(cand_by_bp[bp]["shared_col"] == sc, f"Defining shared_col mismatch at {bp} on chr{chrom}")

    all_bps = sorted(cand_by_bp)
    native_cols = [cand_by_bp[p]["native"] for p in all_bps]
    calls_mat = _native_rows(s["native_geno"], s["native_src_rows"], native_cols, s["native_total_ind"])
    if ak_absent.any():
        calls_mat[:, ak_absent] = -1
    bp_to_row = {p: i for i, p in enumerate(all_bps)}

    # Historical 45-panel Atlas single draws on all shared markers (defining + shared TV/Ti candidates)
    shared_bps = [p for p in all_bps if cand_by_bp[p]["shared_col"] is not None]
    shared_hist_cols = [cand_by_bp[p]["shared_col"] for p in shared_bps]
    old_mat = single_draws(unpack_dosage(data.packed, s["old_rows"], shared_hist_cols)).T
    if atlas_absent.any():
        old_mat[:, atlas_absent] = -1
    old_by_bp = {p: old_mat[i] for i, p in enumerate(shared_bps)}

    # Build frozen Predictors per definition
    def_models = {}
    for loc in loci:
        for d in loc["defs"]:
            mc_s, ma_s, mb_s = d["shared_counts"]
            names, states = hypotheses(mc_s, ma_s, mb_s)
            check(names[1] == "A" and names[2] == "B", "Unexpected hypothesis order")
            cols_s = d["shared_cols"]
            st_s = np.array(d["shared_states"], dtype=bool)
            mafs = np.array([ref_mks[c].maf for c in cols_s], dtype=np.float64)
            minors = np.array([ref_mks[c].minor_draw for c in cols_s], dtype=np.int8)
            # In native TGENO / single_draws: draw 1 == first assay allele
            first_match = np.array([int(minors[i] == int(st_s[i])) for i in range(len(cols_s))], dtype=np.int8)
            bg = np.where(st_s, mafs, 1.0 - mafs)
            pred = Predictor(d["shared_bp"], mc_s, states, bg)
            def_models[d["id"]] = {
                "def": d,
                "bp": d["shared_bp"],
                "first": first_match,
                "model": pred,
            }

    def run_arm(is_tv_arm: bool) -> tuple[list[dict], list[list[dict]]]:
        """Run discovery (Roles 0 & 1) + evaluation (Role 2) on real + SHUFFLE_REPEATS shuffles."""
        arm_mask = np.ones(len(roles), dtype=bool) if is_tv_arm else partial_mask
        arm_tag = "tv" if is_tv_arm else "ti"

        # Pre-index role masks and unshuffled defining-marker views
        r_masks = {r: (roles == r) & arm_mask for r in (0, 1, 2)}
        r_groups = {r: ak_g[r_masks[r]] for r in (0, 1, 2)}
        r_real_mats = {r: calls_mat[:, r_masks[r]] for r in (0, 1, 2)}

        # Precompute per-locus candidate lists (exclude defining markers of that locus)
        locus_targets: list[tuple[dict, list[int]]] = []
        for loc in loci:
            def_set = set(loc["def_bps"])
            t_bps = [
                p for p in all_bps
                if (loc["start_bp"] - 100_000 <= p <= loc["end_bp"] + 100_000)
                and (cand_by_bp[p]["is_tv"] == is_tv_arm)
                and (p not in def_set)
            ]
            locus_targets.append((loc, t_bps))

        # Helper to compute contrasts P(A|vis) - P(B|vis) hiding nearest defining site
        def get_contrasts(dm: dict, raw_getter, target_bps: list[int]):
            bps = dm["bp"]
            raw = np.array([raw_getter(p) for p in bps])
            ori = np.where(raw < 0, -1, (raw == dm["first"][:, None]).astype(np.int8))
            cache = {}
            out = {}
            for tp in target_bps:
                nb = min(bps, key=lambda q: (abs(tp - q), q))
                if nb not in cache:
                    vis = [i for i, q in enumerate(bps) if q != nb]
                    prob = dm["model"].carriers(ori, vis)
                    sig = prob[:, 1] - prob[:, 2]
                    sig[(ori[vis] < 0).all(axis=0)] = np.nan
                    cache[nb] = sig
                out[tp] = (nb, cache[nb])
            return out

        # Precompute real defining-marker contrasts ONCE for Roles 0 & 1 (kept intact in shuffles)
        c0_cache = {}
        c1_cache = {}
        for loc, t_bps in locus_targets:
            if not t_bps:
                continue
            for d in loc["defs"]:
                dm = def_models[d["id"]]
                c0_cache[(loc["locus_id"], d["id"])] = get_contrasts(dm, lambda p: r_real_mats[0][bp_to_row[p]], t_bps)
                c1_cache[(loc["locus_id"], d["id"])] = get_contrasts(dm, lambda p: r_real_mats[1][bp_to_row[p]], t_bps)

        def run_trial(trial: int) -> list[dict]:
            cand_mats = {}
            for r in (0, 1, 2):
                if trial == 0:
                    cand_mats[r] = r_real_mats[r]
                else:
                    # Permute candidate targets within roles and strata while keeping defining contrasts intact
                    cand_mats[r] = shuffle_rows(_rng(arm_tag, chrom, trial, r), r_real_mats[r], r_groups[r])

            # Nomination per (locus, candidate bp) across Roles 0 & 1
            nominated = []
            for loc, t_bps in locus_targets:
                if not t_bps:
                    continue
                best_for_tp: dict[int, tuple] = {}
                for d in loc["defs"]:
                    c0 = c0_cache[(loc["locus_id"], d["id"])]
                    c1 = c1_cache[(loc["locus_id"], d["id"])]
                    for tp in t_bps:
                        row_i = bp_to_row[tp]
                        nb, x0 = c0[tp]
                        _, x1 = c1[tp]
                        s0, _ = bc.association(x0, cand_mats[0][row_i], r_groups[0])
                        s1, _ = bc.association(x1, cand_mats[1][row_i], r_groups[1])
                        z0, z1 = s0["z"], s1["z"]
                        if z0 is not None and z1 is not None and z0 * z1 > 0 and min(abs(z0), abs(z1)) >= 3.0:
                            score = min(abs(z0), abs(z1))
                            cand_key = (-score, d["id"])
                            if tp not in best_for_tp or cand_key < best_for_tp[tp][0]:
                                best_for_tp[tp] = (cand_key, d["id"], 1 if z0 > 0 else -1, nb, z0, z1, s0["n"], s1["n"])

                if not best_for_tp:
                    continue
                by_def: dict[str, list[tuple]] = defaultdict(list)
                for tp, info in sorted(best_for_tp.items()):
                    by_def[info[1]].append((tp, info))

                for def_id, items in sorted(by_def.items()):
                    dm = def_models[def_id]
                    tps_d = [tp for tp, _ in items]
                    c2 = get_contrasts(dm, lambda p: r_real_mats[2][bp_to_row[p]], tps_d)
                    c_old = (
                        get_contrasts(dm, lambda p: old_by_bp[p], [tp for tp in tps_d if tp in old_by_bp])
                        if trial == 0
                        else {}
                    )
                    for tp, info in items:
                        _, _, sign, nb, z0, z1, n0, n1 = info
                        _, x2 = c2[tp]
                        s2, sample = bc.association(x2, cand_mats[2][bp_to_row[tp]], r_groups[2])
                        hits = None
                        p_sp = 1.0
                        z2_exact = None
                        if s2["z"] is not None:
                            p_sp, z2_exact = bc.skovgaard_permutation_p(sample, sign)
                            hits = bc.permutation_p(sample, sign, _rng("perm", arm_tag, chrom, trial, loc["locus_id"], tp), trials=9999)
                        p_perm = 1.0 if hits is None else (hits + 1) / 10000.0
                        atlas_z = None
                        atlas_n = None
                        if trial == 0 and tp in c_old:
                            _, x_old = c_old[tp]
                            s_old, _ = bc.association(x_old, old_by_bp[tp], atlas_g)
                            atlas_z = round(float(s_old["z"]), 4) if s_old["z"] is not None else None
                            atlas_n = int(s_old["n"])
                        mk = cand_by_bp[tp]
                        side = "left" if tp < loc["start_bp"] else ("right" if tp > loc["end_bp"] else "inside")
                        nominated.append({
                            "locus_id": loc["locus_id"],
                            "chrom": chrom,
                            "in_prev5": loc["in_prev5"],
                            "bp": tp,
                            "marker": mk["marker"],
                            "alleles": mk["alleles"],
                            "is_tv": mk["is_tv"],
                            "shared_1240k": mk["shared_col"] is not None,
                            "non_palindromic": mk["non_pal"],
                            "side": side,
                            "def_id": def_id,
                            "hidden_bp": nb,
                            "sign": sign,
                            "z0": round(float(z0), 4),
                            "z1": round(float(z1), 4),
                            "z2": round(float(s2["z"]), 4) if s2["z"] is not None else None,
                            "z2_exact": round(float(z2_exact), 4) if z2_exact is not None else None,
                            "atlas_z": atlas_z,
                            "atlas_n": atlas_n,
                            "n0": n0, "n1": n1, "n2": s2["n"],
                            "first2": s2["first"],
                            "hits": hits,
                            "p_perm": float(p_perm),
                            "p_sp": float(p_sp),
                        })
            return nominated

        real_rows = run_trial(0)
        shuf_rows = [run_trial(t) for t in range(1, SHUFFLE_REPEATS + 1)]
        return real_rows, shuf_rows

    tv_real, tv_shuf = run_arm(True)
    ti_real, ti_shuf = run_arm(False)

    # Count total candidate markers across loci on this chrom (unique bp per locus)
    n_tv_cands = sum(
        1 for loc in loci for p in all_bps
        if (loc["start_bp"] - 100_000 <= p <= loc["end_bp"] + 100_000)
        and cand_by_bp[p]["is_tv"] and p not in loc["def_bps"]
    )
    n_ti_cands = sum(
        1 for loc in loci for p in all_bps
        if (loc["start_bp"] - 100_000 <= p <= loc["end_bp"] + 100_000)
        and (not cand_by_bp[p]["is_tv"]) and p not in loc["def_bps"]
    )
    return {
        "chrom": chrom,
        "tv_tests": tv_real,
        "ti_tests": ti_real,
        "tv_shuf": tv_shuf,
        "ti_shuf": ti_shuf,
        "cand_counts": {"tv": n_tv_cands, "ti": n_ti_cands},
    }


def _apply_holm(rows: list[dict], alpha: float) -> int:
    if not rows:
        return 0
    adjs = holm([r["p_sp"] for r in rows])
    require_zero_hits = len(rows) > int(alpha * 10000)
    passed = 0
    for r, q in zip(rows, adjs, strict=True):
        r["holm_sp"] = float(q)
        perm_ok = r["hits"] is not None and (r["hits"] == 0 if require_zero_hits else r["p_perm"] <= alpha)
        r["passed"] = bool(q <= alpha and perm_ok)
        passed += int(r["passed"])
    return passed


def run(args: argparse.Namespace) -> None:
    started = time.monotonic()
    check(os.environ.get("OPENBLAS_NUM_THREADS") == "1", "Set OPENBLAS_NUM_THREADS=1")
    check(2 <= args.workers <= 16, "Choose 2..16 workers")
    versions = toolkit_versions()
    check(versions == VERSIONS, f"Toolkit version mismatch: {versions}")
    verify(HERE / "BRANCH_DENSIFICATION_DESIGN.md", DESIGN_PIN)
    verify(HERE / "mini_y_families.json", SURVEY_PIN)
    verify(args.source / "checksums.tsv", INTAKE_PIN)
    for item in read_tsv(args.source / "checksums.tsv"):
        verify(args.source / "outputs" / item["file"], item["sha256"])
    verify(args.partition, PARTITION_PIN)
    people_path = args.akbari_release_dir / "context" / "akbari" / "people.tsv"
    verify(people_path, AKBARI_PEOPLE_PIN)

    inputs = {r["name"]: r for r in read_tsv(args.source / "outputs" / "inputs.tsv")}
    for name, path in (("TGENO.geno", args.native_geno), ("TGENO.ind", args.native_ind), ("TGENO.snp", args.native_map)):
        verify(path, inputs[name]["sha256"])
        check(path.stat().st_size == int(inputs[name]["bytes"]), f"Size mismatch {name}")

    args.out.mkdir(parents=True, exist_ok=False)

    # 1. Load catalog, shared map, and all 71 Akbari-replicated Tier 2B loci
    data = load_catalog(args.store, args.panel_dir, args.release_dir)
    shared_tv = ak_lib.shared(args.native_map, args.panel_dir / "markers.snp")
    shared_all = _shared_all_key_to_col(args.panel_dir / "markers.snp")
    loci = _collect_loci(args.ledger, args.annotation, set(shared_tv))
    check(len(loci) == 71, f"Expected 71 merged replicated loci, got {len(loci)}")
    loci_by_chrom: dict[int, list[dict]] = defaultdict(list)
    for loc in loci:
        loci_by_chrom[loc["chrom"]].append(loc)
    active_chroms = sorted(loci_by_chrom)

    # Scan native TGENO.snp ONCE to gather all TV + Ti markers within +/-100 kb of the 71 loci
    cands_by_chrom: dict[int, list[dict]] = defaultdict(list)
    seen_bp: dict[int, set[int]] = defaultdict(set)
    with args.native_map.open("rb") as f:
        for i, line in enumerate(f):
            sid, cs, _, bps, a, b = line.split()
            c = int(cs)
            if c not in loci_by_chrom:
                continue
            bp = int(bps)
            if any(loc["start_bp"] - 100_000 <= bp <= loc["end_bp"] + 100_000 for loc in loci_by_chrom[c]):
                if bp in seen_bp[c]:
                    continue
                seen_bp[c].add(bp)
                ab = a + b
                is_tv = ab in TV_PAIRS
                cands_by_chrom[c].append({
                    "native": i,
                    "bp": bp,
                    "marker": sid.decode(),
                    "alleles": ab.decode(),
                    "is_tv": is_tv,
                    "non_pal": ab not in PAL_PAIRS,
                    "shared_col": shared_all.get((sid, cs, bps, a, b)),
                })

    # 2. Load Akbari test reps (4,909), deterministic 3-way roles, and Stage C partial-UDG mask
    bundle_pins = {r["name"]: r for r in read_tsv(args.source / "outputs" / "bundle.tsv")}
    ak_packed, ak_roster, _ = load_packed_panel(args.capture_panel, pins=bundle_pins)
    ak_lookup = {r["genetic_id"]: i for i, r in enumerate(ak_roster)}
    capture = {"akbari4:" + r["genetic_id"]: r for r in read_tsv(args.source / "outputs" / "capture.tsv")}
    ak_people = {r["genetic_id"]: r for r in read_tsv(people_path)}
    part_rows = {r["assay"]: r for r in read_tsv(args.partition)}
    test_ids = sorted(k for k, r in part_rows.items() if r["role"] == "test")
    check(len(test_ids) == 4909, "Expected 4,909 test reps")

    native_ind_ids = [line.split()[0] for line in args.native_ind.read_text().splitlines()]
    native_src_rows = [int(capture[k]["source_row"]) - 1 for k in test_ids]
    check(all(native_ind_ids[r] == capture[k]["genetic_id"] for r, k in zip(native_src_rows, test_ids)), "Native order")

    roles = np.array([ak_lib.role("akbari", part_rows[k]["component"]) for k in test_ids], dtype=np.int64)
    partial_mask = np.array(
        [ak_people[k]["udg"] == "partial" and ak_people[k]["tv_only_guard"] == "0" for k in test_ids],
        dtype=bool,
    )
    catalog_idx, fit_idx = representatives(data.cohort, args.release_dir)
    old_members = [data.cohort.members[i] for i in np.r_[catalog_idx, fit_idx]]
    old_rows = np.array([m.panel_row for m in old_members], dtype=np.int64)
    old_assay = np.array([m.assay for m in old_members], dtype=np.int64)
    check(len(old_rows) == 8586, f"Expected 8,586 historical Atlas reps, got {len(old_rows)}")

    test_rows = np.array([ak_lookup[k] for k in test_ids], dtype=np.int64)
    test_assay = np.array([classify_assay(capture[k]["assay"]) for k in test_ids], dtype=np.int64)
    reference = data.cohort.panel_rows[data.cohort.reference]
    axes = fit_loco_pca_suite(data.packed, data.tv, reference, active_chroms, n_components=10)

    STATE.clear()
    STATE.update(
        data=data,
        reference=reference,
        axes=axes,
        old_rows=old_rows,
        old_assay=old_assay,
        ak_packed=ak_packed,
        test_rows=test_rows,
        test_assay=test_assay,
        roles=roles,
        partial_mask=partial_mask,
        native_geno=args.native_geno,
        native_src_rows=native_src_rows,
        native_total_ind=len(native_ind_ids),
        loci_by_chrom=dict(loci_by_chrom),
        cands_by_chrom=dict(cands_by_chrom),
    )
    print(
        f"Loaded inputs in {time.monotonic() - started:.1f}s (loci={len(loci)}, chroms={len(active_chroms)}, "
        f"partial_udg_test={int(partial_mask.sum())}/4909)",
        flush=True,
    )

    with ProcessPoolExecutor(max_workers=args.workers, mp_context=multiprocessing.get_context("fork")) as pool:
        res_by_c = dict(zip(active_chroms, pool.map(_process_chrom, active_chroms), strict=True))

    # Serial determinism check on the two smallest active chromosomes
    serial_chroms = sorted(active_chroms, key=lambda c: (len(cands_by_chrom[c]), c))[:2]
    serial_digests = {}
    for sc in serial_chroms:
        ep = canonical(res_by_c[sc])
        es = canonical(_process_chrom(sc))
        check(ep == es, f"Worker-count determinism failed on chr{sc}")
        serial_digests[str(sc)] = sha256(es).hexdigest()
    print(f"Processed all {len(active_chroms)} chroms + serial check on {serial_chroms} in {time.monotonic() - started:.1f}s", flush=True)

    tv_rows = [r for c in active_chroms for r in res_by_c[c]["tv_tests"]]
    ti_rows = [r for c in active_chroms for r in res_by_c[c]["ti_tests"]]
    tv_passed = _apply_holm(tv_rows, ALPHA_ARM)
    ti_passed = _apply_holm(ti_rows, ALPHA_ARM)

    tv_shuf_pass = []
    ti_shuf_pass = []
    tv_shuf_nom = []
    ti_shuf_nom = []
    for t in range(SHUFFLE_REPEATS):
        ts = [r for c in active_chroms for r in res_by_c[c]["tv_shuf"][t]]
        is_ = [r for c in active_chroms for r in res_by_c[c]["ti_shuf"][t]]
        tv_shuf_nom.append(len(ts))
        ti_shuf_nom.append(len(is_))
        tv_shuf_pass.append(_apply_holm(ts, ALPHA_ARM))
        ti_shuf_pass.append(_apply_holm(is_, ALPHA_ARM))

    suspended = {"tv": any(x > 0 for x in tv_shuf_pass), "ti": any(x > 0 for x in ti_shuf_pass)}

    # Per-locus summary table
    tv_by_loc = defaultdict(list)
    ti_by_loc = defaultdict(list)
    for r in tv_rows:
        if r["passed"]:
            tv_by_loc[r["locus_id"]].append(r)
    for r in ti_rows:
        if r["passed"]:
            ti_by_loc[r["locus_id"]].append(r)

    loci_tsv = args.out / "branch_densification_loci.tsv"
    loci_header = [
        "locus_id", "chrom", "start_bp", "end_bp", "in_prev5", "any_both", "any_pred", "any_comp",
        "any_coldspot", "any_phase3_before", "any_diploid_both", "n_defs", "orig_shared_def_markers",
        "tv_passed", "tv_native_only", "tv_flank", "tv_non_pal",
        "ti_passed", "ti_native_only", "ti_flank",
        "total_added", "total_added_non_pal", "new_span_start_bp", "new_span_end_bp",
    ]
    loci_summary_rows = []
    with loci_tsv.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(loci_header)
        for loc in loci:
            lid = loc["locus_id"]
            tvp = tv_by_loc[lid]
            tip = ti_by_loc[lid]
            all_p = tvp + tip
            all_bps_new = [loc["start_bp"], loc["end_bp"]] + [r["bp"] for r in all_p]
            row = [
                lid, loc["chrom"], loc["start_bp"], loc["end_bp"], int(loc["in_prev5"]),
                int(loc["any_both"]), int(loc["any_pred"]), int(loc["any_comp"]),
                int(loc["any_coldspot"]), int(loc["any_phase3"]), int(loc["any_diploid_both"]),
                len(loc["defs"]), len(loc["def_bps"]),
                len(tvp), sum(not r["shared_1240k"] for r in tvp), sum(r["side"] != "inside" for r in tvp),
                sum(r["non_palindromic"] for r in tvp),
                len(tip), sum(not r["shared_1240k"] for r in tip), sum(r["side"] != "inside" for r in tip),
                len(all_p), sum(r["non_palindromic"] for r in all_p), min(all_bps_new), max(all_bps_new),
            ]
            w.writerow(row)
            loci_summary_rows.append(dict(zip(loci_header, row)))

    # Archive complete nominated marker table outside Git
    markers_gz = args.out / "densification_markers.tsv.gz"
    mk_header = [
        "arm", "locus_id", "chrom", "in_prev5", "bp", "marker", "alleles", "shared_1240k",
        "non_palindromic", "side", "def_id", "hidden_bp", "sign", "z0", "z1", "z2", "z2_exact",
        "atlas_z", "atlas_n", "n0", "n1", "n2", "first2", "hits", "p_perm", "p_sp", "holm_sp", "passed",
    ]
    with gzip.GzipFile(markers_gz, mode="wb", compresslevel=6, mtime=0) as raw_gz:
        with io.TextIOWrapper(raw_gz, encoding="utf-8", newline="") as gz:
            w = csv.writer(gz, delimiter="\t", lineterminator="\n")
            w.writerow(mk_header)
            for arm_name, rows in (("tv", tv_rows), ("ti", ti_rows)):
                for r in rows:
                    w.writerow([
                        arm_name, r["locus_id"], r["chrom"], int(r["in_prev5"]), r["bp"], r["marker"], r["alleles"],
                        int(r["shared_1240k"]), int(r["non_palindromic"]), r["side"], r["def_id"], r["hidden_bp"],
                        r["sign"], r["z0"], r["z1"], "" if r["z2"] is None else r["z2"],
                        "" if r["z2_exact"] is None else r["z2_exact"],
                        "" if r["atlas_z"] is None else r["atlas_z"], "" if r["atlas_n"] is None else r["atlas_n"],
                        r["n0"], r["n1"], r["n2"], r["first2"], "" if r["hits"] is None else r["hits"],
                        f"{r['p_perm']:.6g}", f"{r['p_sp']:.6g}", f"{r['holm_sp']:.6g}", int(r["passed"]),
                    ])

    def _arm_stats(rows, cand_total, shuf_noms, shuf_passes):
        p = [r for r in rows if r["passed"]]
        p_new = [r for r in p if not r["in_prev5"]]
        p_atlas_scored = [r for r in p if r["atlas_z"] is not None]
        p_atlas_same_sign = [r for r in p_atlas_scored if r["atlas_z"] * r["sign"] > 0]
        p_atlas_z3 = [r for r in p_atlas_same_sign if abs(r["atlas_z"]) >= 3.0]
        return {
            "candidates_scanned": cand_total,
            "nominated": len(rows),
            "passed": len(p),
            "passed_on_new_67_loci": len(p_new),
            "passed_shared_1240k": sum(r["shared_1240k"] for r in p),
            "passed_native_only": sum(not r["shared_1240k"] for r in p),
            "passed_inside": sum(r["side"] == "inside" for r in p),
            "passed_flank": sum(r["side"] != "inside" for r in p),
            "passed_non_palindromic": sum(r["non_palindromic"] for r in p),
            "passed_atlas_scored": len(p_atlas_scored),
            "passed_atlas_same_sign": len(p_atlas_same_sign),
            "passed_atlas_same_sign_z3": len(p_atlas_z3),
            "loci_gaining_ge1": len({r["locus_id"] for r in p}),
            "loci_gaining_ge5": sum(1 for lid, cnt in Counter(r["locus_id"] for r in p).items() if cnt >= 5),
            "shuf_nominated_per_trial": shuf_noms,
            "shuf_passed_per_trial": shuf_passes,
        }

    tot_tv_cands = sum(res_by_c[c]["cand_counts"]["tv"] for c in active_chroms)
    tot_ti_cands = sum(res_by_c[c]["cand_counts"]["ti"] for c in active_chroms)

    p3_unaligned_loci = [r for r in loci_summary_rows if r["any_phase3_before"] == 0]
    p3_rescued_ge2 = sum(1 for r in p3_unaligned_loci if r["total_added_non_pal"] >= 2)
    p3_rescued_ge5 = sum(1 for r in p3_unaligned_loci if r["total_added_non_pal"] >= 5)

    summary = {
        "design_sha256": DESIGN_PIN,
        "inputs": {
            "catalog": catalog_pins(),
            "intake_sha256": INTAKE_PIN,
            "akbari_people_sha256": AKBARI_PEOPLE_PIN,
            "partition_sha256": PARTITION_PIN,
            "survey_sha256": SURVEY_PIN,
            "native_tgeno": {k: inputs[k] for k in ("TGENO.geno", "TGENO.ind", "TGENO.snp")},
        },
        "versions": {
            **versions,
            "python": platform.python_version(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
        },
        "cohort": {
            "tv_test_reps": len(test_ids),
            "ti_partial_udg_test_reps": int(partial_mask.sum()),
            "tv_role_counts": np.bincount(roles, minlength=3).tolist(),
            "ti_role_counts": np.bincount(roles[partial_mask], minlength=3).tolist(),
            "reserve_spent": 0,
        },
        "loci_overview": {
            "total_loci": len(loci),
            "new_loci_outside_prev5": sum(not loc["in_prev5"] for loc in loci),
            "doubly_passing_loci": sum(loc["any_both"] for loc in loci),
            "loci_gaining_any_marker": sum(1 for r in loci_summary_rows if r["total_added"] > 0),
            "loci_gaining_ge5_markers": sum(1 for r in loci_summary_rows if r["total_added"] >= 5),
            "loci_gaining_ge10_markers": sum(1 for r in loci_summary_rows if r["total_added"] >= 10),
            "phase3_unaligned_loci_before": len(p3_unaligned_loci),
            "phase3_unaligned_gaining_ge2_non_pal": p3_rescued_ge2,
            "phase3_unaligned_gaining_ge5_non_pal": p3_rescued_ge5,
        },
        "arm_tv": _arm_stats(tv_rows, tot_tv_cands, tv_shuf_nom, tv_shuf_pass),
        "arm_ti_partial_udg": _arm_stats(ti_rows, tot_ti_cands, ti_shuf_nom, ti_shuf_pass),
        "suspended": suspended,
        "serial_determinism": serial_digests,
        "top_densified_loci": sorted(loci_summary_rows, key=lambda r: (-r["total_added"], r["locus_id"]))[:25],
        "archive": {
            "loci_tsv": {"bytes": loci_tsv.stat().st_size, "sha256": file_sha256(loci_tsv), "rows": len(loci_summary_rows)},
            "markers_tsv_gz": {"bytes": markers_gz.stat().st_size, "sha256": file_sha256(markers_gz), "rows": len(tv_rows) + len(ti_rows)},
        },
        "runtime_s": round(time.monotonic() - started, 2),
    }
    (args.out / "branch_densification.json").write_bytes(canonical(summary) + b"\n")
    print(
        f"Done in {summary['runtime_s']}s | TV passed={tv_passed}/{len(tv_rows)} (shuf={tv_shuf_pass}) | "
        f"Ti(partial-UDG) passed={ti_passed}/{len(ti_rows)} (shuf={ti_shuf_pass}) | "
        f"loci gaining >=1: {summary['loci_overview']['loci_gaining_any_marker']}/71, "
        f"p3-unaligned gaining >=5 non-pal: {p3_rescued_ge5}/{len(p3_unaligned_loci)}",
        flush=True,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in (
        "store", "release-dir", "panel-dir", "akbari-release-dir",
        "source", "native-map", "native-geno", "native-ind",
        "capture-panel", "partition", "ledger", "annotation", "out",
    ):
        p.add_argument("--" + name, required=True, type=Path)
    p.add_argument("--workers", type=int, default=12)
    run(p.parse_args())
