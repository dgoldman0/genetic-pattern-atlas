"""Shared verified Atlas and Akbari observations for the five dated branch regions."""
from __future__ import annotations

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import platform

import numpy as np
import scipy

from ..adapters.discovery import file_sha256, load_packed_panel, read_tsv, toolkit_versions
from ..models.baselines import build_pc_strata, fit_loco_pca_suite, project_pca_ridge
from ..models.branch_history import Predictor, hypotheses
from ..models.dating import parse_dating_distribution
from ..models.sampling import deterministic_seed
from .cohorts import classify_assay
from .core_inputs import representatives
from .inputs import catalog_pins, load_catalog

ANCHORS = {1: 198351821, 7: 12128599, 10: 26333859, 11: 83837260, 16: 51751492}
PINS = dict(
    design="3f82ef555066e0a292803e39dd61071fb284de45ef8c74c9908cfe3730dd69ff",
    transfer="66e8f027abe6d01317e7808a7e9114c2f077fbb6aecfbaf879d5e62a795a9e9a",
    annotation="7f8091c124270412b16b3f8640f44c52afbeb18d8edf07dd95a530c060f5b472",
    survey="cd1452c8d8ee4a642397ec66f9266dadbddac9768e7181c57f5142b6c1e65e3f",
)


def check(ok, message):
    if not ok:
        raise ValueError(message)


def canonical(obj):
    return json.dumps(obj, separators=(",", ":"), sort_keys=True, allow_nan=False).encode()


def verify(path, pin):
    check(file_sha256(path) == pin, f"Unverified input {path}")


def role(src, key):
    return deterministic_seed(f"branch-history|{src}|{key}") % 3


def time_vectors(members, capture_years):
    dates = [parse_dating_distribution(m.mean_ce, m.roster.get("early"), m.roster.get("late"),
                                       m.registry.get("date")) for m in members]
    mean = np.array([d.mean_ce for d in dates] + capture_years)
    rng = np.random.default_rng(deterministic_seed("branch-history|dates"))
    perturbed = []
    for _ in range(12):
        draw = mean + rng.uniform(-250, 250, len(mean))
        for i, d in enumerate(dates):
            if d.span_yr > 0:
                draw[i] = d.sample(rng)
        perturbed.append(draw)
    return mean, perturbed, dict(sources=dict(Counter(d.source for d in dates)),
                                 atlas_intervals=sum(d.span_yr > 0 for d in dates))


def shared(native, historical):
    def lookup(path):
        with path.open("rb") as f:
            for i, line in enumerate(f):
                sid, c, _, bp, a, b = line.split()
                if 1 <= int(c) <= 22 and a+b in (b"AC", b"AT", b"CA", b"CG", b"GC", b"GT", b"TA", b"TG"):
                    yield i, (sid, c, bp, a, b)
    available = {key for _, key in lookup(native)}
    cols = {i: key for i, key in lookup(historical) if key in available}
    check(len(cols) == 139195, "Changed shared map")
    return cols


def strata(packed, indices, axis, assays):
    pc, coverage = project_pca_ridge(packed, indices, axis)
    return assign_strata(pc, coverage, assays)


def assign_strata(pc, coverage, assays):
    check(np.isfinite(pc).all() and np.isfinite(coverage).all() and (coverage >= 0).all(),
          "Invalid ancestry projection")
    usable = coverage > 0
    # Zero observed markers outside this chromosome give an uninformative ridge origin.
    # Keep the row in coverage totals, isolated from usable rows even during shuffles.
    labels = np.full(len(coverage), -1, dtype=int)
    labels[usable] = build_pc_strata(pc[usable], assays[usable], coverage[usable], target_size=128)[0]
    if (~usable).any():
        labels[~usable] = labels.max()+1
    return labels, ~usable


def load_branch_panels(args, audit_dir: Path):
    """Validate the source tables and reconstruct the historical group assignment."""
    for name, path in (("design", audit_dir/"BRANCH_HISTORIES_DESIGN.md"), ("transfer", audit_dir/"akbari_branches.json"),
                       ("survey", args.survey), ("annotation", args.annotation)):
        verify(path, PINS[name])
    transfer = json.loads((audit_dir/"akbari_branches.json").read_bytes())
    check(transfer["catalog"] == catalog_pins(), "Mismatched catalog")
    notes = json.loads(args.annotation.read_bytes())
    check(notes["ledger_sha256_gz"] == transfer["ledger"]["sha256_gz"], "Different family catalog")
    old = {r["id"]: r for tier in notes["tier2b_catalog"].values() for r in tier}
    cases = {c: [r for r in transfer["rows"] if r["chrom"] == c and anchor in r["bp"]]
             for c, anchor in ANCHORS.items()}
    check([len(v) for v in cases.values()] == [3, 1, 2, 3, 1], "Unexpected region membership")
    for records in cases.values():
        for r in records:
            ref = old[r["id"]]
            for key in ("cols", "states"):
                check(r[key] == sum([ref[p+"_"+key] for p in ("core", "ext_a", "ext_b")], []),
                      "Orientation mismatch")
    verify(args.partition, transfer["cohort"]["partition_sha256"])
    verify(args.native_map, transfer["native_map"])
    for root, digest in ((args.source, transfer["intake"]), (args.source/"screen", transfer["screen"])):
        verify(root/"checksums.tsv", digest)
        for r in read_tsv(root/"checksums.tsv"):
            verify(root/"outputs"/r["file"], r["sha256"])
    rows = read_tsv(args.partition)
    roles = {r["assay"]: r for r in rows}
    test = sorted(k for k, r in roles.items() if r["role"] == "test")
    check(sha256(canonical(test)).hexdigest() == transfer["cohort"]["evaluation_sha256"], "Changed evaluation set")
    capture = {"akbari4:"+r["genetic_id"]: r for r in read_tsv(args.source/"outputs"/"capture.tsv")}
    check(set(roles) == set(capture), "Changed partition")
    reserve = {}
    for k in sorted(roles):
        if roles[k]["role"] == "reserve" and capture[k]["unrelated_set"] == "1":
            reserve.setdefault(roles[k]["component"], k)
    check(len(reserve) == 1637 and not set(reserve).intersection(roles[k]["component"] for k in test),
          "Reserve leak")
    # The Akbari comparison used the original catalog with a later analysis toolkit.
    runtime = dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                   **toolkit_versions())
    check(runtime == transfer["versions"], f"Changed transfer runtime {runtime}")
    data = load_catalog(args.store, args.panel_dir, args.release_dir)
    catalog, fit = representatives(data.cohort, args.release_dir)
    members = [data.cohort.members[i] for i in np.r_[catalog, fit]]
    ages, perturb, meta = time_vectors(members, [1950.-float(capture[k]["mean_bp"]) for k in test])
    groups = np.array([role("atlas", m.site_id) for m in members] +
                      [role("akbari", roles[k]["component"]) for k in test])
    check(len(ages) == 13495 and np.isfinite(ages).all(), "Dates")
    meta.update(atlas=np.bincount(groups[:8586], minlength=3).tolist(),
                akbari=np.bincount(groups[8586:], minlength=3).tolist(),
                assignment=sha256(canonical([[m.genetic_id, int(g)] for m, g in zip(members, groups[:8586])]
                                           + [[k, int(g)] for k, g in zip(test, groups[8586:])])).hexdigest())
    packed, roster, _ = load_packed_panel(args.capture_panel, pins=transfer["bundle"])
    lookup = {r["genetic_id"]: i for i, r in enumerate(roster)}
    check(len(roster) == len(capture) and set(lookup) == set(capture), "Roster membership")
    for k, i in lookup.items():
        check(roster[i]["master_id"] == "akbari4:"+capture[k]["master_id"] and
              roster[i]["source_genetic_id"] == capture[k]["genetic_id"] and
              roster[i]["assay"] == capture[k]["assay"], "Assay alignment")
    ref = data.cohort.panel_rows[data.cohort.reference]
    panels = dict(catalog=data, cases=cases, notes=old, old_rows=np.array([m.panel_row for m in members]),
                old_assay=np.array([m.assay for m in members]), reference=ref,
                shared=shared(args.native_map, args.panel_dir/"markers.snp"),
                test_rows=np.array([lookup[k] for k in test]), capture=packed,
                test_assay=np.array([classify_assay(capture[k]["assay"]) for k in test]),
                reserve_keys=sorted(reserve.values()), lookup=lookup, roster=capture,
                phase_dir=args.phase_dir, phase_pins=json.loads(args.survey.read_bytes())["modern"]["files"],
                ages=ages, perturb=perturb, roles=groups,
                axes=fit_loco_pca_suite(data.packed, data.tv, ref, list(ANCHORS), n_components=10))
    return panels, meta


def model_for(r, markers):
    names, states = hypotheses(r["core"], r["a"], r["b"])
    match = np.array(r["states"], dtype=bool)
    freq = np.array([markers[k]["maf"] for k in r["cols"]])
    check([markers[k]["minor"] for k in r["cols"]] == r["minor_draw"], "Survey polarity")
    check([markers[k]["bp"] for k in r["cols"]] == r["bp"], "Survey map")
    return names, Predictor(r["bp"], r["core"], states, np.where(match, freq, 1-freq))
