"""Recompute all summary tables and pre-registered decisions from compressed trial archives."""
from collections import defaultdict
import gzip

import numpy as np

from records import require, rows, table

LARGEST = "carpathian_migration"
TRACKS = ("triangles", "vtriples", "vtriples_free")
CONTROL_TRACKS = ("triangles", "vtriples")
VIEWS = ("eligible", "common", "rare")
METHODS = ("joint", "single", "pool", "population", "direct", "no_flanks")
SCENARIOS = ("star", "triangle", "opposite", "partial", "switch", "none")
REPEATS = 4
ARCHIVES = ("availability", "historical", "calibration", "controls")
OUTPUTS = ("coverage", "comparisons", "upgrade", "confidence", "simulated", "decisions")


def number(value):
    return "." if value is None else float(value)


def read_archive(folder):
    return {name: rows(gzip.decompress((folder / (name + ".tsv.gz")).read_bytes()))
            for name in ARCHIVES}


def bootstrap(groups):
    """Resample entire connected groups (4,000 draws, seed 90401), keeping child weighting."""
    ids, index = np.unique(groups, return_inverse=True)
    rng = np.random.default_rng(90401)
    picked = rng.integers(len(ids), size=(4000, len(ids)))
    times = np.zeros_like(picked)
    np.add.at(times, (np.arange(len(picked))[:, None], picked), 1)
    return times[:, index]


def coverage(availability):
    output = []
    for track in TRACKS:
        cases = [r for r in availability if r["track"] == track]
        cohorts = sorted({c["cohort"] for c in cases})
        for label in ["all", "outside", "unseen", *cohorts]:
            if label == "all":
                selected = cases
            elif label == "outside":
                selected = [r for r in cases if r["cohort"] != LARGEST]
            elif label == "unseen":
                selected = [r for r in cases if int(r["unseen"])]
            else:
                selected = [r for r in cases if r["cohort"] == label]
            elig_supp = [r for r in selected if int(r["elig_supported"])]
            comm_supp = [r for r in selected if int(r["comm_supported"])]
            totals = {
                f: sum(int(r[f]) for r in selected)
                for f in ("gaps", "uncovered", "covered", "low_count",
                          "common_covered", "rare_covered", "singleton_covered", "uniform_covered")
            }
            output.append(dict(
                track=track,
                scope=label,
                children=len(selected),
                reference=selected[0]["reference"] if label in cohorts and selected else ".",
                **totals,
                elig_supported=len(elig_supp),
                elig_abstained=len(selected) - len(elig_supp),
                elig_families=len({r["family"] for r in elig_supp}),
                elig_groups=len({r["group"] for r in elig_supp}),
                elig_scored=sum(int(r["elig_n"]) for r in elig_supp),
                elig_both=sum(int(r["elig_both"]) for r in elig_supp),
                elig_extra=sum(int(r["elig_extra"]) for r in elig_supp),
                comm_supported=len(comm_supp),
                comm_groups=len({r["group"] for r in comm_supp}),
                comm_scored=sum(int(r["comm_n"]) for r in comm_supp),
                rare_scored=sum(int(r["rare_n"]) for r in elig_supp),
            ))
    return output


def paired_stats(joint, other, weights):
    gain = low = high = None
    if len(joint) and other.mean() > 0:
        gain = float(1.0 - joint.mean() / other.mean())
        if weights is not None and np.all(weights @ other > 0):
            sample = 1.0 - (weights @ joint) / (weights @ other)
            lo, hi = np.percentile(sample, [2.5, 97.5])
            low, high = float(lo), float(hi)
    return gain, low, high


def compare(availability, historical):
    by_tc = {(r["track"], int(r["case"])): r for r in availability}
    rows_out = []
    for track in TRACKS:
        for view in VIEWS:
            view_rows = [r for r in historical if r["track"] == track and r["view"] == view]
            extras = ("projected",) if view in ("eligible", "rare") else ()
            methods = (*METHODS[1:], *extras)
            for scope in ("all", "outside", "unseen"):
                if scope == "all":
                    trial = view_rows
                elif scope == "outside":
                    trial = [r for r in view_rows if by_tc[track, int(r["case"])]["cohort"] != LARGEST]
                else:
                    trial = [r for r in view_rows if int(by_tc[track, int(r["case"])]["unseen"])]
                groups = [int(by_tc[track, int(r["case"])]["group"]) for r in trial]
                # Bootstrap on 'all' and 'unseen' (unseen is reported with its own 95% CI!)
                weights = bootstrap(groups) if trial and scope in ("all", "unseen") else None
                for method in methods:
                    sub = [r for r in trial if r[method] != "."]
                    joint = np.array([float(r["joint"]) for r in sub])
                    other = np.array([float(r[method]) for r in sub])
                    ll_j = np.array([float(r["ll_joint"]) for r in sub])
                    ll_o = np.array([float(r["ll_" + method]) for r in sub])
                    w = weights if len(sub) == len(trial) else (
                        bootstrap([int(by_tc[track, int(r["case"])]["group"]) for r in sub])
                        if sub and scope in ("all", "unseen") else None
                    )
                    gain, low, high = paired_stats(joint, other, w)
                    ll_gain = float(1.0 - ll_j.mean() / ll_o.mean()) if len(sub) and ll_o.mean() > 0 else None
                    rows_out.append(dict(
                        track=track, view=view, scope=scope, method=method,
                        children=len(sub),
                        groups=len({int(by_tc[track, int(r["case"])]["group"]) for r in sub}),
                        n=sum(int(r["n"]) for r in sub),
                        joint=number(float(joint.mean()) if len(sub) else None),
                        other=number(float(other.mean()) if len(sub) else None),
                        reduction=number(gain), low=number(low), high=number(high),
                        ll_joint=number(float(ll_j.mean()) if len(sub) else None),
                        ll_other=number(float(ll_o.mean()) if len(sub) else None),
                        ll_reduction=number(ll_gain),
                        improved=int((joint < other).sum()),
                        worse=int((joint > other).sum()),
                        tied=int((joint == other).sum()),
                    ))
    return rows_out


def upgrade_table(availability, historical):
    """Paired integrated vs. pilot on matched common targets."""
    by_tc = {(r["track"], int(r["case"])): r for r in availability}
    out = []
    for track in TRACKS:
        comm = [r for r in historical if r["track"] == track and r["view"] == "common" and r["pilot"] != "."]
        for scope in ("all", "outside", "unseen"):
            if scope == "all":
                trial = comm
            elif scope == "outside":
                trial = [r for r in comm if by_tc[track, int(r["case"])]["cohort"] != LARGEST]
            else:
                trial = [r for r in comm if int(by_tc[track, int(r["case"])]["unseen"])]
            groups = [int(by_tc[track, int(r["case"])]["group"]) for r in trial]
            weights = bootstrap(groups) if trial and scope in ("all", "unseen") else None
            joint = np.array([float(r["joint"]) for r in trial])
            pilot = np.array([float(r["pilot"]) for r in trial])
            ll_j = np.array([float(r["ll_joint"]) for r in trial])
            ll_p = np.array([float(r["ll_pilot"]) for r in trial])
            gain, low, high = paired_stats(joint, pilot, weights)
            ll_gain, ll_low, ll_high = paired_stats(ll_j, ll_p, weights)
            out.append(dict(
                track=track, scope=scope,
                children=len(trial), groups=len(set(groups)),
                n=sum(int(r["n"]) for r in trial),
                integrated=number(float(joint.mean()) if len(trial) else None),
                pilot=number(float(pilot.mean()) if len(trial) else None),
                reduction=number(gain), low=number(low), high=number(high),
                ll_integrated=number(float(ll_j.mean()) if len(trial) else None),
                ll_pilot=number(float(ll_p.mean()) if len(trial) else None),
                ll_reduction=number(ll_gain), ll_low=number(ll_low), ll_high=number(ll_high),
                improved=int((joint < pilot).sum()),
                worse=int((joint > pilot).sum()),
                tied=int((joint == pilot).sum()),
            ))
    return out


def calibrate(data):
    grouped = defaultdict(list)
    for r in data:
        grouped[r["track"], r["view"], r["method"], int(r["lower"])].append(r)
    result = []
    for track in TRACKS:
        for view in VIEWS:
            for method in METHODS:
                for lower in (50, 60, 70, 80, 90):
                    cur = grouped[track, view, method, lower]
                    n = sum(int(r["n"]) for r in cur)
                    result.append(dict(
                        track=track, view=view, method=method, lower=lower, n=n,
                        predicted=number(sum(float(r["expected"]) for r in cur) / n if n else None),
                        observed=number(sum(float(r["correct"]) for r in cur) / n if n else None),
                    ))
    return result


def simulated(controls):
    output = []
    for track in CONTROL_TRACKS:
        for scenario in SCENARIOS:
            data = [r for r in controls if r["track"] == track and r["scenario"] == scenario]
            pref = [np.sign(float(r["star"]) - float(r["triangle"])) for r in data]
            for prefix, endpoint, n_col in (
                ("", "draw", "n"),
                ("tx_", "transmission", "n"),
                ("rare_", "rare_draw", "rare_n"),
                ("rare_tx_", "rare_transmission", "rare_n"),
            ):
                sub = [r for r in data if r[prefix + "joint"] != "."]

                def mean_col(field):
                    return number(float(np.mean([float(r[field]) for r in sub])) if sub else None)

                output.append(dict(
                    track=track, scenario=scenario, endpoint=endpoint,
                    trials=len(sub), n=sum(int(r[n_col]) for r in sub),
                    **{k: mean_col(prefix + k) for k in METHODS},
                    true_mass=mean_col("true_mass"),
                    star=mean_col("star"), triangle=mean_col("triangle"), opposite=mean_col("opposite"),
                    prefer_star=pref.count(1), prefer_triangle=pref.count(-1), tied=pref.count(0),
                ))
    return output


def decide(comparisons, upgrades, sims):
    comp_idx = {(r["track"], r["view"], r["scope"], r["method"]): r for r in comparisons}
    upg_idx = {(r["track"], r["scope"]): r for r in upgrades}
    decisions = []

    def check_historical(track, view, method, min_red):
        a = comp_idx[track, view, "all", method]
        o = comp_idx[track, view, "outside", method]
        enough = (a["children"] >= 60 and a["groups"] >= 12 and o["children"] >= 10
                  and a["low"] != "." and o["reduction"] != ".")
        result = "unresolved"
        if enough:
            passed = (float(a["reduction"]) >= min_red and float(a["low"]) > 0
                      and float(o["reduction"]) > 0)
            result = "pass" if passed else "short"
        decisions.append(dict(
            track=track, test=f"historical_{view}", comparison=method,
            children=a["children"], groups=a["groups"], outside_children=o["children"],
            reduction=a["reduction"], low=a["low"], outside=o["reduction"], result=result,
        ))

    # Primary Track 1 (triangles) and Track 2 (vtriples) on eligible, plus Track 2 on common
    for track, view in (("triangles", "eligible"), ("vtriples", "eligible"),
                        ("triangles", "common"), ("vtriples", "common")):
        for method, floor in (("single", 0.005), ("pool", 0.0), ("population", 0.01)):
            check_historical(track, view, method, floor)

    # Model upgrade (integrated vs. pilot on matched common targets)
    for track in ("triangles", "vtriples"):
        a = upg_idx[track, "all"]
        o = upg_idx[track, "outside"]
        enough = (a["children"] >= 60 and a["groups"] >= 12 and o["children"] >= 10
                  and a["low"] != "." and o["reduction"] != ".")
        result = "unresolved"
        if enough:
            passed = float(a["reduction"]) > 0 and float(a["low"]) > 0 and float(o["reduction"]) > 0
            result = "pass" if passed else "short"
        decisions.append(dict(
            track=track, test="upgrade_common", comparison="pilot",
            children=a["children"], groups=a["groups"], outside_children=o["children"],
            reduction=a["reduction"], low=a["low"], outside=o["reduction"], result=result,
        ))

    # Uninspected holdout directional readout on Track 2 unseen groups
    for method in ("single", "pool", "population"):
        u = comp_idx["vtriples", "eligible", "unseen", method]
        decisions.append(dict(
            track="vtriples", test="unseen_holdout", comparison=method,
            children=u["children"], groups=u["groups"], outside_children=".",
            reduction=u["reduction"], low=u["low"], outside=".", result="holdout",
        ))

    # Known-inheritance control safeguards on Track 1 and Track 2
    for r in sims:
        k = (r["scenario"], r["endpoint"])
        if k not in (("star", "transmission"), ("triangle", "transmission"),
                     ("opposite", "transmission"), ("none", "draw")):
            continue
        red = None
        result = "unresolved"
        if r["trials"] and r["population"] != "." and float(r["population"]) > 0:
            red = 1.0 - float(r["joint"]) / float(r["population"])
            ok = red >= -0.01 if r["scenario"] == "none" else red > 0
            result = "pass" if ok else "short"
        decisions.append(dict(
            track=r["track"], test="control_" + r["endpoint"], comparison=r["scenario"],
            children=r["trials"], groups=".", outside_children=".",
            reduction=number(red), low=".", outside=".", result=result,
        ))
    return decisions


def validate(records):
    avail = records["availability"]
    by_track = defaultdict(list)
    for r in avail:
        by_track[r["track"]].append(r)
    require(tuple(by_track) == TRACKS, "Unexpected track order")
    elig_supp = {}
    comm_supp = {}
    rare_supp = {}
    for track, rows_t in by_track.items():
        require([int(r["case"]) for r in rows_t] == list(range(len(rows_t))), f"Case indices in {track}")
        for r in rows_t:
            cid = int(r["case"])
            require(int(r["gaps"]) == int(r["uncovered"]) + int(r["covered"]), "Gap split")
            require(int(r["covered"]) == (int(r["low_count"]) + int(r["common_covered"])
                    + int(r["rare_covered"]) + int(r["singleton_covered"]) + int(r["uniform_covered"])),
                    "Band split")
            e_ok = min(int(r["elig_left"]), int(r["elig_n"]), int(r["elig_right"])) >= 20
            c_ok = min(int(r["comm_left"]), int(r["comm_n"]), int(r["comm_right"])) >= 20
            require(int(r["elig_supported"]) == int(e_ok), "Eligible support")
            require(int(r["comm_supported"]) == int(c_ok), "Common support")
            if e_ok:
                elig_supp[track, cid] = int(r["elig_n"])
                if int(r["rare_n"]) > 0:
                    rare_supp[track, cid] = int(r["rare_n"])
            if c_ok:
                comm_supp[track, cid] = int(r["comm_n"])

    # Verify historical rows match expected schedule
    hist = records["historical"]
    seen_h = {(r["track"], r["view"], int(r["case"])): int(r["n"]) for r in hist}
    require(len(seen_h) == len(hist), "Duplicate historical row")
    for (t, cid), n in elig_supp.items():
        require(seen_h.get((t, "eligible", cid)) == n, f"Missing eligible {t}:{cid}")
    for (t, cid), n in comm_supp.items():
        require(seen_h.get((t, "common", cid)) == n, f"Missing common {t}:{cid}")
    for (t, cid), n in rare_supp.items():
        require(seen_h.get((t, "rare", cid)) == n, f"Missing rare {t}:{cid}")
    require(len(seen_h) == len(elig_supp) + len(comm_supp) + len(rare_supp), "Unexpected historical row")

    # Verify controls match expected schedule on primary tracks
    ctrl = records["controls"]
    expected_ctrl = [
        (t, cid, sc, rep, elig_supp[t, cid])
        for t in CONTROL_TRACKS
        for cid in sorted(c for tr, c in elig_supp if tr == t)
        for sc in SCENARIOS for rep in range(REPEATS)
    ]
    actual_ctrl = [(r["track"], int(r["case"]), r["scenario"], int(r["replicate"]), int(r["n"]))
                   for r in ctrl]
    require(actual_ctrl == expected_ctrl, "Control schedule mismatch")


def write(source, out):
    data = read_archive(source)
    validate(data)
    cov = coverage(data["availability"])
    comps = compare(data["availability"], data["historical"])
    upg = upgrade_table(data["availability"], data["historical"])
    cal = calibrate(data["calibration"])
    sims = simulated(data["controls"])
    decs = decide(comps, upg, sims)
    for name, body in zip(OUTPUTS, (cov, comps, upg, cal, sims, decs), strict=True):
        printable = [{k: format(v, ".10g") if isinstance(v, float) else v
                      for k, v in row.items()} for row in body]
        (out / (name + ".tsv")).write_bytes(table(printable))
