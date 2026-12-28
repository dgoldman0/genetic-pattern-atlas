"""Run the frozen 45-panel rare-marker parental reconstruction and known-inheritance controls."""
import argparse
from collections import defaultdict
import gzip
import json
import multiprocessing as mp
from pathlib import Path

import numpy as np

from genetic_kinship.reference import reference_counts
from genetic_kinship.reconstruction import FrequencyModel, METHODS, STATES, prepare, reconstruct

from records import ROOT, checked, digest, file_info, load_pins, require, rows, table

SCENARIOS = ("star", "triangle", "opposite", "partial", "switch", "none")
CONTROL_TRACKS = ("triangles", "vtriples")
REPEATS = 4
MINIMUM = 20
DECAY = np.exp(-0.02)
ERROR = 0.005
DRIFT = 0.015
LOG_CAP = 2.0
MODEL = FrequencyModel(error=ERROR, reference_error=ERROR, drift=DRIFT, log_cap=LOG_CAP)
SOURCES = ("DESIGN.md", "inputs.tsv", "records.py", "nominate.py", "score.py", "summarize.py")
LABELS = {
    "star": (0, 1, 0, 3, 0, 5),
    "triangle": (0, 1, 0, 3, 1, 3),
    "opposite": (0, 1, 0, 3, 1, 5),
    "pa": (0, 1, 0, 3, 4, 5),
    "none": (0, 1, 2, 3, 4, 5),
}
STATE_IDX = {s: i for i, s in enumerate(STATES)}
DATA = None


def coordinates(path):
    """Autosomal transversions on GRCh37, excluding chr6 25-35 Mb and chr8 7-13 Mb."""
    maps = defaultdict(list)
    with path.open() as stream:
        for j, line in enumerate(stream):
            _, chrom, g, pos, a, b = line.split()
            c, bp = int(chrom), int(pos)
            if not 1 <= c <= 22 or (c == 6 and 25_000_000 <= bp <= 35_000_000):
                continue
            if c == 8 and 7_000_000 <= bp <= 13_000_000:
                continue
            if "".join(sorted((a, b))) in ("AC", "AT", "CG", "GT"):
                maps[c].append((float(g) * 100.0, j))
    return {k: np.asarray(v).T for k, v in maps.items()}, j + 1


def unpack(packed, people, cols):
    return (packed[np.asarray(people)[:, None], cols // 4] >> (6 - 2 * (cols % 4)) & 3).astype(np.uint8)


def load_panel(plan_path, panel_dir, verify_npz_hash=False):
    pins = load_pins()
    plan = json.loads(plan_path.read_text(encoding="utf-8"))
    require(plan["roster_sha256"] == pins["merged_45panel/panel.tsv"]["sha256"], "Plan roster pin")
    for short in ("panel.tsv", "markers.snp", "panel.npz"):
        pin = pins["merged_45panel/" + short]
        path = panel_dir / short
        require(path.stat().st_size == int(pin["bytes"]), short + " size")
        if short != "panel.npz" or verify_npz_hash:
            require(digest(path) == pin["sha256"], short + " sha256")
    roster = rows((panel_dir / "panel.tsv").read_bytes())
    coords, total = coordinates(panel_dir / "markers.snp")
    with np.load(panel_dir / "panel.npz") as z:
        require([r["genetic_id"] for r in roster] == z["genetic_id"].tolist(), "Assay order")
        require(str(z["snp_sha256"]) == pins["merged_45panel/markers.snp"]["sha256"], "Marker order")
        packed = z["packed_mat"]
    require(packed.shape == (14471, (total + 3) // 4), "Panel dimensions")
    return plan, coords, packed


def brier_draws(predictions, answer):
    """Expected squared error of a single random draw (exact for dosage 0, 1 and 2)."""
    return predictions ** 2 + answer * (1.0 - 2.0 * predictions)


def logloss_draws(predictions, answer):
    """Expected natural log-loss of a single random draw (exact for dosage 0, 1 and 2)."""
    p = np.clip(predictions, 1e-12, 1.0 - 1e-12)
    return -(answer * np.log(p) + (1.0 - answer) * np.log(1.0 - p))


def confidence_bins(track, view, case_id, predictions, answer, methods=METHODS):
    bins = []
    for name, p in zip(methods, predictions, strict=True):
        certainty = np.maximum(p, 1.0 - p)
        correct = np.where(p > 0.5, answer, np.where(p < 0.5, 1.0 - answer, 0.5))
        group = np.searchsorted([0.6, 0.7, 0.8, 0.9], certainty, side="right")
        for j in range(5):
            use = group == j
            bins.append(dict(track=track, view=view, case=case_id, method=name, lower=50 + 10 * j,
                             n=int(use.sum()), expected=float(certainty[use].sum()),
                             correct=float(correct[use].sum())))
    return bins


def schedule_states(scenario):
    state = {"partial": "star", "switch": "opposite"}.get(scenario, scenario)
    states = np.full(24, STATE_IDX[state], dtype=int)
    if scenario == "partial":
        states[15:] = STATE_IDX["pa"]
    return states


def simulate_control(track_idx, case_idx, scenario, rep, block, mu, missing):
    """Simulate 4 people on independent markers with local drift F=0.015 and 0.5% error."""
    rng = np.random.default_rng([90402, track_idx, case_idx, SCENARIOS.index(scenario), rep])
    m = len(block)
    states = schedule_states(scenario)
    # Draw local allele frequency p ~ Beta(M*mu, M*(1-mu)) for interior mu.
    scale = (1.0 - DRIFT) / DRIFT
    valid = np.isfinite(mu) & (mu > 1e-9) & (mu < 1.0 - 1e-9)
    p_local = np.where(np.isfinite(mu), np.clip(mu, 0.0, 1.0), 0.5)
    if valid.any():
        p_local[valid] = rng.beta(scale * mu[valid], scale * (1.0 - mu[valid]))

    # Construct 3-donor copies per marker from founder alleles.
    founders = rng.random((m, 6)) < p_local[:, None]
    lab_table = np.array([LABELS["star"], LABELS["triangle"], LABELS["opposite"], LABELS["pa"], LABELS["none"]])
    # Map each block's state to row in lab_table
    state_to_row = {STATE_IDX[k]: i for i, k in enumerate(("star", "triangle", "opposite", "pa", "none"))}
    row_idx = np.array([state_to_row[int(s)] for s in states[block]])
    labels = lab_table[row_idx]
    copies = np.take_along_axis(founders, labels, axis=1).reshape(m, 3, 2)
    selected = rng.integers(0, 2, size=(m, 3, 1))
    draws = np.take_along_axis(copies, selected, axis=2)[:, :, 0].T

    switches = rng.random(24) < (1.0 - DECAY) / 2.0
    if scenario == "switch":
        switches[:] = False
        switches[12] = True
    switches[0] = rng.integers(2)
    side = np.cumsum(switches) % 2
    transmitted = copies[np.arange(m), 0, side[block]]
    other = rng.random(m) < p_local
    child = np.where(rng.random(m) < 0.5, transmitted, other)
    observed = np.vstack((child, draws))
    noisy = observed ^ (rng.random(observed.shape) < ERROR)
    return np.where(missing, 3, 2 * noisy).astype(np.uint8), transmitted.astype(float), states


def score_case(job):
    track_idx, track_name, case, ref_rows = job
    coords, packed = DATA
    mid = float(case["midpoint"])
    cm, index = coords[case["chrom"]]
    block = np.searchsorted(mid + np.arange(-12, 13), cm, side="right") - 1
    take = (block >= 0) & (block < 24)
    block, cols = block[take].astype(np.intp), index[take].astype(int)

    surrounding = unpack(packed, ref_rows, cols)
    counts = reference_counts(surrounding)
    ref_int = prepare(counts, mode="integrated", model=MODEL)
    ref_pilot = prepare(counts, mode="pilot")

    common = ref_int.common
    elig = ref_int.eligible & (common | (counts.minor_profiles >= 2))
    rare_only = elig & ~common

    calls = unpack(packed, case["order"], cols)
    central = (block >= 8) & (block < 16)
    child, parent, a, b = calls != 3
    gap = child & ~parent & central
    covered = gap & (a | b)
    n_obs = counts.observed
    low_count = covered & (n_obs < 10)
    common_cov = covered & common
    rare_rep_cov = covered & rare_only
    singleton_cov = covered & (n_obs >= 10) & ~common & (counts.minor_profiles == 1)
    uniform_cov = covered & (n_obs >= 10) & (counts.minor == 0)

    flank = calls[0].copy()
    flank[central] = 3
    avail = calls[0] != 3

    fit_elig = reconstruct(ref_int, calls[1:], block, fit_mask=elig)
    fit_proj = reconstruct(ref_int, calls[1:], block, fit_mask=common)
    fit_pilot = reconstruct(ref_pilot, calls[1:], block)

    pred_elig = fit_elig.predict(flank, available=avail, target_mask=elig, minimum=MINIMUM)
    pred_comm = fit_elig.predict(flank, available=avail, target_mask=common, minimum=MINIMUM)
    pred_pilot = fit_pilot.predict(flank, available=avail, minimum=MINIMUM)

    # Check exact alignment whenever pilot is supported
    if pred_pilot.supported:
        require(pred_comm.supported and np.array_equal(pred_comm.indices, pred_pilot.indices),
                "Common target mismatch between integrated and pilot")

    elig_a = int((covered & elig & a & ~b).sum())
    elig_b = int((covered & elig & b & ~a).sum())
    avail_row = dict(
        track=track_name,
        case=case["case"],
        cohort=case["cohort"],
        family=case["family"],
        group=case["group"],
        is_triangle=case["is_triangle"],
        in_pilot83=case["in_pilot83"],
        unseen=case["unseen"],
        reference=len(ref_rows),
        gaps=int(gap.sum()),
        uncovered=int((gap & ~a & ~b).sum()),
        covered=int(covered.sum()),
        low_count=int(low_count.sum()),
        common_covered=int(common_cov.sum()),
        rare_covered=int(rare_rep_cov.sum()),
        singleton_covered=int(singleton_cov.sum()),
        uniform_covered=int(uniform_cov.sum()),
        unique_a=elig_a,
        unique_b=elig_b,
        elig_left=pred_elig.coverage.left,
        elig_n=pred_elig.coverage.center,
        elig_right=pred_elig.coverage.right,
        elig_both=int((covered & elig & a & b).sum()),
        elig_extra=int((covered & elig & ~(a, b)[pred_elig.best]).sum()),
        elig_supported=int(pred_elig.supported),
        comm_left=pred_pilot.coverage.left,
        comm_n=pred_pilot.coverage.center,
        comm_right=pred_pilot.coverage.right,
        comm_supported=int(pred_pilot.supported),
        rare_n=int((covered & rare_only).sum()) if pred_elig.supported else 0,
    )

    historical_rows = []
    cal_rows = []

    def add_view(view_name, indices, obs_pred, extra_obs=None):
        ans = calls[0, indices] / 2.0
        br = brier_draws(obs_pred, ans).mean(axis=1)
        ll = logloss_draws(obs_pred, ans).mean(axis=1)
        row = dict(track=track_name, view=view_name, case=case["case"], n=int(len(indices)))
        for name, b_val, l_val in zip(METHODS, br, ll, strict=True):
            row[name] = float(b_val)
            row["ll_" + name] = float(l_val)
        for key_name in ("projected", "pilot"):
            if extra_obs is not None and key_name in extra_obs:
                row[key_name] = float(brier_draws(extra_obs[key_name], ans).mean())
                row["ll_" + key_name] = float(logloss_draws(extra_obs[key_name], ans).mean())
            else:
                row[key_name] = "."
                row["ll_" + key_name] = "."
        historical_rows.append(row)
        cal_rows.extend(confidence_bins(track_name, view_name, case["case"], obs_pred, ans))

    if pred_elig.supported:
        # Run projected (common-only fit/flank) on identical eligible indices when flanks have >=1 common call
        pred_proj = fit_proj.predict(flank, available=avail, target_mask=elig, flank_mask=common, minimum=1)
        extra_elig = {}
        if pred_proj.supported:
            require(np.array_equal(pred_proj.indices, pred_elig.indices), "Projected target mismatch")
            extra_elig["projected"] = pred_proj.observed[0]
        add_view("eligible", pred_elig.indices, pred_elig.observed, extra_obs=extra_elig)
        is_rare = rare_only[pred_elig.indices]
        if is_rare.any():
            extra_rare = dict(projected=pred_proj.observed[0, is_rare]) if pred_proj.supported else {}
            add_view("rare", pred_elig.indices[is_rare], pred_elig.observed[:, is_rare], extra_obs=extra_rare)

    if pred_pilot.supported:
        add_view("common", pred_comm.indices, pred_comm.observed,
                 extra_obs=dict(pilot=pred_pilot.observed[0]))

    control_rows = []
    if pred_elig.supported and track_name in CONTROL_TRACKS:
        missing = calls == 3
        hidden = np.arange(8, 16)
        for scenario in SCENARIOS:
            for rep in range(REPEATS):
                sim_calls, tx_truth, states = simulate_control(
                    track_idx, case["case"], scenario, rep, block, ref_int.mean, missing
                )
                sim_flank = sim_calls[0].copy()
                sim_flank[central] = 3
                sim_avail = sim_calls[0] != 3
                sfit = reconstruct(ref_int, sim_calls[1:], block, fit_mask=elig)
                spred = sfit.predict(sim_flank, available=sim_avail, target_mask=elig, minimum=MINIMUM)
                require(spred.supported and np.array_equal(spred.indices, pred_elig.indices),
                        "Control changed eligibility")
                ix = spred.indices
                ans = sim_calls[0, ix] / 2.0
                truth = tx_truth[ix]
                crow = dict(track=track_name, case=case["case"], scenario=scenario,
                            replicate=rep, n=int(len(ix)),
                            rare_n=int(rare_only[ix].sum()))
                for name, bv, tv in zip(METHODS,
                                        brier_draws(spred.observed, ans).mean(axis=1),
                                        brier_draws(spred.transmitted, truth).mean(axis=1),
                                        strict=True):
                    crow[name] = float(bv)
                    crow["tx_" + name] = float(tv)
                is_r = rare_only[ix]
                if is_r.any():
                    for name, rbv, rtv in zip(METHODS,
                                              brier_draws(spred.observed[:, is_r], ans[is_r]).mean(axis=1),
                                              brier_draws(spred.transmitted[:, is_r], truth[is_r]).mean(axis=1),
                                              strict=True):
                        crow["rare_" + name] = float(rbv)
                        crow["rare_tx_" + name] = float(rtv)
                else:
                    for name in METHODS:
                        crow["rare_" + name] = "."
                        crow["rare_tx_" + name] = "."
                crow["true_mass"] = float(sfit.probability[hidden, states[hidden]].mean())
                crow["star"] = float(sfit.probability[hidden, STATE_IDX["star"]].mean())
                crow["triangle"] = float(sfit.probability[hidden, STATE_IDX["triangle"]].mean())
                crow["opposite"] = float(sfit.probability[hidden, STATE_IDX["opposite"]].mean())
                control_rows.append(crow)

    return avail_row, historical_rows, cal_rows, control_rows


def main():
    global DATA
    import summarize

    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("plan", type=Path, help="Nominated plan.json")
    cli.add_argument("panel", type=Path, help="merged_45panel directory")
    cli.add_argument("out", type=Path, help="New output directory")
    cli.add_argument("--workers", type=int, required=True, choices=range(1, 17))
    cli.add_argument("--verify-npz", action="store_true", help="Verify full 4.5 GB panel.npz SHA-256")
    args = cli.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)

    before = [file_info(ROOT / name) for name in SOURCES]
    plan, coords, packed = load_panel(args.plan, args.panel, verify_npz_hash=args.verify_npz)
    DATA = (coords, packed)

    jobs = []
    for t_idx, track_name in enumerate(("triangles", "vtriples", "vtriples_free")):
        tdata = plan["tracks"][track_name]
        for case in tdata["cases"]:
            jobs.append((t_idx, track_name, case, tdata["pools"][case["cohort"]]))

    with mp.get_context("fork").Pool(args.workers) as pool:
        results = pool.map(score_case, jobs, chunksize=1)

    require(before == [file_info(ROOT / name) for name in SOURCES], "Scoring files changed during run")
    (args.out / "binding.tsv").write_bytes(table(before + [file_info(args.plan)]))

    availability, historical, calibration, controls = zip(*results)
    records = dict(
        availability=list(availability),
        historical=sum(historical, []),
        calibration=sum(calibration, []),
        controls=sum(controls, []),
    )
    archives = []
    for name, data in records.items():
        path = args.out / (name + ".tsv.gz")
        with path.open("xb") as raw, gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as z:
            z.write(table(data) if data else b"")
        archives.append(file_info(path))
    (args.out / "archives.tsv").write_bytes(table(archives))
    summarize.write(args.out, args.out)


if __name__ == "__main__":
    main()
