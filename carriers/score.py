"""Score historical multi-contributor carrier searches and known-inheritance controls on merged_45panel."""
import argparse
from collections import defaultdict
import csv
import gzip
import io
import json
import multiprocessing as mp
from pathlib import Path

import numpy as np

from genetic_kinship.reconstruction import FrequencyModel, prepare
from genetic_kinship.reference import reference_counts
from model import DRIFT, ERROR, METHODS, score_locus
from records import checked, load_pins, require

MIN_ELIG_MARKERS = 40
REGIMES_CLIQUE = ("observed", "sparse", "complementary", "mixed_copy")
SPARSE_SEED = 90501
CONTROL_SEED = 90502
COMP_WIDTH_CM = 6
MAX_CTRL_DECOYS = 100
FREQ_MODEL = FrequencyModel(error=ERROR, reference_error=ERROR, drift=DRIFT)

# Fork-shared worker state (read-only after init)
_STATE = {}


def load_tv_map(markers_path):
    """Load autosomal transversion map (excluding chr6 25-35 Mb and chr8 7-13 Mb), sorted by cM."""
    by_chrom = defaultdict(list)
    with markers_path.open(encoding="utf-8") as f:
        for idx, line in enumerate(f):
            _, c, g, bp, a, b = line.split()
            if not c.isdigit():
                continue
            ci, bpi = int(c), int(bp)
            if not 1 <= ci <= 22:
                continue
            if ci == 6 and 25_000_000 <= bpi <= 35_000_000:
                continue
            if ci == 8 and 7_000_000 <= bpi <= 13_000_000:
                continue
            if "".join(sorted((a, b))) not in ("AC", "AT", "CG", "GT"):
                continue
            by_chrom[ci].append((float(g) * 100.0, idx))
    out = {}
    for ci, items in by_chrom.items():
        items.sort(key=lambda x: (x[0], x[1]))
        out[ci] = (
            np.array([x[0] for x in items], dtype=np.float64),
            np.array([x[1] for x in items], dtype=np.int64),
        )
    return out


def unpack_dosage(packed, rows, cols):
    """Unpack 2-bit packed genotypes (0, 1, 2, 3=missing) for rows (N,) and cols (M,)."""
    byte_idx = cols // 4
    shift = (6 - 2 * (cols % 4)).astype(np.uint8)
    raw = packed[np.ix_(rows, byte_idx)]
    return ((raw >> shift[None, :]) & 3).astype(np.uint8)


def apply_sparse_mask(dos_row, ref_pres, ref_rates, rng):
    """Thin a high-coverage ancient row to ~15% using a real ref_pool missingness mask."""
    obs = dos_row != 3
    r_obs = float(obs.mean()) if obs.size else 0.0
    if r_obs <= 0.20 or ref_pres.shape[0] == 0:
        return dos_row.copy()
    target_p = min(0.90, 0.15 / r_obs)
    cand = np.flatnonzero((ref_rates >= 0.80 * target_p) & (ref_rates <= 1.25 * target_p))
    if cand.size == 0:
        order = np.argsort(np.abs(ref_rates - target_p), kind="stable")
        cand = order[: min(5, order.size)]
    pick = int(cand[rng.integers(0, cand.size)])
    out = dos_row.copy()
    out[~ref_pres[pick]] = 3
    return out


def apply_complementary_masks(c_dos, block, n_blocks):
    """Mask contributor i to staggered 6 cM sub-window [lo_i, lo_i + 6)."""
    K = c_dos.shape[0]
    out = c_dos.copy()
    span = n_blocks - COMP_WIDTH_CM
    for i in range(K):
        lo = int(round(i * span / max(1, K - 1)))
        hi = lo + COMP_WIDTH_CM
        out[i, (block < lo) | (block >= hi)] = 3
    return out


def _score_case(task):
    track, case = task
    packed = _STATE["packed"]
    tv_map = _STATE["tv_map"]
    pools = _STATE["pools"]
    n_blocks = int(round(_STATE["window_cm"]))

    coh = case["cohort"]
    pool = pools[coh]
    chrom = case["chrom"]
    start_cm = float(case["start_cm"])
    end_cm = float(case["end_cm"])

    cm_arr, col_arr = tv_map[chrom]
    lo_idx = int(np.searchsorted(cm_arr, start_cm, side="left"))
    hi_idx = int(np.searchsorted(cm_arr, end_cm, side="left"))
    w_cm = cm_arr[lo_idx:hi_idx]
    w_cols = col_arr[lo_idx:hi_idx]
    w_block = np.clip(np.floor(w_cm - start_cm).astype(np.int64), 0, n_blocks - 1)

    ref_rows = np.array(pool["ref_rows"], dtype=np.int64)
    ref_dos = unpack_dosage(packed, ref_rows, w_cols)
    counts = reference_counts(ref_dos)
    ref = prepare(counts, mode="integrated", model=FREQ_MODEL)
    elig = ref.eligible & (ref.common | (counts.minor_profiles >= 2))
    n_elig = int(elig.sum())
    n_common = int((elig & ref.common).sum())
    n_rare = int((elig & ~ref.common).sum())

    e_cols = w_cols[elig]
    e_block = w_block[elig]
    mu = ref.mean[elig]
    var = ref.variance[elig]
    is_rare = ~ref.common[elig]

    # Reference-only ancient missingness pool for sparse regime
    ref_pres_all = ref_dos[:, elig] != 3
    ref_rates_all = ref_pres_all.mean(axis=1) if n_elig else np.zeros(ref_dos.shape[0])
    keep_mask = (ref_rates_all >= 0.05) & (ref_rates_all <= 0.90)
    ref_pres = ref_pres_all[keep_mask]
    ref_rates = ref_rates_all[keep_mask]

    c_rows = np.array(case["contributor_rows"], dtype=np.int64)
    t_row = np.array([case["target_row"]], dtype=np.int64)
    res_rows = np.array(pool["reserve_rows"], dtype=np.int64)  # [u_splice, u_half_contrib, u_out]
    s_rows = np.array(pool["search_rows"], dtype=np.int64)

    c_nat = unpack_dosage(packed, c_rows, e_cols)
    t_nat = unpack_dosage(packed, t_row, e_cols)[0]
    res_dos = unpack_dosage(packed, res_rows, e_cols)
    u_splice, u_half_contrib, u_out = res_dos[0], res_dos[1], res_dos[2]
    s_dos = unpack_dosage(packed, s_rows, e_cols)

    same_site_mask = np.array(
        [bool(case["target_site"]) and (st == case["target_site"]) for st in pool["search_sites"]],
        dtype=bool,
    )
    same_site_n = int(same_site_mask.sum())

    regimes = REGIMES_CLIQUE if track == "clique_carriers" else ("observed",)
    avail_rows = []
    hist_rows = []
    ctrl_rows = []

    # Prepare exact sparse dosages once so controls reuse the identical masks
    c_sp, t_sp = None, None
    if track == "clique_carriers":
        c_sp = np.empty_like(c_nat)
        for j in range(c_nat.shape[0]):
            c_sp[j] = apply_sparse_mask(c_nat[j], ref_pres, ref_rates, np.random.default_rng([SPARSE_SEED, case["case"], j]))
        t_sp = apply_sparse_mask(t_nat, ref_pres, ref_rates, np.random.default_rng([SPARSE_SEED, case["case"], 999]))

    for reg_idx, regime in enumerate(regimes):
        if regime == "observed":
            c_use, t_use = c_nat, t_nat
        elif regime == "sparse":
            c_use, t_use = c_sp, t_sp
        elif regime == "complementary":
            c_use = apply_complementary_masks(c_nat, e_block, n_blocks)
            t_use = t_nat
        elif regime == "mixed_copy":
            c_mod = c_nat.copy()
            c_mod[-1] = np.where(e_block < n_blocks // 2, c_nat[-1], u_half_contrib)
            c_use = np.vstack([c_mod, u_out[None, :]])
            t_use = t_nat
        else:
            raise ValueError(regime)

        t_obs = int((t_use != 3).sum())
        c_obs_counts = (c_use != 3).sum(axis=1)
        c_obs_med = float(np.median(c_obs_counts)) if c_obs_counts.size else 0.0
        supported = int(n_elig >= MIN_ELIG_MARKERS and t_obs >= 1 and int((c_obs_counts >= 1).sum()) >= 2)

        avail_rows.append(dict(
            track=track,
            regime=regime,
            case=case["case"],
            target=case["target"],
            cohort=coh,
            component=case["component"],
            chrom=chrom,
            start_cm=f"{start_cm:.1f}",
            end_cm=f"{end_cm:.1f}",
            k_contrib=c_use.shape[0],
            prior_edges=case["prior_edges"],
            contrib_density=f"{case['contrib_density']:.6f}",
            n_elig=n_elig,
            n_common=n_common,
            n_rare=n_rare,
            target_obs=t_obs,
            contrib_obs_med=f"{c_obs_med:.1f}",
            ref_n=len(ref_rows),
            search_n=len(s_rows),
            same_site_n=same_site_n,
            supported=supported,
        ))

        if not supported:
            continue

        half_t = np.where(e_block < n_blocks // 2, t_use, u_splice)
        p78_t = np.where(e_block < n_blocks - 2, t_use, u_splice)
        cand_dos = np.vstack([t_use[None, :], half_t[None, :], p78_t[None, :], s_dos])

        scores, diag = score_locus(c_use, cand_dos, e_block, n_blocks, mu, var, is_rare, e=ERROR)
        for m in METHODS:
            sv = scores[m]
            t_sc = float(sv[0])
            h_sc = float(sv[1])
            p78_sc = float(sv[2])
            dec_sc = sv[3:]
            rank = int(1 + np.sum(dec_sc > t_sc))
            max_dec = float(dec_sc.max())
            max_same = f"{float(dec_sc[same_site_mask].max()):.8f}" if same_site_n > 0 else "."
            hist_rows.append(dict(
                track=track,
                regime=regime,
                case=case["case"],
                target=case["target"],
                cohort=coh,
                component=case["component"],
                k_contrib=c_use.shape[0],
                prior_edges=case["prior_edges"],
                contrib_density=f"{case['contrib_density']:.6f}",
                search_n=len(s_rows),
                same_site_n=same_site_n,
                method=m,
                score=f"{t_sc:.8f}",
                rank=rank,
                max_decoy=f"{max_dec:.8f}",
                max_same_site=max_same,
                half_score=f"{h_sc:.8f}",
                p78_score=f"{p78_sc:.8f}",
                mean_w=f"{diag['mean_w']:.6f}",
                min_contrib_w=f"{diag['min_contrib_w']:.6f}",
            ))

        # Matched known-inheritance synthetic controls for clique_carriers
        if track == "clique_carriers":
            rng = np.random.default_rng([CONTROL_SEED, reg_idx, case["case"]])
            mu_c = np.clip(mu, 1e-5, 1.0 - 1e-5)
            m_bn = (1.0 - DRIFT) / DRIFT
            p_loc = rng.beta(m_bn * mu_c, m_bn * (1.0 - mu_c))

            def draw_person(copy0, copy1, pres_mask):
                pick = rng.integers(0, 2, size=n_elig)
                a = np.where(pick == 0, copy0, copy1)
                a = a ^ (rng.random(n_elig) < ERROR)
                return np.where(pres_mask, 2 * a, 3).astype(np.uint8)

            X = (rng.random(n_elig) < p_loc).astype(np.uint8)
            Y = (rng.random(n_elig) < p_loc).astype(np.uint8)

            c_sim = np.empty_like(c_use)
            K_use = c_use.shape[0]
            for j in range(K_use):
                bg = (rng.random(n_elig) < p_loc).astype(np.uint8)
                if regime == "mixed_copy" and j == K_use - 1:
                    c0 = Y
                elif regime == "mixed_copy" and j == K_use - 2:
                    c0 = np.where(e_block < n_blocks // 2, X, (rng.random(n_elig) < p_loc).astype(np.uint8))
                else:
                    c0 = X
                c_sim[j] = draw_person(c0, bg, c_use[j] != 3)

            t_sim = draw_person(X, (rng.random(n_elig) < p_loc).astype(np.uint8), t_use != 3)
            opp_sim = draw_person(Y, (rng.random(n_elig) < p_loc).astype(np.uint8), t_nat != 3)
            half_sim = draw_person(
                np.where(e_block < n_blocks // 2, X, (rng.random(n_elig) < p_loc).astype(np.uint8)),
                (rng.random(n_elig) < p_loc).astype(np.uint8),
                t_nat != 3,
            )
            p78_sim = draw_person(
                np.where(e_block < n_blocks - 2, X, (rng.random(n_elig) < p_loc).astype(np.uint8)),
                (rng.random(n_elig) < p_loc).astype(np.uint8),
                t_nat != 3,
            )

            n_dec = min(MAX_CTRL_DECOYS, s_dos.shape[0])
            dec_pres = s_dos[:n_dec] != 3
            dec_a = (rng.random((n_dec, n_elig)) < p_loc[None, :]).astype(np.uint8)
            dec_a = dec_a ^ (rng.random((n_dec, n_elig)) < ERROR)
            dec_sim = np.where(dec_pres, 2 * dec_a, 3).astype(np.uint8)

            cand_sim = np.vstack([t_sim[None, :], opp_sim[None, :], half_sim[None, :], p78_sim[None, :], dec_sim])
            sim_scores, _ = score_locus(c_sim, cand_sim, e_block, n_blocks, mu, var, is_rare, e=ERROR)
            for m in METHODS:
                sv = sim_scores[m]
                dec_s = sv[4:]
                ctrl_rows.append(dict(
                    regime=regime,
                    case=case["case"],
                    cohort=coh,
                    component=case["component"],
                    search_n=n_dec,
                    method=m,
                    score=f"{float(sv[0]):.8f}",
                    rank=int(1 + np.sum(dec_s > sv[0])),
                    max_decoy=f"{float(dec_s.max()):.8f}",
                    opp_score=f"{float(sv[1]):.8f}",
                    half_score=f"{float(sv[2]):.8f}",
                    p78_score=f"{float(sv[3]):.8f}",
                ))

    return avail_rows, hist_rows, ctrl_rows


def write_tsv_gz(path, rows):
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    with path.open("wb") as raw, gzip.GzipFile(filename=path.name, mode="wb", fileobj=raw, mtime=0) as gz:
        gz.write(buf.getvalue().encode("utf-8"))


def run_scoring(plan_path, panel_dir, out_dir, workers=6, verify_npz=False):
    pins = load_pins()
    plan = json.loads(plan_path.read_text(encoding="utf-8"))

    # Verify markers.snp and optionally panel.npz
    markers_path = panel_dir / "markers.snp"
    m_pin = pins["merged_45panel/markers.snp"]
    require(markers_path.stat().st_size == int(m_pin["bytes"]), "markers.snp size mismatch")
    checked(markers_path.read_bytes(), m_pin["sha256"], "merged_45panel/markers.snp")

    npz_path = panel_dir / "panel.npz"
    n_pin = pins["merged_45panel/panel.npz"]
    require(npz_path.stat().st_size == int(n_pin["bytes"]), "panel.npz size mismatch")
    if verify_npz:
        from records import digest
        require(digest(npz_path) == n_pin["sha256"], "panel.npz SHA-256 mismatch")

    tv_map = load_tv_map(markers_path)
    with np.load(npz_path) as z:
        packed = z["packed_mat"]

    _STATE.clear()
    _STATE.update(packed=packed, tv_map=tv_map, pools=plan["pools"], window_cm=plan["window_cm"])

    tasks = []
    for track in ("clique_carriers", "parent_withheld"):
        for case in plan["tracks"][track]:
            tasks.append((track, case))

    if workers > 1:
        with mp.get_context("fork").Pool(workers) as pool:
            results = pool.map(_score_case, tasks, chunksize=2)
    else:
        results = [_score_case(t) for t in tasks]

    avail_all, hist_all, ctrl_all = [], [], []
    for av, hi, ct in results:
        avail_all.extend(av)
        hist_all.extend(hi)
        ctrl_all.extend(ct)

    out_dir.mkdir(parents=True, exist_ok=True)
    write_tsv_gz(out_dir / "availability.tsv.gz", avail_all)
    write_tsv_gz(out_dir / "historical.tsv.gz", hist_all)
    write_tsv_gz(out_dir / "controls.tsv.gz", ctrl_all)
    print(f"Wrote {len(avail_all)} availability, {len(hist_all)} historical and {len(ctrl_all)} control rows.")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--plan", type=Path, required=True)
    cli.add_argument("--panel-dir", type=Path, required=True)
    cli.add_argument("--out", type=Path, required=True)
    cli.add_argument("--workers", type=int, default=6)
    cli.add_argument("--verify-npz", action="store_true")
    args = cli.parse_args()
    run_scoring(args.plan, args.panel_dir, args.out, workers=args.workers, verify_npz=args.verify_npz)


if __name__ == "__main__":
    main()
