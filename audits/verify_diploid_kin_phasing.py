"""Standard-library verifier for the Karasuk-3 Diploid Quartet Phasing & Heterozygote
Recovery dossier (`audits/diploid_kin_phasing.json`).

Checks frozen input SHA-256 pins, expected JSON SHA-256 digest, archive-wide `2 / 159`
diploid multi-child parent census, `.DG` quartet Mendelian error rate (< 1%), exact
symmetry of exchangeable models (`0 / 0` phased pairs), positive two-copy phasing
concordance and oracle superiority across both `capture_AG` and `shotgun_SG` regimes,
and path hygiene without importing NumPy.
"""
from __future__ import annotations

import argparse
from hashlib import sha256
import json
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[1]
AUDITS = ROOT / "audits"

EXPECTED_JSON_SHA256 = "d5e91a220e520d6a88b57d237c734484cdc1e5ba681d3cb54c92699848e14b65"
EXPECTED_PINS = {
    "store_manifest": "91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41",
    "collection": "5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b",
    "merge_manifest": "8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33",
    "markers_snp": "8ded7425997160914c2f9b6e31350a6c1d9a6b9467daaca06fb66043f9a406d0",
    "aadr_2m_snp": "8ded7425997160914c2f9b6e31350a6c1d9a6b9467daaca06fb66043f9a406d0",
    "aadr_2m_ind": "90f4afa19115bcbacc65ad5c4cf149a80cf8b9cd7d622cf0591da64ff0e3fe8b",
}

PRIVATE_PATH_RE = re.compile(r"/home/|/Users/|/mnt/|/Volumes/")


def _sha256(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def _require(cond: bool, msg: str) -> None:
    if not cond:
        raise ValueError(msg)


def verify(report_json: Path, *, check_json_hash: bool = True) -> dict[str, object]:
    _require(report_json.is_file(), f"Missing {report_json}")
    raw_text = report_json.read_text(encoding="utf-8")
    _require(PRIVATE_PATH_RE.search(raw_text) is None, "Private host path leaked into diploid_kin_phasing.json")

    actual_json_sha = _sha256(report_json)
    if check_json_hash:
        _require(actual_json_sha == EXPECTED_JSON_SHA256, f"JSON SHA-256 mismatch: {actual_json_sha}")

    data = json.loads(raw_text)
    pins = data["pins"]
    for key, expected in EXPECTED_PINS.items():
        _require(pins.get(key) == expected, f"Input pin mismatch for {key}: {pins.get(key)}")

    # Archive diploid census (honest single-component scope)
    census = data["archive_diploid_census"]
    _require(census["total_fit_multi_child_parents"] == 159, "Unexpected total_fit_multi_child_parents")
    _require(census["true_diploid_multi_child_parents"] == 2, "Unexpected true_diploid_multi_child_parents")
    _require(census["independent_diploid_multi_child_components"] == 1, "Expected single independent component")
    _require(census["quartet_ids"] == ["I3950", "I3388", "I3949", "I6714"], "Unexpected quartet_ids")

    # .DG quartet assay and Mendelian QC
    qc = data["quartet_qc"]
    assays = qc["assay_tv_callability_and_het"]
    for mid in ("I3950", "I3388", "I3949", "I6714"):
        _require(assays[f"{mid}.DG"]["het_frac"] >= 0.11, f"Expected diploid heterozygosity for {mid}.DG")
        _require(assays[f"{mid}.AG"]["het_tv"] == 0, f"Expected pseudohaploid calls for {mid}.AG")
        _require(assays[f"{mid}.SG"]["het_tv"] == 0, f"Expected pseudohaploid calls for {mid}.SG")
    for cid in ("I3949", "I6714"):
        mrec = qc["dg_mendelian_error_check"][cid]
        _require(mrec["n_trio_called_tv"] > 270000 and mrec["mendelian_error_rate"] < 0.01, f"Mendelian QC failed for {cid}")

    # Regime checks across capture_AG and shotgun_SG
    regimes = data["regimes"]
    for rname in ("capture_AG", "shotgun_SG"):
        reg = regimes[rname]
        _require(reg["n_blocks"] == 3512 and reg["n_sites"] == 581791 and reg["n_true_hets"] == 73708, f"Block/site count mismatch on {rname}")
        by_st = reg["by_true_copy_state"]
        _require(
            by_st["true_opp_copy"]["n_blocks"] == 1552
            and by_st["true_same_copy"]["n_blocks"] == 1387
            and by_st["mixed_or_recomb"]["n_blocks"] == 573,
            f"True copy-state block partition mismatch on {rname}",
        )
        # Verify confusion matrix totals match true_opp_copy + true_same_copy
        conf = reg["copy_classifier_confusion"]
        _require(
            conf["true_opp_copy__opp_copy"] + conf["true_opp_copy__same_copy"] == 1552
            and conf["true_same_copy__opp_copy"] + conf["true_same_copy__same_copy"] == 1387,
            f"Copy-classifier confusion totals mismatch on {rname}",
        )

        # Core directional ordering on 3-state Brier & het Brier
        ov = reg["overall_metrics"]
        _require(
            ov["unrel_k"]["brier_3state"] > ov["ref"]["brier_3state"]
            > ov["best_child"]["brier_3state"] > ov["sib_exch"]["brier_3state"]
            > ov["coparent_exch"]["brier_3state"] > ov["coparent_oracle_copy"]["brier_3state"],
            f"Unexpected overall 3-state Brier ordering on {rname}",
        )

        # Paired block bootstrap invariants
        cmp = reg["paired_block_comparisons"]
        _require(cmp["sib_exch_vs_best_child"]["all_blocks_brier_3state"]["p_lt_0"] <= 0.001, f"sib_exch vs best_child failed on {rname}")
        _require(cmp["coparent_exch_vs_sib_exch"]["all_blocks_brier_3state"]["p_lt_0"] <= 0.001, f"coparent_exch vs sib_exch failed on {rname}")
        _require(cmp["coparent_oracle_copy_vs_coparent_exch"]["all_blocks_brier_3state"]["p_lt_0"] <= 0.001, f"oracle vs exch failed on {rname}")
        _require(cmp["sib_copy_vs_sib_exch"]["opp_copy_blocks_brier_3state"]["p_lt_0"] <= 0.001, f"sib_copy opp-copy gain failed on {rname}")
        _require(cmp["coparent_copy_vs_coparent_exch"]["opp_copy_blocks_brier_3state"]["p_lt_0"] <= 0.005, f"coparent_copy opp-copy gain failed on {rname}")

        # Exchangeable models must produce 0/0 phased pairs; copy-state models must break symmetry
        ph = reg["two_copy_phasing_on_true_opp_blocks"]
        for exch_k in ("sib_exch", "coparent_exch"):
            for ck in ("conf_00", "conf_05", "conf_15", "conf_25"):
                _require(ph[exch_k][ck]["total_pairs"] == 0 and ph[exch_k][ck]["concordance"] is None, f"Exchangeable symmetry violated: {rname}/{exch_k}/{ck}")
        for cp_k in ("sib_copy", "coparent_copy", "coparent_oracle_copy"):
            _require(ph[cp_k]["conf_05"]["total_pairs"] > 30000 and ph[cp_k]["conf_05"]["concordance"] > 0.65, f"Phasing concordance too low on {rname}/{cp_k}")
            _require(ph[cp_k]["conf_25"]["total_pairs"] > 15000 and ph[cp_k]["conf_25"]["concordance"] > 0.80, f"High-conf phasing too low on {rname}/{cp_k}")

    # Verify markdown report has no private paths when present
    md_path = AUDITS / "DIPLOID_KIN_PHASING.md"
    if md_path.is_file():
        _require(
            PRIVATE_PATH_RE.search(md_path.read_text(encoding="utf-8")) is None,
            "Private path in DIPLOID_KIN_PHASING.md",
        )

    return {
        "status": "ok",
        "json_sha256": actual_json_sha,
        "archive_diploid_parents": f"{census['true_diploid_multi_child_parents']}/{census['total_fit_multi_child_parents']}",
        "capture_AG_sib_copy_conf25": regimes["capture_AG"]["two_copy_phasing_on_true_opp_blocks"]["sib_copy"]["conf_25"]["concordance"],
        "shotgun_SG_sib_copy_conf25": regimes["shotgun_SG"]["two_copy_phasing_on_true_opp_blocks"]["sib_copy"]["conf_25"]["concordance"],
        "shotgun_SG_oracle_conf25": regimes["shotgun_SG"]["two_copy_phasing_on_true_opp_blocks"]["coparent_oracle_copy"]["conf_25"]["concordance"],
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--json", type=Path, default=AUDITS / "diploid_kin_phasing.json")
    parser.add_argument("--skip-json-hash", action="store_true")
    args = parser.parse_args()
    res = verify(args.json, check_json_hash=not args.skip_json_hash)
    print(json.dumps(res, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
