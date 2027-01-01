"""Standard-library verifier for the Archaic Hominin & Ancestral Outgroup audit (Track 2).

Checks frozen input SHA-256 pins, pre-registered design digest, orientation and replicate QC,
Tier 2 Ensembl GRCh37 e71 EPO >= 99.0% concordance gate, chr21/22 worker-vs-serial byte
determinism, strict Ctrl 2 matching tolerances (<= 0.25 log bp, <= 0.05 cM, <= 0.02 MAF),
decision-gate consistency, and path hygiene without importing NumPy.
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

EXPECTED_DESIGN_SHA256 = "e3a71a937446457f9bae96f13d9726f446bb60d3cc88660ed5ef1c2190b8c157"
EXPECTED_JSON_SHA256 = "a85b71ddd99551a64220a2a89412d90d6fabcc9555b98bedaf2a51caf9947d98"
EXPECTED_EPO_TAR_SHA256 = "5ec0d8bb169ea820f737492ee07e9a3d07063c0e4bc1449e65cc5588043e5a0f"
EXPECTED_PINS = {
    "store_manifest": "91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41",
    "collection": "5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b",
    "merge_manifest": "8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33",
    "markers_snp": "8ded7425997160914c2f9b6e31350a6c1d9a6b9467daaca06fb66043f9a406d0",
    "aadr_2m_snp": "8ded7425997160914c2f9b6e31350a6c1d9a6b9467daaca06fb66043f9a406d0",
    "study73_all_rare_haplotypes_tsv": "66fc51eb0dd8132f3e15233e789d3fc1d1ca7335d76172a4f6d9986ac30d2c58",
    "study91_core_triage_tsv": "7656b95b6c05a65ea3c198ac1844fb1edd58894d4db951a5f1917f5ed0dae0eb",
}

PRIVATE_PATH_RE = re.compile(r"/home/|/Users/|/mnt/|/Volumes/")


def _sha256(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def _require(cond: bool, msg: str) -> None:
    if not cond:
        raise ValueError(msg)


def verify(report_json: Path, *, check_json_hash: bool = True) -> dict[str, object]:
    design_path = AUDITS / "ARCHAIC_DESIGN.md"
    _require(design_path.is_file(), f"Missing {design_path}")
    _require(_sha256(design_path) == EXPECTED_DESIGN_SHA256, "ARCHAIC_DESIGN.md SHA-256 mismatch")

    _require(report_json.is_file(), f"Missing {report_json}")
    raw_text = report_json.read_text(encoding="utf-8")
    _require(PRIVATE_PATH_RE.search(raw_text) is None, "Private host path leaked into archaic.json")

    actual_json_sha = _sha256(report_json)
    if check_json_hash:
        _require(actual_json_sha == EXPECTED_JSON_SHA256, f"JSON SHA-256 mismatch: {actual_json_sha}")

    data = json.loads(raw_text)
    _require(data.get("design_file") == "ARCHAIC_DESIGN.md", "Unexpected design_file")
    _require(data.get("design_sha256") == EXPECTED_DESIGN_SHA256, "Embedded design digest mismatch")
    _require(data["config"]["chroms"] == list(range(1, 23)), "Expected all 22 autosomes")
    _require(len(data["config"]["unpeeked_18_chroms"]) == 18, "Expected 18 unpeeked autosomes")
    _require(
        data["config"]["ssa_cohort_n_cat_ref"] < data["config"]["ssa_cohort_n_all"],
        "Expected SSA frequency pool restricted strictly to catalog + reference",
    )

    pins = data["pins"]
    for key, expected in EXPECTED_PINS.items():
        _require(pins.get(key) == expected, f"Input pin mismatch for {key}: {pins.get(key)}")

    # Orientation & replicate QC
    qc = data["qc"]
    ust = qc["orientation_controls"]["Ust_Ishim.DG"]
    _require(ust["hom_opp"] == 0 and ust["hom_agree_frac"] == 1.0, "Ust_Ishim orientation QC mismatch")
    for rep_k in (
        "AltaiNeanderthal.DG__vs__AltaiNeanderthal_snpAD.DG",
        "Denisova3.DG__vs__Denisova3_snpAD.DG",
        "Chagyrskaya8.DG__vs__Chagyrskaya8.SG",
    ):
        rec = qc["replicate_concordance"][rep_k]
        _require(rec["exact_concordance"] >= 0.99 and rec["opposite_homozygotes"] == 0, f"Replicate QC failed: {rep_k}")

    # Tier 2 EPO validation gate
    t2 = data["tier2_epo_e71"]
    _require(t2.get("included") is True, "Tier 2 EPO missing")
    _require(t2.get("epo_tar_sha256") == EXPECTED_EPO_TAR_SHA256, "Tier 2 EPO tar SHA-256 mismatch")
    t2_tv = t2["concordance_on_unmasked_tv"]
    _require(t2_tv["concordance"] >= 0.99 and t2_tv["n_overlap"] == 121394 and t2_tv["n_agree"] == 121393, "Tier 2 TV concordance mismatch")

    # Byte-identical serial determinism on chr 21, 22
    det = data["serial_determinism"]
    _require(det.get("all_byte_identical") is True, "Worker vs serial determinism failed")
    _require(sorted(det.get("checked_chroms", [])) == [21, 22], "Expected chr21 and chr22 checks")
    for ch in ("chr21", "chr22"):
        rec = det["chrom_digests"][ch]
        _require(rec["byte_identical"] is True and rec["worker_sha256"] == rec["serial_sha256"], f"Digest mismatch on {ch}")

    # Module A1 accounting invariants
    for tname in ("tier1_ape_strict", "tier12_epo_e71"):
        rc = data["module_a1"][tname]["rare_clusters_3131"]
        _require(sum(rc["counts_all"].values()) == 3131, f"Rare cluster count mismatch on {tname}")
        _require(rc["shuffled_null_m3"]["p_archaic_derived"] <= 0.005, f"Shuffled null failed on {tname}")

    # Module A2 strict Ctrl 2 tolerance enforcement & decision gates
    for tname in ("tier1_ape_strict", "tier12_epo_e71"):
        for scope in ("unpeeked_18_autosomes", "all_22_autosomes"):
            c2 = data["module_a2"][tname][scope]["ctrl2_spacing_matched"]
            tol = c2["tolerances"]
            bal = c2["balance"]
            _require(tol == {"max_log_bp_diff": 0.25, "max_cm_diff": 0.05, "max_maf_diff": 0.02}, f"Relaxed Ctrl 2 tolerances on {tname}/{scope}")
            _require(bal["max_abs_log_bp_diff"] <= 0.25 + 1e-6, f"Ctrl 2 log_bp exceeded 0.25 on {tname}/{scope}")
            _require(bal["max_abs_cm_diff"] <= 0.05 + 1e-6, f"Ctrl 2 cm exceeded 0.05 on {tname}/{scope}")
            _require(bal["max_abs_maf_diff"] <= 0.02 + 1e-6, f"Ctrl 2 maf exceeded 0.02 on {tname}/{scope}")
            _require(
                c2["both_pass"] + c2["arch_only_pass"] == c2["arch_matched_pass"]
                and c2["both_pass"] + c2["ctrl2_only_pass"] == c2["n_pairs_pass"],
                f"Ctrl 2 contingency table mismatch on {tname}/{scope}",
            )

    gates = data["decision_gates"]
    _require(gates["gate_a2b_tier2_epo_concordance"]["passed"] is True, "Gate A2b flag mismatch")
    _require(gates["gate_a2a_tier12_epo_e71_unpeeked18"]["passed"] is True, "Gate A2a Tier 1+2 flag mismatch")
    _require(gates["gate_a2a_tier1_ape_strict_unpeeked18"]["passed"] is False, "Gate A2a Tier 1 honest status mismatch")
    _require(len(data["epas1_tmem247_20_sites"]) == 20, "Expected 20 EPAS1/TMEM247 sites")

    # Verify markdown report has no private paths when present
    md_path = AUDITS / "ARCHAIC.md"
    if md_path.is_file():
        _require(PRIVATE_PATH_RE.search(md_path.read_text(encoding="utf-8")) is None, "Private path in ARCHAIC.md")

    return {
        "status": "ok",
        "json_sha256": actual_json_sha,
        "design_sha256": EXPECTED_DESIGN_SHA256,
        "epo_tar_sha256": EXPECTED_EPO_TAR_SHA256,
        "serial_determinism": True,
        "gate_a2b_epo": gates["gate_a2b_tier2_epo_concordance"]["passed"],
        "gate_a2a_tier12_unpeeked18": gates["gate_a2a_tier12_epo_e71_unpeeked18"]["passed"],
        "gate_a2a_tier1_unpeeked18": gates["gate_a2a_tier1_ape_strict_unpeeked18"]["passed"],
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--json", type=Path, default=AUDITS / "archaic.json")
    parser.add_argument("--skip-json-hash", action="store_true")
    args = parser.parse_args()
    res = verify(args.json, check_json_hash=not args.skip_json_hash)
    print(json.dumps(res, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
