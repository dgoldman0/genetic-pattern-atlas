"""Standard-library verifier for the Copy-Constrained Close-Kin Sparsity Repair audit (Module C).

Checks frozen input SHA-256 pins, pre-registered design digest, chr21/22 worker-vs-serial
byte determinism, unpeeked chr1-20 vs full 22-autosome consistency, decision gate logic,
separate 5d425938 refit sensitivity isolation, and path hygiene without importing NumPy.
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

EXPECTED_DESIGN_SHA256 = "dfc3ad4b3a9003a29373919b5073ee99a3152866f0e6db9ddc47cc9df8716625"
EXPECTED_JSON_SHA256 = "9ea271d4fc17d9ec1864a1cfabf78a242808465764ee950cc6ba4ea8011a3c66"
EXPECTED_PINS = {
    "store_manifest": "91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41",
    "collection": "5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b",
    "merge_manifest": "8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33",
    "markers_snp": "8ded7425997160914c2f9b6e31350a6c1d9a6b9467daaca06fb66043f9a406d0",
    "study73_all_rare_haplotypes_tsv": "66fc51eb0dd8132f3e15233e789d3fc1d1ca7335d76172a4f6d9986ac30d2c58",
}

PRIVATE_PATH_RE = re.compile(r"/home/|/Users/|/mnt/|/Volumes/")


def _sha256(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def _require(cond: bool, msg: str) -> None:
    if not cond:
        raise ValueError(msg)


def verify(report_json: Path, *, check_json_hash: bool = True) -> dict[str, object]:
    design_path = AUDITS / "KIN_REPAIR_DESIGN.md"
    _require(design_path.is_file(), f"Missing {design_path}")
    _require(_sha256(design_path) == EXPECTED_DESIGN_SHA256, "KIN_REPAIR_DESIGN.md SHA-256 mismatch")

    _require(report_json.is_file(), f"Missing {report_json}")
    raw_text = report_json.read_text(encoding="utf-8")
    _require(PRIVATE_PATH_RE.search(raw_text) is None, "Private host path leaked into kin_repair.json")

    actual_json_sha = _sha256(report_json)
    if check_json_hash:
        _require(actual_json_sha == EXPECTED_JSON_SHA256, f"JSON SHA-256 mismatch: {actual_json_sha}")

    data = json.loads(raw_text)
    _require(data.get("design_file") == "KIN_REPAIR_DESIGN.md", "Unexpected design_file")
    _require(data.get("design_sha256") == EXPECTED_DESIGN_SHA256, "Embedded design digest mismatch")
    _require(data["config"]["chroms"] == list(range(1, 23)), "Expected all 22 autosomes")

    pins = data["pins"]
    for key, expected in EXPECTED_PINS.items():
        _require(pins.get(key) == expected, f"Input pin mismatch for {key}: {pins.get(key)}")

    det = data["serial_determinism"]
    _require(det.get("all_byte_identical") is True, "Worker vs serial determinism failed")
    _require(sorted(det.get("checked_chroms", [])) == [21, 22], "Expected chr21 and chr22 checks")
    for ch in ("chr21", "chr22"):
        rec = det["chrom_digests"][ch]
        _require(rec["byte_identical"] is True and rec["worker_sha256"] == rec["serial_sha256"], f"Digest mismatch on {ch}")

    # Module C1 unpeeked chr1-20 invariants
    c1_u = data["module_c1_unpeeked_chr1_20"]["parental_blocks"]["2cm"]
    _require(c1_u["all_fit"]["n_components"] == 42, "Unexpected all_fit component count")
    _require(c1_u["excl_top2_carpathian"]["n_components"] == 40, "Unexpected excl_top2 component count")
    _require(c1_u["leave_carpathian_out"]["n_components"] == 34, "Unexpected leave_carpathian_out component count")
    lco_w = c1_u["leave_carpathian_out"]["brier"]["whole"]["sib_exch_vs_best_child"]
    lco_g = c1_u["leave_carpathian_out"]["brier"]["gap"]["sib_exch_vs_ref"]
    _require(lco_w["comp_wins_a"] == 34 and lco_w["p_a_lt_b"] <= 0.01, "Expected Gate C1a whole-block pass")
    _require(lco_g["comp_wins_a"] == 34 and lco_g["p_a_lt_b"] <= 0.01, "Expected Gate C1a gap pass")

    # Module C1b co-parent conditioning invariants
    c1b_lco = data["module_c1_unpeeked_chr1_20"]["coparent_couples_2cm"]["leave_carpathian_out"]
    _require(c1b_lco["n_components"] == 7, "Unexpected C1b leave-Carpathian-out component count")
    _require(c1b_lco["brier"]["whole"]["coparent_exch_vs_sib_exch"]["p_a_lt_b"] <= 0.01, "Expected C1b co-parent gain")

    # Module C2 invariants & complete decision-gate verification
    gates = data["decision_gates"]
    g_c1a = gates["gate_c1a_unpeeked_chr1_20_2cm_leave_carp"]
    _require(g_c1a["passed"] is True, "Gate C1a flag mismatch")
    for k_p, k_w in (
        ("whole_vs_best_child_p", "whole_vs_best_child_win_frac"),
        ("whole_vs_unrel_k_p", "whole_vs_unrel_k_win_frac"),
        ("gap_vs_best_child_p", "gap_vs_best_child_win_frac"),
        ("gap_vs_unrel_k_p", "gap_vs_unrel_k_win_frac"),
    ):
        _require(g_c1a[k_p] <= 0.01 and g_c1a[k_w] >= 0.70, f"Gate C1a sub-check failed: {k_p}/{k_w}")

    g_c1b = gates["gate_c1b_copy_state_and_coparent"]
    _require(g_c1b["coparent_exch_beats_uncond_exch_p01"] is True, "Gate C1b coparent mismatch")
    _require(g_c1b["unconditioned_copy_state_beats_exch_p01"] is False, "Gate C1b copy-state mismatch")
    _require(g_c1b["coparent_copy_state_beats_coparent_exch_p01"] is False, "Gate C1b coparent copy-state mismatch")

    g_c2a = gates["gate_c2a_ibd_mini_y_repair_leave_carp"]
    _require(g_c2a["passed"] is False, "Gate C2a honest status mismatch")
    _require(g_c2a["n_required"] == 16 and len(g_c2a["checks"]) == 16, "Expected all 16 pre-registered Gate C2a checks")
    _require(
        g_c2a["n_passed"] == sum(1 for v in g_c2a["checks"].values() if v["passed_p01"]),
        "Gate C2a n_passed recount mismatch",
    )

    # Module C2b 20-SNP frequency-matched control presence
    c2b = data["module_c2"]["module_c2b_trio_controls"]["sets"]
    for sname in ("deep31", "reg29"):
        _require("freq_matched_single_snp_mean20" in c2b[sname], f"Missing 20-SNP control for {sname}")

    # Verify refit sensitivity slice stayed separate
    refit = data["refit_5d425938_sensitivity"]
    _require(refit.get("included") is True, "Missing refit sensitivity slice")
    _require(refit["n_focal_multi_ibd_all"] == 411 and refit["n_multi_child_parents"] == 159, "Unexpected refit counts")

    # Verify markdown report has no private paths when present
    md_path = AUDITS / "KIN_REPAIR.md"
    if md_path.is_file():
        _require(PRIVATE_PATH_RE.search(md_path.read_text(encoding="utf-8")) is None, "Private path in KIN_REPAIR.md")

    return {
        "status": "ok",
        "json_sha256": actual_json_sha,
        "design_sha256": EXPECTED_DESIGN_SHA256,
        "serial_determinism": True,
        "gate_c1a": gates["gate_c1a_unpeeked_chr1_20_2cm_leave_carp"]["passed"],
        "gate_c2a": gates["gate_c2a_ibd_mini_y_repair_leave_carp"]["passed"],
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--json", type=Path, default=AUDITS / "kin_repair.json")
    parser.add_argument("--skip-json-hash", action="store_true")
    args = parser.parse_args()
    res = verify(args.json, check_json_hash=not args.skip_json_hash)
    print(json.dumps(res, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
