"""Standard-library verifier for the Pattern Persistence Scale audit (Modules A, B, D).

Checks every frozen input SHA-256 pin, design digest, chr21/22 worker-vs-serial byte
determinism, split isolation counts, pre-registered calibration anchors, power-gate
status, Study 37/66 sensitivity parity, and path hygiene without importing NumPy.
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

EXPECTED_DESIGN_SHA256 = "78ce1ed32f6402dd49e07c10d6b76678b7b453e10c0e37ace1ef594ff3997466"
EXPECTED_JSON_SHA256 = "34ba75e658f6cca482796e2bcda51bf35008c4368c4e9033b87fcaba4b7659fb"
EXPECTED_PINS = {
    "store_manifest": "91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41",
    "collection": "5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b",
    "history_graph_sha256": "f77344056d877460301d2c17b28b0122cee5df5254a5ff83a65c8658a02c0f6f",
    "hierarchical_json_sha256": "c1932ca844d86460759d95fad50d5dc6f0454023b3ccef6d39896755735c4168",
    "mini_y_cores_tsv_sha256": "98c18d1c5fd50f8a57dc6a11fac9e65f142ff02ac56856d6b2549ab110c737f6",
    "study73_tsv_sha256": "66fc51eb0dd8132f3e15233e789d3fc1d1ca7335d76172a4f6d9986ac30d2c58",
    "study37_leads_sha256": "65220e00f2f3f40ff197c9dc2d5d3d8c8c5eba9a06bc577bb5c7b63f40361aa2",
    "study37_windows_sha256": "1d1ea1bff04f488b19efaf898ebc4eea94b5a575ca73da5a68d0b26570383071",
}

PRIVATE_PATH_RE = re.compile(r"/home/|/Users/|/mnt/|/Volumes/")


def _sha256(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def _require(cond: bool, msg: str) -> None:
    if not cond:
        raise ValueError(msg)


def verify(report_json: Path, *, check_json_hash: bool = True) -> dict[str, object]:
    design_path = AUDITS / "PERSISTENCE_SCALE_DESIGN.md"
    _require(design_path.is_file(), f"Missing {design_path}")
    _require(_sha256(design_path) == EXPECTED_DESIGN_SHA256, "Design file SHA-256 mismatch")

    _require(report_json.is_file(), f"Missing {report_json}")
    actual_json_sha = _sha256(report_json)
    if check_json_hash:
        _require(actual_json_sha == EXPECTED_JSON_SHA256, f"Report JSON SHA-256 mismatch: {actual_json_sha}")

    data = json.loads(report_json.read_text(encoding="utf-8"))
    _require(data.get("audit") == "persistence_scale", "Unexpected audit tag")
    _require(data.get("design_sha256") == EXPECTED_DESIGN_SHA256, "Embedded design digest mismatch")
    _require(data.get("chroms") == list(range(1, 23)), "Expected all 22 autosomes")

    inputs = data["inputs"]
    for key, expected in EXPECTED_PINS.items():
        _require(inputs.get(key) == expected, f"Input pin mismatch for {key}: {inputs.get(key)}")

    # Determinism check (chr21 & chr22 worker vs in-process serial)
    det = data["serial_determinism"]
    _require(det.get("all_byte_identical") is True, "Worker vs serial determinism check failed")
    _require(sorted(det.get("checked_chroms", [])) == [21, 22], "Expected chr21 and chr22 determinism checks")
    for ch in ("21", "22"):
        rec = det["digests"][ch]
        _require(rec["identical"] is True and rec["worker"] == rec["serial"], f"Digest mismatch on chr{ch}")

    # Cohort & split-isolation invariants
    inv = data["cohort_inventory"]
    _require(inv["n_total_atlas"] == 13152, "Unexpected Atlas total")
    _require(inv["n_catalog"] + inv["n_reference"] + inv["n_fit"] == inv["n_total_atlas"], "Split sum mismatch")
    _require(inv["n_catalog"] == 8273 and inv["n_reference"] == 2069 and inv["n_fit"] == 2810, "Split counts changed")
    _require(inv["n_conservative_components"] == 10529, "Unexpected conservative component count")
    _require(inv["n_directed_pc_fit"] == 623 and inv["n_full_sibs_fit"] == 441, "Unexpected pedigree edge counts")
    _require(inv["n_ibd_segments_atlas"] == 7024, "Unexpected IBD segment count")

    # Module A: cis anchors & trans scale calls across all slices
    mod_a = data["module_a"]
    for slice_name in (
        "primary_component_equalized",
        "sensitivity_pair_uniform",
        "sensitivity_fit_only_s4_s5",
        "sensitivity_leave_carpathian_out",
    ):
        sl = mod_a[slice_name]
        for mode in ("raw", "adj"):
            for cname in ("mini_y_47", "study73_tier1", "local_comb_cis"):
                cd = sl["cis_classes"][mode][cname]
                _require(
                    cd["scale_call"]["primary_scale"] == "S0_copy",
                    f"Cis anchor {cname} ({slice_name}/{mode}) did not call S0_copy",
                )
                _require(
                    cd["cross"]["contrasts"]["S0_ibd_vs_S0_non_ibd"]["delta"] > 0.0,
                    f"Cis anchor {cname} ({slice_name}/{mode}) lost IBD > non-IBD excess",
                )

    prim = mod_a["primary_component_equalized"]
    # Class 4 adjusted matched null stays near zero across every rung S1..S5
    null_adj_scales = prim["trans_pools"]["adj"]["matched_null_trans"]["cross"]["scales"]
    for s_name in ("S1", "S2", "S3", "S4", "S5"):
        _require(abs(null_adj_scales[s_name]["r"]) < 0.01, f"Matched null adj exceeded 0.01 at {s_name}")

    # Carpathian 6-chr core and 9ef3 call S4_community in primary raw, supported by site-label perm
    _require(prim["trans_pools"]["raw"]["carpathian_6chr_core"]["scale_call"]["primary_scale"] == "S4_community", "Core raw call mismatch")
    _require(prim["trans_individual"]["raw"]["hpat_685c92bd9ef3"]["scale_call"]["primary_scale"] == "S4_community", "9ef3 raw call mismatch")
    _require(prim["permutations"]["raw"]["hpat_45081b20fea5"]["S4_vs_S5_site_label_perm"]["perm_p_gt"] <= 0.01, "Core S4>S5 perm mismatch")
    _require(prim["permutations"]["raw"]["hpat_685c92bd9ef3"]["S4_vs_S5_site_label_perm"]["perm_p_gt"] <= 0.01, "9ef3 S4>S5 perm mismatch")

    # Pooled active biographies call S5_population in both raw and adj
    for mode in ("raw", "adj"):
        ab = prim["trans_pools"][mode]["active_wired_biographies"]
        _require(ab["scale_call"]["primary_scale"] == "S5_population", f"Active bios ({mode}) call mismatch")
        _require(ab["cross"]["contrasts"]["S2_vs_S4"]["delta"] <= 0.0, f"Active bios ({mode}) S2_vs_S4 unexpectedly positive")

    # Module B: nuclear gene-dropping & pre-unblinding power gate
    mb_full = data["module_b"]["full_archive"]
    _require(mb_full["n_multi_child_parents"] == 159 and mb_full["n_children_of_multi_parents"] == 408, "Nuclear parent counts mismatch")
    ab_b = mb_full["active_biographies"]
    _require(ab_b["n_cases"] == 142 and ab_b["n_components"] == 10, "Module B primary case counts mismatch")
    _require(ab_b["raw_counts"]["sibship_union_ge2_count"] == 61, "Module B union count mismatch")
    _require(ab_b["summary"]["component_equalized"]["vs_null2_spec_raw"]["p_gt"] <= 0.01, "Module B Null 2 check mismatch")
    _require(ab_b["summary"]["component_equalized"]["vs_null3a_spec_raw"]["p_two_sided"] > 0.05, "Module B Null 3a passive check mismatch")
    mg = mb_full["multigen_3gen"]
    _require(mg["power_gate"]["passed_80pct"] is False and mg["status"] == "underpowered_descriptive_only", "Power gate status mismatch")

    # Module D: Carpathian contrast & Study 37/66 sensitivity parity
    md = data["module_d"]
    _require(md["carpathian_four_cemetery_contrast"]["Mödling"]["patterns"]["hpat_685c92bd9ef3"]["n_ge2_held"] == 0, "Mödling 9ef3 count mismatch")
    s37 = md["study37_study66_date_gap_sensitivity"]
    _require(s37["reproduced_orig_rkf_exported_pairs"] == 508, "Study 37 original 508 reproduction mismatch")
    _require(s37["newly_qualifying_after_study66_dates"] == 63, "Study 66 newly qualifying 63 mismatch")
    _require(s37["newly_qualifying_both_in_atlas"] == 62, "Study 66 Atlas 62 mismatch")
    _require(s37["newly_qualifying_known_pc"] == 22, "Study 66 known PC 22 mismatch")
    _require(s37["newly_qualifying_connecting_distinct_frozen_components"] == 0, "Unexpected component merge in sensitivity")

    # Path hygiene check across study artifacts
    for rel in (
        "audits/PERSISTENCE_SCALE_DESIGN.md",
        "audits/PERSISTENCE_SCALE.md",
        "audits/persistence_scale.py",
        "audits/verify_persistence_scale.py",
        "pattern_atlas/models/persistence_scale.py",
        "tests/test_persistence_scale.py",
    ):
        fp = ROOT / rel
        if fp.is_file():
            txt = fp.read_text(encoding="utf-8")
            # Exclude the regex pattern literal itself inside this verifier
            check_txt = txt.replace(r"/home/|/Users/|/mnt/|/Volumes/", "") if fp.name == "verify_persistence_scale.py" else txt
            _require(PRIVATE_PATH_RE.search(check_txt) is None, f"Private machine path detected in {rel}")

    return {
        "ok": True,
        "report_sha256": actual_json_sha,
        "design_sha256": EXPECTED_DESIGN_SHA256,
        "cis_s0_copy_all_slices": True,
        "carpathian_core_s4_community": True,
        "module_b_cases": ab_b["n_cases"],
        "multigen_power_max": mg["power_gate"]["max_power"],
        "study37_sensitivity_pairs": [s37["reproduced_orig_rkf_exported_pairs"], s37["newly_qualifying_after_study66_dates"]],
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Verify persistence_scale audit invariants (stdlib only).")
    parser.add_argument("--report", type=Path, default=AUDITS / "persistence_scale.json")
    parser.add_argument("--skip-json-hash", action="store_true")
    args = parser.parse_args(argv)
    summary = verify(args.report, check_json_hash=not args.skip_json_hash)
    print(json.dumps(summary, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
