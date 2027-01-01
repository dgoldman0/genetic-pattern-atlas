"""Standard-library verifier for the Archaic Trajectories, Gene Annotation, Non-Circular Bait,
and External Supplement audit.

Checks frozen input SHA-256 pins (archaic.json, UCSC hg19 ncbiRefSeq.txt.gz, catalog bundle),
expected JSON and supplement SHA-256 digests, `SupplementCatalog` manifest-pin validation and
census consistency, clean-review sensitivity counts, non-circular bait diagnostic invariants,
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
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from pattern_atlas.supplements import SupplementCatalog  # noqa: E402

EXPECTED_JSON_SHA256 = "94fd8e571170926c5ad5973f39ede1c7c9a67fed04e557abf51020e03762e08a"
EXPECTED_SUPPLEMENT_SHA256 = "1c547f7579902686fbd60e085865d1d93e54046d606731c1df0fce60b98a0acf"
EXPECTED_PINS = {
    "store_manifest": "91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41",
    "collection": "5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b",
    "merge_manifest": "8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33",
    "markers_snp": "8ded7425997160914c2f9b6e31350a6c1d9a6b9467daaca06fb66043f9a406d0",
    "archaic_json": "a85b71ddd99551a64220a2a89412d90d6fabcc9555b98bedaf2a51caf9947d98",
    "ncbi_refseq_hg19_txt_gz": "25d7be987073d8ecadb042da87837bfc469e432ec044353a5f28c8e9fa893238",
}

PRIVATE_PATH_RE = re.compile(r"/home/|/Users/|/mnt/|/Volumes/")


def _sha256(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def _require(cond: bool, msg: str) -> None:
    if not cond:
        raise ValueError(msg)


def verify(
    report_json: Path,
    supplement_json: Path,
    *,
    check_json_hash: bool = True,
) -> dict[str, object]:
    _require(report_json.is_file(), f"Missing {report_json}")
    _require(supplement_json.is_file(), f"Missing {supplement_json}")

    raw_text = report_json.read_text(encoding="utf-8")
    _require(PRIVATE_PATH_RE.search(raw_text) is None, "Private host path leaked into archaic_trajectories.json")
    supp_raw_text = supplement_json.read_text(encoding="utf-8")
    _require(PRIVATE_PATH_RE.search(supp_raw_text) is None, "Private host path leaked into archaic_supplement.json")

    actual_json_sha = _sha256(report_json)
    actual_supp_sha = _sha256(supplement_json)
    if check_json_hash:
        _require(actual_json_sha == EXPECTED_JSON_SHA256, f"JSON SHA-256 mismatch: {actual_json_sha}")
        _require(actual_supp_sha == EXPECTED_SUPPLEMENT_SHA256, f"Supplement SHA-256 mismatch: {actual_supp_sha}")

    data = json.loads(raw_text)
    pins = data["pins"]
    for key, expected in EXPECTED_PINS.items():
        _require(pins.get(key) == expected, f"Input pin mismatch for {key}: {pins.get(key)}")

    all_73 = data["all_73_dossiers"]
    novel_15 = data["novel_15_dossiers"]
    summary = data["summary"]

    _require(len(all_73) == 73, f"Expected 73 replicated dossiers, got {len(all_73)}")
    _require(len(novel_15) == 15, f"Expected 15 novel dossiers, got {len(novel_15)}")
    _require(sum(1 for r in all_73 if r["novel_vs_atlas"]) == 15, "Novel count mismatch in all_73_dossiers")
    _require(summary["n_total_replicated"] == 73 and summary["n_novel_15"] == 15, "Summary total/novel mismatch")

    # Clean-review sensitivity invariants
    n_clean_all = sum(1 for r in all_73 if r["replication"]["clean_review_replicated"])
    n_clean_nov = sum(1 for r in novel_15 if r["replication"]["clean_review_replicated"])
    _require(n_clean_all == summary["n_total_clean_review_replicated"] == 70, f"Clean-review all count mismatch: {n_clean_all}")
    _require(n_clean_nov == summary["n_novel_clean_review_replicated"] == 13, f"Clean-review novel count mismatch: {n_clean_nov}")

    # Protein-coding gene annotation invariants
    n_gen_all = sum(1 for r in all_73 if r["gene_annotation"]["is_genic_protein_coding"])
    n_gen_nov = sum(1 for r in novel_15 if r["gene_annotation"]["is_genic_protein_coding"])
    _require(n_gen_all == summary["n_total_genic_protein_coding"] == 51, f"Genic all count mismatch: {n_gen_all}")
    _require(n_gen_nov == summary["n_novel_genic_protein_coding"] == 11, f"Genic novel count mismatch: {n_gen_nov}")

    # Fixed-bin straddle & non-circular bait diagnostic invariants
    fixed_le_p90 = [r for r in all_73 if not r["elevated_bait_gt_p90"]]
    _require(len(fixed_le_p90) == 11, f"Expected 11 fixed-bin <= p90 clusters, got {len(fixed_le_p90)}")
    _require(
        all(r["bait_diagnostics"]["fixed_bin_straddles_500kb"] for r in fixed_le_p90),
        "Expected all 11 fixed-bin <= p90 clusters to straddle a 500 kb bin boundary",
    )

    nc_all = summary["non_circular_bait_counts_all_73"]
    nc_nov = summary["non_circular_bait_counts_novel_15"]
    _require(nc_all["centered_500kb_arch_tv_le_2"] == 2 and nc_nov["centered_500kb_arch_tv_le_2"] == 0, "Centered arch TV <= 2 mismatch")
    _require(
        nc_all["centered_500kb_total_1240k_tv_le_p90"] == 53
        and sum(1 for r in all_73 if r["bait_diagnostics"]["centered_500kb_total_1240k_tv_le_p90"]) == 53,
        "All-73 normal total-1240K TV count mismatch",
    )
    _require(
        nc_nov["centered_500kb_total_1240k_tv_le_p90"] == 10
        and sum(1 for r in novel_15 if r["bait_diagnostics"]["centered_500kb_total_1240k_tv_le_p90"]) == 10,
        "Novel-15 normal total-1240K TV count mismatch",
    )
    _require(
        nc_all["centered_500kb_arch_tv_excl_self_eq_0"] == 50
        and nc_nov["centered_500kb_arch_tv_excl_self_eq_0"] == 10,
        "Zero extra centered archaic TV count mismatch",
    )
    _require(
        nc_all["flank_1mb_arch_tv_excl_self_le_p90"] == 63
        and nc_nov["flank_1mb_arch_tv_excl_self_le_p90"] == 13,
        "Normal flanking 1 Mb archaic TV count mismatch",
    )

    # Validate generic external supplement file via stdlib-only SupplementCatalog
    supp_exp = summary["supplement_export"]
    _require(supp_exp["supplement_sha256"] == actual_supp_sha, "Embedded supplement SHA-256 mismatch")
    supp = SupplementCatalog(EXPECTED_PINS["store_manifest"], supplement_json)
    census = supp.census()
    _require(census["supplement_schema"] == 1, "Unexpected supplement_schema")
    _require(census["store_manifest"] == EXPECTED_PINS["store_manifest"], "Supplement manifest pin mismatch")
    _require(census["source_report_sha256"] == EXPECTED_PINS["archaic_json"], "Supplement source_report_sha256 mismatch")
    _require(census["n_annotations"] == 231, f"Expected 231 annotations, got {census['n_annotations']}")
    _require(census["n_companion_patterns"] == 73, f"Expected 73 companion patterns, got {census['n_companion_patterns']}")
    _require(census["companion_novel_vs_catalog"] == 15, f"Expected 15 novel companion patterns, got {census['companion_novel_vs_catalog']}")

    # Verify markdown report has no private paths when present
    md_path = AUDITS / "ARCHAIC_TRAJECTORIES.md"
    if md_path.is_file():
        _require(
            PRIVATE_PATH_RE.search(md_path.read_text(encoding="utf-8")) is None,
            "Private path in ARCHAIC_TRAJECTORIES.md",
        )

    return {
        "status": "ok",
        "json_sha256": actual_json_sha,
        "supplement_sha256": actual_supp_sha,
        "n_replicated": len(all_73),
        "n_novel": len(novel_15),
        "n_clean_review_all_73": n_clean_all,
        "n_clean_review_novel_15": n_clean_nov,
        "n_genic_all_73": n_gen_all,
        "n_genic_novel_15": n_gen_nov,
        "supplement_annotations": census["n_annotations"],
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--json", type=Path, default=AUDITS / "archaic_trajectories.json")
    parser.add_argument("--supplement", type=Path, default=AUDITS / "archaic_supplement.json")
    parser.add_argument("--skip-json-hash", action="store_true")
    args = parser.parse_args()
    res = verify(args.json, args.supplement, check_json_hash=not args.skip_json_hash)
    print(json.dumps(res, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
