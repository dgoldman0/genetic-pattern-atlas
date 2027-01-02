"""Standard-library verifier for the geography-free mini-Y lineage family study."""
from __future__ import annotations

import argparse
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
DESIGN = HERE / "MINI_Y_FAMILIES_DESIGN.md"
SUMMARY = HERE / "mini_y_families.json"
DEFAULT_LEDGER = HERE.parent / "work" / "archives" / "mini-y-families" / "mini_y_families_admitted.json.gz"

EXPECTED_DESIGN_SHA256 = "a282d14bcdf3e7be54d0f222b6c291452478a67822f66797c5610095a89d3c40"
FAMILIES = (
    "tier1_clear",
    "tier2a_clear",
    "tier2b_clear",
    "coldspot_t1",
    "coldspot_t2a",
    "coldspot_t2b",
)


def file_sha256(path: Path) -> str:
    h = sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def verify(summary_path: Path, ledger_path: Path | None = None, require_ledger: bool = False) -> dict:
    design_sha = file_sha256(DESIGN)
    check(design_sha == EXPECTED_DESIGN_SHA256, f"Design SHA-256 changed: {design_sha}")

    data = json.loads(summary_path.read_text(encoding="utf-8"))
    check(data["design_sha256"] == design_sha, "Summary design_sha256 does not match MINI_Y_FAMILIES_DESIGN.md")
    check(data["chroms"] == list(range(1, 23)), f"Incomplete chromosome set: {data['chroms']}")
    check(data["directions"] == ["AB", "BA"], f"Unexpected directions: {data['directions']}")

    # Exact site-isolated split invariants
    sp = data["split"]
    check(sp["n_total"] == 8586 and sp["n_half_a"] == 4293 and sp["n_half_b"] == 4293, f"Bad split counts: {sp}")
    check(sp["site_overlap"] == 0, f"Site overlap detected: {sp['site_overlap']}")

    # Worker-count determinism check
    det = data["serial_determinism"]
    check(det["all_byte_identical"] is True, "Serial determinism check failed")
    check(set(det["checked_chroms"]) >= {21, 22}, f"Missing chr21/22 determinism check: {det['checked_chroms']}")
    for c_key, rec in det["per_chrom"].items():
        check(rec["identical"] is True and rec["pool_sha256"] == rec["serial_sha256"], f"Chrom {c_key} digest mismatch")

    # Zero shuffled admissions across all 12 families
    shuf_tests = 0
    for key in ("AB|shuffle", "BA|shuffle"):
        for fam in FAMILIES:
            rec = data["decisions"][key][fam]
            check(rec["admitted"] == 0, f"Non-zero shuffled admission in {key}/{fam}: {rec['admitted']}")
            shuf_tests += int(rec["n"])
    check(shuf_tests == 831_535, f"Unexpected total shuffled test count: {shuf_tests}")

    # Two-way accounting consistency between decisions, two_way, and interval_replication
    for fam in FAMILIES:
        ab_n = data["decisions"]["AB|real"][fam]["admitted"]
        ba_n = data["decisions"]["BA|real"][fam]["admitted"]
        tw = data["two_way"]["real"][fam]
        ir = data["interval_replication"][fam]
        check(tw["ab"] == ab_n and tw["ba"] == ba_n, f"Two-way mismatch in {fam}")
        check(tw["both"] <= min(ab_n, ba_n), f"Intersection exceeds min in {fam}")
        check(tw["union"] == ab_n + ba_n - tw["both"], f"Inclusion-exclusion failed in {fam}")
        check(ir["defs_ab"] == ab_n and ir["defs_ba"] == ba_n and ir["defs_exact_both"] == tw["both"],
              f"Interval replication count mismatch in {fam}")
        check(data["two_way"]["shuffle"][fam]["union"] == 0, f"Non-zero shuffled two-way union in {fam}")

    # Polarity self-checks against frozen survey cores
    pchecks = data["polarity_checks"]
    check(len(pchecks) == 2 and all(c["ok"] and c["copies"] == c["expected"] for c in pchecks),
          f"Polarity checks failed: {pchecks}")

    # Orthogonal control invariants
    t1_ann = data["tier1_two_way_annotations"]
    check(t1_ann["tier1_clear"]["overall"]["phase_shuf_holm_005"] == 0, "Shuffled modern control passed in tier1_clear")
    check(t1_ann["coldspot_t1"]["overall"]["phase_shuf_holm_005"] == 0, "Shuffled modern control passed in coldspot_t1")
    t2b_ann = data["tier2b_union_annotations"]
    check(t2b_ann["tier2b_clear"]["overall"]["diploid_both_branches_shuf"] == 0,
          "Shuffled diploid both-branches hit in tier2b_clear")
    check(t2b_ann["coldspot_t2b"]["overall"]["diploid_both_branches_shuf"] == 0,
          "Shuffled diploid both-branches hit in coldspot_t2b")

    # Optional local compressed ledger verification
    ledger_checked = False
    if ledger_path is not None and (ledger_path.exists() or require_ledger):
        check(ledger_path.exists(), f"Required ledger missing: {ledger_path}")
        actual = file_sha256(ledger_path)
        expected = data["ledger"]["sha256_gz"]
        check(actual == expected, f"Ledger SHA-256 mismatch: {actual} != {expected}")
        check(ledger_path.stat().st_size == data["ledger"]["bytes_gz"], "Ledger byte size mismatch")
        ledger_checked = True

    return {
        "ok": True,
        "design_sha256": design_sha,
        "shuffled_tests_zero_admissions": shuf_tests,
        "ledger_verified": ledger_checked,
        "tier1_clear_two_way": data["two_way"]["real"]["tier1_clear"]["both"],
        "tier2a_clear_two_way": data["two_way"]["real"]["tier2a_clear"]["both"],
        "tier2b_clear_union": data["two_way"]["real"]["tier2b_clear"]["union"],
        "tier2b_clear_interval_two_way": data["interval_replication"]["tier2b_clear"]["ivs_ab_overlapping_ba"],
        "coldspot_t1_two_way": data["two_way"]["real"]["coldspot_t1"]["both"],
        "coldspot_t2b_union": data["two_way"]["real"]["coldspot_t2b"]["union"],
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--summary", type=Path, default=SUMMARY)
    parser.add_argument("--ledger", type=Path, default=DEFAULT_LEDGER)
    parser.add_argument("--require-ledger", action="store_true")
    args = parser.parse_args()
    result = verify(args.summary, args.ledger, require_ledger=args.require_ledger)
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
