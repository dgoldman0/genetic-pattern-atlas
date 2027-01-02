"""Standalone standard-library verifier for Step 2 pattern-family taxonomy & phased alignment."""
from __future__ import annotations

import argparse
import csv
import gzip
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def _sha256(path: Path) -> str:
    h = sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def verify(archive: Path | None = None) -> None:
    doc = json.loads((HERE / "family_taxonomy.json").read_bytes())
    if _sha256(HERE / "FAMILY_TAXONOMY_DESIGN.md") != doc["design_sha256"]:
        raise SystemExit("Design digest mismatch")
    if doc["reserve_spent"] != 0:
        raise SystemExit("Reserve must remain untouched")
    if set(doc["serial_determinism"]) != {"21", "22"}:
        raise SystemExit("Missing chr21/22 serial determinism digests")
    pol = doc["polarity_self_checks"]
    if (
        pol.get("core_b70860c375c8b0c621c0", {}).get("both_copies_2798") != 265
        or pol.get("core_b81a32884080e788d146", {}).get("both_copies_2798") != 272
    ):
        raise SystemExit(f"Polarity self-check mismatch: {pol}")

    for key, fname in (("loci_tsv", "family_taxonomy_loci.tsv"), ("core_links_tsv", "family_core_links.tsv")):
        path = HERE / fname
        pin = doc["archive"][key]
        if path.stat().st_size != pin["bytes"] or _sha256(path) != pin["sha256"]:
            raise SystemExit(f"{fname} size or digest mismatch")
        with path.open(encoding="utf-8") as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        if len(rows) != pin["rows"]:
            raise SystemExit(f"{fname} row count mismatch")

    if archive is not None:
        ap = archive / "phased_anatomy.json.gz"
        apin = doc["archive"]["phased_anatomy_json_gz"]
        if ap.stat().st_size != apin["bytes"] or _sha256(ap) != apin["sha256"]:
            raise SystemExit("Archived phased_anatomy.json.gz mismatch")
        with gzip.open(ap, "rt", encoding="utf-8") as gz:
            dat = json.loads(gz.read())
        if len(dat["stage_d"]) != 71 or len(dat["stage_e"]) != 30:
            raise SystemExit("Archived locus count mismatch")
        for lid, rec in dat["stage_d"].items():
            oc = rec["phased"].get("orig_defining_check", {})
            sc = rec["phased"].get("orig_def_strict_copies", {})
            if "core_strict_zero_copies" in oc and "C_strict_zero" in sc:
                if oc["core_strict_zero_copies"] != sc["C_strict_zero"]:
                    raise SystemExit(f"Core-only strict_zero mismatch on {lid}")
                if oc["core_neither_full_copies"] != sc["C_neither_full"]:
                    raise SystemExit(f"Core-only neither_full mismatch on {lid}")
                if oc["core_residual_copies"] != sc["C_residual"]:
                    raise SystemExit(f"Core-only residual mismatch on {lid}")

    sd = doc["stage_d_phased_alignment"]["prev_unaligned_44_loci"]
    td = doc["taxonomy"]["stage_d_71_loci"]
    te = doc["taxonomy"]["stage_e_30_novel_loci"]
    print(
        f"OK: family_taxonomy verified (exact containment: Stage D={td['any_core_or_branch_exact']}/71 "
        f"[consistent={td['any_core_or_branch_consistent']}/71], Stage E={te['any_core_or_branch_exact']}/30 "
        f"[both_exact={te['any_both_branches_exact']}/30]; unaligned 44 rescued ge5={sd['aligned_ge5']}/44, "
        f"both_intact={sd['both_branches_intact_ge5']}/{sd['aligned_ge5']}, reserve_spent=0)"
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, default=None)
    verify(ap.parse_args().archive)
