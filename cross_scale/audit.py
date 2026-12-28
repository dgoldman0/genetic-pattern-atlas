"""Standard-library compact verifier and optional full CrossScaleStore + ledger archive auditor."""
from __future__ import annotations

import argparse
import csv
from hashlib import sha256
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parent
EVIDENCE = ROOT / "evidence"


def _require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def _check_digest(path: Path, expected_sha: str, expected_bytes: int | None = None) -> None:
    data = path.read_bytes()
    if expected_bytes is not None:
        _require(len(data) == expected_bytes, f"Size mismatch for {path}")
    _require(sha256(data).hexdigest() == expected_sha, f"SHA-256 mismatch for {path}")


def check_manifest() -> int:
    for row in _read_tsv(ROOT / "dependencies.tsv"):
        _check_digest(REPO / row["file"], row["sha256"], int(row["bytes"]))
    manifest = ROOT / "checksums.sha256"
    _require(manifest.exists(), "Missing cross_scale/checksums.sha256")
    lines = [ln.strip() for ln in manifest.read_text(encoding="utf-8").splitlines() if ln.strip()]
    for line in lines:
        expected, rel = line.split(maxsplit=1)
        _check_digest(ROOT / rel, expected)
    return len(lines)


def check_compact() -> None:
    n_files = check_manifest()
    decisions = _read_tsv(EVIDENCE / "decisions.tsv")
    _require(len(decisions) == 6, f"Expected 6 decision rows, got {len(decisions)}")
    census, = _read_tsv(EVIDENCE / "support_census.tsv")
    _require(int(census["store_cross_scale_edges"]) > 0, "Zero cross-scale edges")
    archives = _read_tsv(EVIDENCE / "archives.tsv")
    _require(len(archives) == 18, f"Expected 18 archive entries, got {len(archives)}")
    print(f"Verified {n_files} cross-scale files, store v2 census and decision ledger.", flush=True)


def check_archive(archive_dir: Path) -> None:
    if str(ROOT) not in sys.path:
        sys.path.insert(0, str(ROOT))
    from cs_io import load_ledger, table
    from decide import summarize
    from store import CrossScaleStore

    for pin in _read_tsv(EVIDENCE / "archives.tsv"):
        _check_digest(archive_dir / pin["file"], pin["sha256"], int(pin["bytes"]))
    store = CrossScaleStore.load(archive_dir / "store", verify_digests=True)
    census = store.validate()
    tables, _ = load_ledger(archive_dir / "ledger")
    row = tables["support_census"][0]
    _require(int(row["store_blocks"]) == census["blocks"], "Archive store blocks mismatch")
    _require(int(row["store_vertices"]) == census["vertices"], "Archive store vertices mismatch")
    _require(int(row["store_incidences"]) == census["incidences"], "Archive store incidences mismatch")
    _require(int(row["store_edges"]) == census["edges"], "Archive store edges mismatch")
    _require(int(row["store_cross_scale_edges"]) == census["cross_scale_edges"], "Cross-scale edge count mismatch")
    recomputed = summarize(archive_dir)
    for name, recs in sorted(recomputed.items()):
        committed = EVIDENCE / f"{name}.tsv"
        if committed.exists():
            _require(
                committed.read_bytes() == (table(recs) if recs else b"empty\n"),
                f"Archive replay mismatch: {name}.tsv",
            )
    print(
        f"Verified cross-scale store v2 ({census['vertices']} vertices, {census['cross_scale_edges']} cross-scale edges, "
        f"{census['incidences']} incidences) and summary replay.",
        flush=True,
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    args = parser.parse_args()
    if args.archive:
        check_archive(args.archive)
    else:
        check_compact()


if __name__ == "__main__":
    main()
