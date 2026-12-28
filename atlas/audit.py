"""Verify compact atlas pilot manifest, digests, and optional full store + ledger replay."""
from __future__ import annotations

import argparse
from hashlib import sha256
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from decide import summarize
from records_io import EVIDENCE, bind, load_ledger, read, require, table
from store import AtlasStore


def check_manifest() -> int:
    bind()
    manifest = ROOT / "checksums.sha256"
    require(manifest.exists(), "Missing atlas/checksums.sha256")
    lines = [ln.strip() for ln in manifest.read_text(encoding="utf-8").splitlines() if ln.strip()]
    for line in lines:
        expected, rel = line.split(maxsplit=1)
        data = (ROOT / rel).read_bytes()
        require(sha256(data).hexdigest() == expected, f"SHA-256 mismatch for atlas/{rel}")
    return len(lines)


def check_compact() -> None:
    n_files = check_manifest()
    decisions = read(EVIDENCE / "decisions.tsv")
    require(len(decisions) == 6, f"Expected 6 decision rows, got {len(decisions)}")
    census, = read(EVIDENCE / "support_census.tsv")
    require(int(census["store_vertices"]) > 0, "Zero store vertices")
    require(int(census["store_blocks"]) > 0, "Zero store blocks")
    require(int(census["store_incidences"]) > 0, "Zero store incidences")
    print(f"Verified {n_files} atlas pilot files, store census and decision ledger.", flush=True)


def check_archive(archive_dir: Path) -> None:
    store = AtlasStore.load(archive_dir / "store", verify_digests=True)
    census = store.validate()
    tables, _ = load_ledger(archive_dir / "ledger")
    row = tables["support_census"][0]
    require(int(row["store_blocks"]) == census["blocks"], "Archive store blocks mismatch")
    require(int(row["store_vertices"]) == census["vertices"], "Archive store vertices mismatch")
    require(int(row["store_incidences"]) == census["incidences"], "Archive store incidences mismatch")
    require(int(row["store_edges"]) == census["edges"], "Archive store edges mismatch")
    recomputed = summarize(archive_dir)
    for name, recs in sorted(recomputed.items()):
        committed = EVIDENCE / f"{name}.tsv"
        if committed.exists():
            require(committed.read_bytes() == (table(recs) if recs else b"empty\n"), f"Archive replay mismatch: {name}.tsv")
    print(
        f"Verified atlas archive store ({census['vertices']} vertices, {census['incidences']} incidences, {census['edges']} edges) and summary replay.",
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
