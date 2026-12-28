"""Portable SHA-256 bindings and deterministic serialization helpers for the atlas pilot."""
from __future__ import annotations

import csv
from collections import defaultdict
import gzip
from hashlib import sha256
import io
import json
from pathlib import Path
import sys
from typing import Any

import numpy as np

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parent
EVIDENCE = ROOT / "evidence"

for sub in ("multilocus", "carriers", "copies", "flanks"):
    p = str(REPO / sub)
    if p not in sys.path:
        sys.path.append(p)

from sources import COLLECTION, PINS, checked, dependencies, digest, read, require, sha, table
from evidence_io import archive, rows

PILOT_CHROMS = (20, 21, 22)
PCA_CHROMS = tuple(range(1, 20))
PCA_COMPONENTS = 10
N_PERMUTATIONS = 199
SEED_VIEW1_REP = "94001"
SEED_VIEW1_SITE = "94002"
SEED_VIEW2_ROLE = "94003"
SEED_PERM = 94004
SEED_EM = 94005


def bind() -> None:
    """Verify every read-only dependency in dependencies.tsv and multilocus/inputs.tsv."""
    for row in read(ROOT / "dependencies.tsv"):
        checked((REPO / row["file"]).read_bytes(), row)
    dependencies()


def dump_json(path: Path, value: Any) -> None:
    path.write_text(
        json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n",
        encoding="utf-8",
    )


def load_plan(path: Path) -> dict[str, Any]:
    sel_path = ROOT / "selection.tsv"
    if sel_path.exists():
        pin, = read(sel_path)
        raw = checked(path.read_bytes(), pin)
    else:
        raw = path.read_bytes()
    plan = json.loads(raw)
    require(plan["collection"] == COLLECTION, "Wrong identity register")
    return plan


def write_tsv(path: Path, records: list[dict[str, Any]]) -> bytes:
    data = table(records)
    path.write_bytes(data)
    return data


def read_tsv_gz(path: Path) -> list[dict[str, str]]:
    with gzip.open(path, "rt", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def save_ledger(folder: Path, tables: dict[str, list[dict[str, Any]]]) -> list[dict[str, Any]]:
    folder.mkdir(parents=True, exist_ok=True)
    index = [archive(folder, f"{name}.tsv.gz", recs) for name, recs in sorted(tables.items())]
    (folder / "archives.tsv").write_bytes(table(index))
    return index


def load_ledger(folder: Path) -> tuple[dict[str, list[dict[str, str]]], list[dict[str, str]]]:
    pins = read(folder / "archives.tsv")
    out: dict[str, list[dict[str, str]]] = {}
    for pin in pins:
        data = checked((folder / pin["file"]).read_bytes(), pin)
        recs = rows(gzip.decompress(data))
        require(len(recs) == int(pin["rows"]), f"Row count mismatch for {pin['file']}")
        out[pin["file"].removesuffix(".tsv.gz")] = recs
    return out, pins


def sha_bytes(data: bytes) -> str:
    return sha256(data).hexdigest()


def unpack_dosage(packed: np.ndarray, rows: np.ndarray, cols: np.ndarray) -> np.ndarray:
    """Unpack 2-bit packed dosages (0, 1, 2, 3=missing) matching merged_45panel layout."""
    byte_idx = cols // 4
    shift = (6 - 2 * (cols % 4)).astype(np.uint8)
    raw = packed[np.ix_(rows, byte_idx)]
    return ((raw >> shift[None, :]) & 3).astype(np.uint8)


def load_tv_map(markers_path: Path) -> dict[int, tuple[np.ndarray, np.ndarray]]:
    """Load autosomal transversion map (excluding chr6 25-35 Mb and chr8 7-13 Mb), sorted by cM."""
    by_chrom: dict[int, list[tuple[float, int]]] = defaultdict(list)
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
    out: dict[int, tuple[np.ndarray, np.ndarray]] = {}
    for ci, items in by_chrom.items():
        items.sort(key=lambda x: (x[0], x[1]))
        out[ci] = (
            np.array([x[0] for x in items], dtype=np.float64),
            np.array([x[1] for x in items], dtype=np.int64),
        )
    return out
