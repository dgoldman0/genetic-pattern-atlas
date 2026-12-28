"""Single narrow read-only boundary to genetic-networks releases, Discovery, and 2-bit panels."""
from __future__ import annotations

from collections import defaultdict
import csv
from hashlib import sha256
import json
from pathlib import Path
from typing import Any

import numpy as np


def file_sha256(path: Path) -> str:
    h = sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def unpack_dosage(packed: np.ndarray, rows: np.ndarray, cols: np.ndarray) -> np.ndarray:
    """Unpack 2-bit packed genotypes (0, 1=het, 2, 3=missing) for rows (N,) and cols (M,)."""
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


def load_packed_panel(
    panel_dir: Path,
    pins: dict[str, dict[str, Any]] | None = None,
) -> tuple[np.ndarray, list[dict[str, str]], dict[int, tuple[np.ndarray, np.ndarray]]]:
    """Load and verify a 2-bit packed AADR panel directory read-only."""
    roster = read_tsv(panel_dir / "panel.tsv")
    if pins:
        for name in ("panel.tsv", "markers.snp", "panel.npz"):
            if name in pins:
                p = panel_dir / name
                if p.stat().st_size != int(pins[name]["bytes"]) or file_sha256(p) != pins[name]["sha256"]:
                    raise ValueError(f"Digest mismatch for {name}")
    with np.load(panel_dir / "panel.npz") as z:
        if z["genetic_id"].tolist() != [r["genetic_id"] for r in roster]:
            raise ValueError("Panel row order mismatch between panel.npz and panel.tsv")
        if pins and "markers.snp" in pins and str(z["snp_sha256"]) != pins["markers.snp"]["sha256"]:
            raise ValueError("Marker map digest mismatch inside panel.npz")
        packed = z["packed_mat"]
    packed.setflags(write=False)
    tv_map = load_tv_map(panel_dir / "markers.snp")
    return packed, roster, tv_map


def estimate_reference_frequencies(
    ref_dos: np.ndarray,
    error: float = 0.005,
    drift: float = 0.015,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return (eligible, mu, var, is_rare) via genetic_kinship when available or integrated Jeffreys fallback."""
    try:
        from genetic_kinship.reconstruction import FrequencyModel, prepare
        from genetic_kinship.reference import reference_counts

        counts = reference_counts(ref_dos)
        ref = prepare(counts, mode="integrated", model=FrequencyModel(error=error, reference_error=error, drift=drift))
        elig = ref.eligible & (ref.common | (counts.minor_profiles >= 2))
        return elig, ref.mean, ref.variance, ~ref.common
    except ImportError:
        # Pure-NumPy integrated Jeffreys Beta(1/2, 1/2) fallback for standalone tests
        n0 = (ref_dos == 0).sum(axis=0).astype(np.float64)
        n2 = (ref_dos == 2).sum(axis=0).astype(np.float64)
        n_tot = n0 + n2
        a = n2 + 0.5
        b = n0 + 0.5
        mu = a / (a + b)
        post_var = (a * b) / ((a + b) ** 2 * (a + b + 1.0))
        var = post_var + drift * mu * (1.0 - mu)
        minor_cnt = np.minimum(n0, n2)
        maf = np.minimum(mu, 1.0 - mu)
        common = maf >= 0.05
        elig = (n_tot >= 20) & (maf >= 0.005) & (common | (minor_cnt >= 2))
        return elig, mu, var, ~common


def load_screened_release(
    release_dir: Path,
    roster_path: Path,
    expected_collection: str | None = None,
) -> dict[str, Any]:
    """Screen a roster against a pinned genetic-networks release using genetic_network.identity.Registry."""
    from genetic_network.identity import Registry

    chk_path = release_dir / "checksums.tsv"
    col_sha = file_sha256(chk_path)
    if expected_collection is not None and col_sha != expected_collection:
        raise ValueError(f"Collection checksum mismatch: {col_sha} != {expected_collection}")

    reg = Registry(release_dir, collection=col_sha)
    panel = reg.layer.panel
    if panel.build != "GRCh37":
        raise ValueError(f"Expected GRCh37 build, got {panel.build}")
    pins = {r["file"]: r for r in read_tsv(chk_path)}

    def fetch_verified(rel_name: str) -> bytes:
        raw = (release_dir / rel_name).read_bytes()
        pin = pins[rel_name]
        if len(raw) != int(pin["bytes"]) or sha256(raw).hexdigest() != pin["sha256"]:
            raise ValueError(f"Release file digest mismatch: {rel_name}")
        return raw

    roster = read_tsv(roster_path)
    screened = reg.screen([(r["genetic_id"], r["master_id"]) for r in roster])
    index = {
        roster[i]["genetic_id"]: i
        for i in screened.indices
        if roster[i]["role"] == "PRIMARY" and panel.people[roster[i]["genetic_id"]]["review"] == "none"
    }

    rel_rows = list(csv.DictReader(fetch_verified("context/merged/relationships.tsv").decode("utf-8").splitlines(), delimiter="\t"))
    reg_lines = fetch_verified("context/merged/regional_intervals.jsonl").decode("utf-8").splitlines()
    reg_header = json.loads(reg_lines[0])
    if reg_header["release"] != reg.release:
        raise ValueError("Regional intervals release header mismatch")
    regional_records = [json.loads(ln) for ln in reg_lines[1:] if ln.strip()]

    return {
        "collection": col_sha,
        "release": reg.release,
        "panel": panel,
        "roster": roster,
        "index": index,
        "relationships": rel_rows,
        "regional_records": regional_records,
        "links": [(link.a, link.b) for link in panel.links],
    }
