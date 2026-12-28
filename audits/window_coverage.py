"""Measure the footprint of historical grid reuse on two public sets of regions.

This is an optional coordinate check. It reads no individual genotypes and computes no scores.
"""
from __future__ import annotations

import argparse
import gzip
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from pattern_atlas.adapters.discovery import file_sha256, physical_regions, read_tsv
from pattern_atlas.builders.populate import GRID, PINS


def check(path, expected):
    if file_sha256(path) != expected:
        raise ValueError(f"Unexpected input {path.name}")


def first_grids(store, pin, positions):
    """Reproduce the choice of the first template in serialized vertex order."""
    check(store / "manifest.json", pin)
    manifest = json.loads((store / "manifest.json").read_text())
    pins = {f["file"]: f["sha256"] for f in manifest["files"]}
    for name in ("pattern_vertices.jsonl.gz", "profiles.npz"):
        check(store / name, pins[name])
    windows = {}
    with ZipFile(store / "profiles.npz") as profiles, gzip.open(store / "pattern_vertices.jsonl.gz") as f:
        for vertex in map(json.loads, f):
            if vertex["builder"] != "short_ld":
                continue
            key = (vertex["chrom"], vertex["start_cm"], vertex["end_cm"])
            if key in windows:
                continue
            with profiles.open(vertex["profile_digest"] + "__cols.npy") as member:
                cols = np.lib.format.read_array(member, allow_pickle=False)
            bp = [positions[int(col)] for col in cols]
            windows[key] = (min(bp), max(bp), tuple(cols))
    return windows


def compare(old, new, intervals):
    def selected(windows):
        return {k for k, (lo, hi, _) in windows.items() if any(
            k[0] == chrom and hi >= left and lo <= right for chrom, left, right in intervals)}

    before, after = selected(old), selected(new)
    changed = {k for k in before if old[k] != new[k]}
    return dict(regions=len(intervals), original=len(before), wrong_original_grid=len(changed),
                corrected=len(after), original_only=len(before-after), corrected_only=len(after-before),
                same_window_different_grid=len(changed & after))


def audit(parent, catalog, markers, pockets, windows):
    check(markers, GRID)
    check(pockets, "e2e57fb11319225eb7cbe6e48a1155988d862f454254e7269894b0ee90b8e733")
    check(windows, "dd5cb6f86df7b5398ecdbe3eb5c4f17c479f792f37ca73be562bf6b16a6e669f")
    pins = json.loads(Path(__file__).with_name("population.json").read_text())["pins"]
    positions, _ = physical_regions(markers)
    old = first_grids(parent, PINS["catalog"]["parent"], positions)
    new = first_grids(catalog, pins["store/manifest.json"], positions)
    if old.keys() != new.keys():
        raise ValueError("Incompatible window sets")
    afro = [(int(r["chrom"]), int(r["mb_start"])*1_000_000, int(r["mb_end"])*1_000_000)
            for r in read_tsv(pockets)]
    east = [(int(r["chrom"]), int(r["bp_start"]), int(r["bp_end"]))
            for r in read_tsv(windows) if int(r["gh_n_ge10"]) >= 2]
    return {"afro_mediterranean": compare(old, new, afro), "east_eurasian": compare(old, new, east)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("parent", "catalog", "markers", "pockets", "windows"):
        parser.add_argument("--"+option, type=Path, required=True)
    print(json.dumps(audit(**vars(parser.parse_args())), indent=2, sort_keys=True))
