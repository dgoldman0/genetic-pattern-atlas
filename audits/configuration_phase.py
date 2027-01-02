"""Align the Akbari transversions with the public Phase 3 chromosomes."""
import argparse
import json
from pathlib import Path
import platform

import numpy as np

from pattern_atlas.adapters import phase3
from pattern_atlas.models.sampling import deterministic_seed

HISTORY = "6e0744a9298a623f613c2700eb287049fd5ee29df096f949aad488af656b134a"
MAP = "1189e253b82058822fddabc4966c1448dea70373a96c40106e720bedd93b55bf"


def intervals():
    path = Path(__file__).with_name("branch_histories.json")
    if phase3.digest(path) != HISTORY:
        raise ValueError("Changed branch history")
    for g in json.loads(path.read_bytes())["regions"]:
        pts = [m["bp"] for m in g["markers"] if not m["flank"]]
        yield g["chrom"], min(pts), max(pts)


def prepare(public, native_map, out):
    import h5py

    pops, names = phase3.donors(public, Path("studies/calibration/inputs.tsv"))
    grid = phase3.marker_grid(native_map, MAP)
    copy = np.array([deterministic_seed("copy|"+n) % 2 for n in names])
    out.mkdir()
    pins = {}
    for c, left, right in intervals():
        subset = {p: v for p, v in grid[c].items() if left-100000 <= p <= right+100000}
        bp, _, cols, gt = phase3.chromosome(public, c, subset, pops, names)
        path = out/f"{c}.npz"
        np.savez(path, bp=bp, cols=cols, first=gt[:, np.arange(len(names)), copy],
                 opposite=gt[:, np.arange(len(names)), 1-copy])
        pins[path.name] = phase3.digest(path)
    meta = dict(map=MAP, history=HISTORY, donors=len(names), source=phase3.MANIFEST,
                files=pins, python=platform.python_version(), h5py=h5py.__version__, numpy=np.__version__)
    (out/"manifest.json").write_text(json.dumps(meta, sort_keys=True, indent=2)+"\n")
    print(phase3.digest(out/"manifest.json"), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("public", "native-map", "out"):
        parser.add_argument("--"+key, type=Path, required=True)
    prepare(**vars(parser.parse_args()))
