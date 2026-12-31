"""Align verified public haplotypes. This step sees no ancient genotypes."""
import argparse
import json
from pathlib import Path
import platform

import numpy as np

from pattern_atlas.adapters import phase3
from pattern_atlas.builders.inputs import CHROMS, GRID
from pattern_atlas.models.sampling import deterministic_seed


def prepare(public, marker_file, output):
    import h5py

    populations, names = phase3.donors(public, Path("studies/calibration/inputs.tsv"))
    grid = phase3.marker_grid(marker_file, GRID)
    copy = np.array([deterministic_seed("copy|" + n) % 2 for n in names])
    train = np.array([deterministic_seed("tree|" + n) % 3 != 0 for n in names])
    _, pop = np.unique([populations[n] for n in names], return_inverse=True)
    output.mkdir()
    pins = {}
    for chrom in CHROMS:
        _, _, cols, gt = phase3.chromosome(public, chrom, grid[chrom], populations, names)
        path = output / f"{chrom}.npz"
        np.savez(path, cols=cols, first=gt[:, np.arange(len(names)), copy],
                 opposite=gt[:, np.arange(len(names)), 1-copy], train=train, pop=pop)
        pins[path.name] = phase3.digest(path)
    record = dict(files=pins, input=phase3.MANIFEST, grid=GRID, people=len(names),
                  tree_train=int(train.sum()), python=platform.python_version(),
                  numpy=np.__version__, h5py=h5py.__version__)
    (output / "phase.json").write_text(json.dumps(record, sort_keys=True, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("public", "marker-file", "output"):
        parser.add_argument("--" + key, type=Path, required=True)
    prepare(**vars(parser.parse_args()))
