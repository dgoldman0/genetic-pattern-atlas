"""Read public phased Phase 3 donors against a supplied GRCh37 marker grid.

The raw source table and identity exclusions follow studies/calibration.
No historical sample or phenotype is an input to this reader.
"""
from __future__ import annotations

import csv
from hashlib import sha256
from pathlib import Path

import numpy as np

from ..models.markers import in_masked_region

MANIFEST = "97fd2c72723b86fe412eac25756b8f02d9afcb2d01c4559568b561bdbae81c7d"


def digest(path: Path):
    h = sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024*1024), b""):
            h.update(block)
    return h.hexdigest()


def donors(folder, manifest, *, genomes=True):
    """Screen the original population roster against both sides of the pedigree."""
    if digest(manifest) != MANIFEST:
        raise ValueError("Wrong calibration input manifest")
    files = {"population.tsv", "pedigree.txt"}
    if genomes:
        files.update(f"ref/chr{c}.hdf5" for c in range(1, 23))
    with manifest.open() as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            name = row["file"]
            if name in files:
                path = folder / name
                if path.stat().st_size != int(row["bytes"]) or digest(path) != row["sha256"]:
                    raise ValueError(f"Unverified Phase 3 input {name}")
                files.remove(name)
    if files:
        raise ValueError("Incomplete Phase 3 manifest")
    with (folder / "population.tsv").open() as stream:
        populations = {row["sample"]: row["pop"] for row in csv.DictReader(stream, delimiter="\t")}
    pedigree = [line.split() for line in (folder / "pedigree.txt").read_text().splitlines()[1:]]
    excluded = {s for child, f, m, sex in pedigree if (f, m) != ("0", "0") for s in (child, f, m)}
    clean = sorted(set(populations) - excluded)
    if (len(pedigree), len(populations), len(clean)) != (3202, 2504, 1399):
        raise ValueError("Unexpected family exclusions")
    return populations, clean


def marker_grid(marker_file, expected, *, include_transitions: bool = False):
    """Keep uniquely positioned, strand-unambiguous markers with the assay allele order.

    By default (`include_transitions=False`), keeps only non-palindromic transversions
    (`A/C`, `G/T`) for backwards compatibility with existing studies. When
    `include_transitions=True`, also keeps transitions (`A/G`, `C/T`), which are all
    non-palindromic; palindromic `A/T` and `C/G` transversions are always excluded.
    """
    if digest(marker_file) != expected:
        raise ValueError("Wrong marker grid")
    allowed = ({"A", "C"}, {"G", "T"}, {"A", "G"}, {"C", "T"}) if include_transitions else ({"A", "C"}, {"G", "T"})
    grid = {c: {} for c in range(1, 23)}
    with marker_file.open() as stream:
        for col, line in enumerate(stream):
            _, raw, _, bp, a, b = line.split()
            if not raw.isdigit() or int(raw) not in grid:
                continue
            chrom, pos = int(raw), int(bp)
            items = grid[chrom]
            if pos in items or {a, b} not in allowed or in_masked_region(chrom, pos, pos):
                items[pos] = None
            else:
                items[pos] = (col, a, b)
    return grid


def align(grid, pos, cm, ref, alt):
    """Map phased alternate counts to the first-allele polarity of the assay."""
    unique = np.r_[True, np.diff(pos) > 0] & np.r_[np.diff(pos) > 0, True]
    chosen = []
    for j in np.flatnonzero(unique & (cm >= 0) & (alt[:, 1:] == "").all(axis=1)):
        item = grid.get(int(pos[j]))
        if item and item[1:] in ((ref[j], alt[j, 0]), (alt[j, 0], ref[j])):
            chosen.append((j, item[0], int(item[1] == ref[j])))
    if not chosen:
        raise ValueError("No aligned sites")
    take, cols, flip = np.array(chosen).T
    if np.any(np.diff(pos[take]) <= 0) or np.any(np.diff(cm[take]) < 0):
        raise ValueError("Unordered aligned map")
    return take, cols, flip.astype(bool)


def chromosome(folder, chrom, grid, populations, clean):
    import h5py

    with h5py.File(folder / f"ref/chr{chrom}.hdf5") as f:
        names = f["samples"].asstr()[:].tolist()
        index = {n: i for i, n in enumerate(names)}
        if len(names) != len(populations) or set(index) != set(populations):
            raise ValueError("Unmatched donor roster")
        pos = f["variants/POS"][:].astype(np.int64)
        cm = f["variants/MAP"][:].astype(float)*100
        take, cols, flip = align(grid, pos, cm, f["variants/REF"].asstr()[:], f["variants/ALT"].asstr()[:])
        genotypes = f["calldata/GT"][:][take][:, [index[n] for n in clean]]
    if genotypes.shape != (len(take), len(clean), 2) or genotypes.min() != 0 or genotypes.max() != 1:
        raise ValueError("Incomplete phased genotypes")
    first = np.where(flip[:, None, None], 1 - genotypes, genotypes)
    return pos[take], cm[take], cols, first.astype(np.int8)


def assay_sites(marker_file, expected, columns):
    """Read explicit assay positions including strand-ambiguous ancient-only sites.

    These alleles stay in assay order. This lookup never authorizes a match
    across panels. Cross-panel comparisons must still use marker_grid and align.
    """
    if digest(marker_file) != expected:
        raise ValueError("Wrong marker grid")
    keep = set(columns)
    result = {}
    with marker_file.open() as stream:
        for col, line in enumerate(stream):
            if col in keep:
                _, c, _, bp, a, b = line.split()
                result[col] = (int(c), int(bp), a, b)
    if set(result) != keep:
        raise ValueError("Unknown assay position")
    return result
