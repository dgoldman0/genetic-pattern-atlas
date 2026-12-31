"""Read archived diploid calls and pileups on the verified Atlas assay grid."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import platform
import subprocess

import numpy as np

from pattern_atlas.adapters.phase3 import digest, donors
from pattern_atlas.builders.inputs import CHROMS, GRID
from pattern_atlas.models.diploid_patterns import read_dosage, transmissions
from pattern_atlas.research.diploid_inputs import DESIGN, FAMILY, META, check, survey, table, verify


def direct(meta, folder):
    pins = table(meta, "inputs")[:4]
    paths = []
    for row in pins:
        p = verify(folder/row["input_id"], row["sha256"])
        check(p.stat().st_size == int(row["size_bytes"]), "Input size")
        paths.append(p)
    anno, snp, ind, geno = paths
    check(digest(snp) == GRID, "AADR grid disagreement")
    ids = [r.split()[0] for r in ind.read_text().splitlines() if r.strip()]
    rows = [r.split("\t") for r in anno.read_text().split("\n")[1:] if r.strip()]
    select = {r[0]: r for r in rows if r[21] == "Shotgun.diploid" and r[47] == "Pass"
              and r[10] not in ("", "..") and 0 < float(r[10]) < 50000}
    check(len(select) == len({r[2] for r in select.values()}) == 68, "Diploid identities")
    by_id = {r[2]: r for r in select.values()}
    names = sorted(by_id)
    people = [dict(name=n, assay=by_id[n][0], source="DG", country=by_id[n][16],
                   date=1950-float(by_id[n][10]), site=by_id[n][15]) for n in names]
    pairs = set()
    for r in rows:
        for rel in r[31].split(","):
            if rel.count(":") == 2:
                _, a, b = rel.strip().split(":")
                if a and b:
                    pairs.add(tuple(sorted([a.strip(), b.strip()])))
    with subprocess.Popen(["zstd", "-qdc", str(geno)], stdout=subprocess.PIPE) as proc:
        header = proc.stdout.read(48).split(b"\x00", 1)[0].decode().split()
        size = int(header[2])
        check(header[0] == "TGENO" and int(header[1]) == len(ids) and size == 1243531, "Matrix")
        width = (size+3)//4
        dg = {}
        for name in ids:
            line = proc.stdout.read(width)
            check(len(line) == width, "Truncated genotype record")
            if name in select:
                check(name not in dg, "Duplicate genetic ID")
                x = np.frombuffer(line, dtype=np.uint8)
                dose = ((x[:, None] >> np.array([6, 4, 2, 0], np.uint8)) & 3).ravel()[:size]
                dg[name] = np.where(dose < 3, dose.astype(np.int8), -1)
        check(proc.stdout.read(1) == b"" and proc.wait() == 0, "Unverified matrix length")
    gt = np.stack([dg[row["assay"]] for row in people], axis=1)
    family = gt[:, [names.index(n) for n in FAMILY]]
    for j, r in enumerate(table(meta, "karasuk3_diploid_qc")[:4]):
        check(r["id_or_pair"] == FAMILY[j]+".DG", "Family identity")
        for k, count in enumerate(("n_hom0", "n_het1", "n_hom2")):
            check((family[:, j] == k).sum() == int(r[count]), "Family genotype counts changed")
    resolved = [transmissions(*family[:, [0, 1, k]].T) for k in (2, 3)]
    return people, sorted(pairs), gt, np.stack([r[0] for r in resolved], axis=1), snp, pins


def archive(meta, folder):
    runs = [r for r in table(meta, "archive") if r["status"] == "retained"]
    dates = {r["sample"]: r for r in table(meta, "archive_sample")}
    people, files, inputs = [], [], []
    for r in runs:
        name = r["sample"]
        d = dates[name]
        people.append(dict(name=name, assay=name, source="reads", date=float(d["midpoint"]),
                           country=d["site"].split("|")[0], site=d["site"], index=int(r["roster_index"])))
        paths = []
        for kind, pin in (("pileups", "pileup_sha256"), ("checkpoints", "phase_sha256")):
            p = verify(folder/r["source"]/kind/(name+".npz"), r[pin])
            paths.append(p)
            files.append(dict(sha256=r[pin], bytes=p.stat().st_size, kind=kind))
        inputs.append(paths)
    check(len(people) == len(dates) == 33, "Study 83 eligibility")
    return people, files, inputs


def alignment(h, markers):
    """Match Study 83's cross-panel transversions and retain original marker indices."""
    pos = h["variants/POS"][:]
    check(len(np.unique(pos)) == len(pos), "Duplicated Phase 3 position")
    bp, col, alleles = zip(*markers)
    bp = np.asarray(bp)
    _, inv, count = np.unique(bp, return_inverse=True, return_counts=True)
    use = (count[inv] == 1) & np.isin(alleles, ["AC", "CA", "GT", "TG"])
    _, ix, j = np.intersect1d(bp[use], pos, return_indices=True)
    ix = np.flatnonzero(use)[ix]
    ref = h["variants/REF"].asstr()[:].ravel()[j]
    alt = h["variants/ALT"].asstr()[:, 0][j]
    ab = np.array(alleles)[ix]
    flip = ab == np.char.add(ref, alt)
    ok = flip | (ab == np.char.add(alt, ref))
    return np.array(col)[ix[ok]], j[ok], flip[ok]


def make(args):
    import h5py

    _, ledger = survey(args.evidence)
    donors(args.public, Path("studies/calibration/inputs.tsv"))
    dg, pairs, gt, tr, snp, pins = direct(args.meta, args.aadr)
    people, files, inputs = archive(args.meta, args.adna)
    check(len({r["name"] for r in dg+people}) == 101, "Sample overlap")
    grid = {ch: [] for ch in CHROMS}
    with snp.open() as stream:
        for i, line in enumerate(stream):
            _, chrom, _, bp, a, b = line.split()
            if int(chrom) in grid:
                grid[int(chrom)].append((int(bp), i, a+b))
    args.out.mkdir()
    caches = {}
    for c in CHROMS:
        with h5py.File(args.public/f"ref/chr{c}.hdf5") as h:
            cols, j, flip = alignment(h, grid[c])
        ipath = args.inputs/f"{c}.npz"
        with np.load(verify(ipath, ledger["inputs"]["files"][ipath.name])) as info:
            m = info["cols"]
        _, u, v = np.intersect1d(cols, m, return_indices=True)
        read = np.full((len(m), len(inputs)), -1, np.int8)
        depth = np.zeros_like(read, dtype=np.int32)
        imp = np.full((*read.shape, 2), -1, np.int8)
        hom = np.full((len(cols), len(inputs)), -1, np.int8)
        for k, (pile, checkpoint) in enumerate(inputs):
            with np.load(pile) as x, np.load(checkpoint) as y:
                ref = x[f"rc_{c}"][j[u]].astype(int)
                alt = x[f"ac_{c}"][j[u]].astype(int)
                depth[v, k] = ref + alt
                dose = read_dosage(ref, alt)
                read[v, k] = np.where(flip[u] & (dose >= 0), 2-dose, dose)
                gp = y[f"gp_{c}"][j]
                hom[:, k] = np.where((gp[:, 0] >= .99) | (gp[:, 2] >= .99),
                                     (gp[:, 2] >= .99) ^ flip, -1)
                calls = y[f"gt_{c}"][j[u]].astype(int)
                usable = ((gp[u].max(axis=1) >= .99) & (calls >= 0).all(axis=1)
                          & (calls <= 1).all(axis=1) & (calls.sum(axis=1) == gp[u].argmax(axis=1)))
                imp[v[usable], k] = (calls ^ flip[u, None])[usable]
        fname = args.out/f"{c}.npz"
        np.savez(fname, cols=m, direct=gt[m], transmitted=tr[m], aligned=v, read=read,
                 depth=depth, imputed=imp, concordance_cols=cols, homozygous=hom)
        caches[fname.name] = digest(fname)
    data = dict(design=DESIGN, people=dg+people, links=pairs, meta=META, aadr=pins, products=files,
                files=caches, runtime=[platform.python_version(), np.__version__, h5py.__version__])
    (args.out/"inventory.json").write_text(json.dumps(data, indent=2, sort_keys=True)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("meta", "aadr", "adna", "public", "inputs", "evidence", "out"):
        parser.add_argument("--"+key, type=Path, required=True)
    make(parser.parse_args())
