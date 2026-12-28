"""Prepare public chromosome 22 haplotypes. No inference or simulated outcomes."""
from pathlib import Path
import argparse
import csv
import hashlib
import sys

import numpy as np

EXPECTED = {
    "chr22.vcf.gz": "91aeaf0d1e805cf4223c5cbf12e22afc28db1709054c42bd668337219f8fddcc",
    "pedigree.txt": "0f9cfcbadf85fc10a39af88a969c1ae46c8c8efa15f7d5288ef59be82a7a20f9",
    "population.tsv": "b4023dc6ee2d62ee89c8d4d347db4d348e65518d66d346574cdae7a4bbd76858",
}
POPS = ("JPT", "TSI", "CHB", "FIN", "GIH", "LWK")
N_REF = 40
CM = 8
BINS = 200


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def write(path, rows):
    with path.open("x", encoding="utf8", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def pools(folder):
    ped = [line.split() for line in (folder / "pedigree.txt").read_text().splitlines()[1:]]
    ids = {row[0] for row in ped}
    exclude = {i for row in ped if row[1:3] != ["0", "0"] for i in row[:3]}
    with (folder / "population.tsv").open() as f:
        pop = {r["sample"]: r["pop"] for r in csv.DictReader(f, delimiter="\t")}
    if len(ids) != len(ped) or len(ids) != 3202 or len(pop) != 2504 or not set(pop) <= ids:
        raise ValueError("unexpected pedigree or population index")
    groups = {p: sorted(i for i in set(pop) - exclude if pop[i] == p) for p in POPS}
    if min(map(len, groups.values())) < N_REF + 54:
        raise ValueError("not enough distinct founders")
    return ids, groups


def read_chrom(path, ids, names):
    from cyvcf2 import VCF
    vcf = VCF(str(path), lazy=True)
    if set(vcf.samples) != ids or len(vcf.samples) != len(ids):
        raise ValueError("VCF sample identities")
    vcf.set_samples(names)
    index = {name: i for i, name in enumerate(vcf.samples)}
    order = np.array([index[x] for x in names])
    bp, cm, tv, haps = [], [], [], []
    for site in vcf:
        if len(site.ALT) != 1 or not site.is_snp:
            continue
        a, b = site.REF, site.ALT[0]
        if a not in set("ACGT") or b not in set("ACGT") or a == b:
            continue
        pos = site.INFO.get("CM")
        if pos is None or not np.isfinite(pos) or pos < 0:
            continue
        if site.CHROM != "chr22":
            raise ValueError(site.CHROM)
        g = site.genotype.array()
        if g.shape != (len(names), 3) or g[:, :2].min() < 0 or g[:, :2].max() > 1:
            continue
        if np.any((g[:, 2] == 0) & (g[:, 0] != g[:, 1])):
            raise ValueError("unphased call")
        bp.append(site.POS)
        cm.append(pos)
        tv.append((a in "AG") != (b in "AG"))
        haps.append(g[order, :2].astype(np.uint8))
    vcf.close()
    bp, cm = np.asarray(bp), np.asarray(cm)
    if np.any(np.diff(bp) < 0) or np.any(np.diff(cm) < 0):
        raise ValueError("marker order")
    keep = np.r_[True, np.diff(bp) > 0] & np.r_[np.diff(bp) > 0, True]
    return bp[keep], cm[keep], np.asarray(tv)[keep], np.asarray(haps)[keep]


def grid(bp, cm, count):
    """Prefer a low-frequency site every tenth bin, else a common one."""
    mac = np.minimum(count, 2 * N_REF - count)
    idx = np.flatnonzero((mac >= 2) & (cm < int(cm.max() // CM) * CM))
    bins = np.floor(cm[idx] * BINS).astype(int)
    mismatch = (mac[idx] < 4) != (bins % 10 == 0)
    key = (bp[idx].astype(np.uint64) * np.uint64(11400714819323198485))
    order = np.lexsort((key, mismatch, bins))
    return idx[order[np.r_[True, np.diff(bins[order]) > 0]]]


def prepare(folder, out):
    import cyvcf2
    out.mkdir(parents=True, exist_ok=False)
    rows = []
    for name, expected in EXPECTED.items():
        path = folder / name
        if digest(path) != expected:
            raise ValueError(f"source mismatch for {name}")
        source = "1000 Genomes Phase 3 20130502" if name == "population.tsv" else "PRJEB55077"
        rows.append(dict(file=name, source=source, bytes=path.stat().st_size, sha256=expected))
    ids, groups = pools(folder)
    names = [name for pool in groups.values() for name in pool]
    if len(set(names)) != len(names):
        raise ValueError("shared donor")
    bp, cm, tv, g = read_chrom(folder / "chr22.vcf.gz", ids, names)
    counts, offset = [], 0
    print("Distinct complete single-base markers", len(bp), "last cM", cm.max(), flush=True)
    for p, people in groups.items():
        h = g[:, offset:offset + len(people)]
        offset += len(people)
        ac = h[:, :N_REF].sum(axis=(1, 2)).astype(int)
        take = grid(bp, cm, ac)
        out_h = np.ascontiguousarray(h[take, N_REF:])
        nh = out_h.shape[1]
        if np.unique(out_h.reshape(len(take), -1).T, axis=0).shape[0] != 2 * nh:
            raise ValueError("identical donor chromosome")
        filename = out / f"{p}.npz"
        np.savez(filename, bp=bp[take], cm=cm[take], tv=tv[take], ac=ac[take], hap=out_h)
        rows.append(dict(file=filename.name, source="derived GRCh38",
                         bytes=filename.stat().st_size, sha256=digest(filename)))
        for win in range(int(cm.max() // CM)):
            ii = take[(cm[take] // CM) == win]
            counts.append(dict(pop=p, split="calibration" if p in POPS[:2] else "test",
                               window=win, reference=N_REF, donors=nh, markers=len(ii),
                               low_frequency=int((np.minimum(ac[ii], 80 - ac[ii]) < 4).sum()),
                               transversions=int(tv[ii].sum())))
        print(p, nh, len(take), flush=True)
    write(out / "inputs.tsv", rows)
    write(out / "windows.tsv", counts)
    write(out / "preparation.tsv", [dict(python=sys.version.split()[0], numpy=np.__version__,
                                        cyvcf2=cyvcf2.__version__, code=digest(Path(__file__)))])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    prepare(args.inputs, args.out)
