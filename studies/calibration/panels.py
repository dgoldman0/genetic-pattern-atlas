"""Prepare marker-matched public data and disjoint observation masks. No scoring."""
import argparse
from collections import defaultdict
import csv
import hashlib
from pathlib import Path
import sys
import numpy as np

ROOT = Path(__file__).resolve().parent
PILOT = ROOT.parent / "benchmark"
sys.path.insert(0, str(PILOT))
from prepare import digest, write
from metrics import read_rows

FIT = ("JPT", "TSI", "ITU")
TEST = ("CHB", "FIN", "GIH", "LWK")
POPS = FIT + TEST


def check(ok, why):
    if not ok:
        raise ValueError(why)


def checked(folder):
    for row in read_rows(ROOT / "inputs.tsv"):
        p = folder / row["file"]
        check(p.stat().st_size == int(row["bytes"]) and digest(p) == row["sha256"], p)


def roster(folder):
    parents = {child: (f, m) for child, f, m, sex in
               [s.split() for s in (folder / "pedigree.txt").read_text().splitlines()[1:]]}
    groups = {r["sample"]: (r["pop"], r["super_pop"])
              for r in read_rows(folder / "population.tsv")}
    excluded = {s for kid, pair in parents.items() if pair != ("0", "0") for s in (kid, *pair)}
    clean = sorted(set(groups)-excluded)
    check(len(parents) == 3202 and len(groups) == 2504 and len(clean) == 1399, "pedigree")
    return parents, groups, clean


def quartets(parents, groups):
    families = defaultdict(list)
    for child, pair in parents.items():
        if "0" not in pair:
            families[pair].append(child)
    check(len(families) == 597 and sum(map(len, families.values())) == 602, "family roster")
    out = []
    for pair, kids in sorted(families.items()):
        if len(kids) != 2:
            continue
        family = (*pair, *sorted(kids))
        region, = {groups[s][1] for s in family if s in groups}
        extensions = [(p, other, kid) for kid, pp in parents.items() if "0" not in pp
                      for p in kids if p in pp for other in pp if other != p]
        check(len(extensions) <= 1, "ambiguous grandchild")
        out.append((family, region, extensions))
    check(len(out) == 5 and sum(bool(e) for f, r, e in out) == 3, "two-child families")
    return out


def unpack(packed, idx):
    return ((packed[:, idx // 4] >> (6 - 2*(idx % 4)).astype(np.uint8)) & 3).astype(np.int8)


def aligned(sites, f):
    """Exact GRCh37 matches only. Return HDF5 indices, AADR indices and dosage flip."""
    pos = f["variants/POS"][:]
    ref = f["variants/REF"].asstr()[:]
    alt = f["variants/ALT"].asstr()[:]
    mono = (alt[:, 1:] == "").all(axis=1)
    cm = f["variants/MAP"][:].astype(float) * 100
    unique = np.r_[True, np.diff(pos) > 0] & np.r_[np.diff(pos) > 0, True]
    keep = []
    for i in np.flatnonzero(unique & mono & (cm >= 0)):
        a, b = ref[i], alt[i, 0]
        if a not in set("ACGT") or b not in set("ACGT") or a == b or {a,b} in ({"A","T"},{"G","C"}):
            continue
        item = sites.get(int(pos[i]))
        if item and item[1:] in ((a, b), (b, a)):
            keep.append((i, item[0], int(item[1] == a), int((a in "AG") != (b in "AG"))))
    j, ids, flip, tv = np.array(keep).T
    check(np.all(np.diff(pos[j]) > 0) and np.all(np.diff(cm[j]) >= 0), "map order")
    return pos[j], cm[j], j, ids, flip.astype(bool), tv.astype(bool)


def reference(folder, out, groups, clean):
    import h5py
    target = folder / "target_32panel_dated"
    family = folder / "diploid_karasuk3"
    people = list(read_rows(target / "panel.tsv"))
    ids = [r["master_id"] for r in people]
    check(len(ids) == len(set(ids)) == 11503 and all(r["role"] == "PRIMARY" for r in people),
          "historical identities")
    fit = np.array([int(hashlib.sha256(x.encode()).hexdigest(), 16) % 3 == 0 for x in ids])
    with np.load(target / "panel.npz") as z:
        check(z["genetic_id"].tolist() == [r["genetic_id"] for r in people], "mask order")
        check(str(z["snp_sha256"]) == digest(target/"markers.snp"), "mask map")
        packed = z["packed_mat"]
    with np.load(family / "panel.npz") as z:
        check(z["genetic_id"].tolist() == ["I3950.DG","I3388.DG","I3949.DG","I6714.DG"],
              "Karasuk order")
        check(str(z["snp_sha256"]) == digest(target/"markers.snp"), "family map")
        direct = z["packed_mat"]
    counts, inventory = [], []
    by_chrom = defaultdict(dict)
    with (target / "markers.snp").open() as f:
        for i, line in enumerate(f):
            _, c, _, bp, a, b = line.split()
            if not (c.isdigit() and 1 <= int(c) <= 22):
                continue
            row = by_chrom[int(c)]
            row[int(bp)] = (i, a, b) if int(bp) not in row else None
    check(packed.shape[1] == direct.shape[1] == (i+4)//4, "marker count")
    for c in range(1,23):
        with h5py.File(folder / f"ref/chr{c}.hdf5") as f:
            names = f["samples"].asstr()[:].tolist()
            check(len(names) == 2504 and set(names) == set(groups), "haplotype identities")
            index = {n:i for i,n in enumerate(names)}
            bp, cm, take, markers, flip, tv = aligned(by_chrom.pop(c), f)
            gt = f["calldata/GT"][:][take]
        check(gt.min() == 0 and gt.max() == 1, "incomplete phased genotypes")
        family_g = unpack(direct, markers).T
        family_g = np.where(family_g == 3, -1, np.where(flip[:,None], 2-family_g, family_g))
        q = (gt[:,[index[n] for n in clean]].sum(axis=(1,2)) + .5) / (2*len(clean)+1)
        np.savez(out / f"direct{c}.npz", bp=bp, cm=cm, tv=tv, g=family_g, q=q)
        mask = np.empty((len(people), (len(markers)+7)//8), np.uint8)
        for lo in range(0,len(mask),256):
            raw = unpack(packed[lo:lo+256], markers)
            mask[lo:lo+256] = np.packbits(raw != 3, axis=1)
        np.savez(out / f"mask{c}.npz", mask=mask, fit=fit)
        start, end = int(np.ceil(cm[0])), int(np.floor(cm[-1]))
        for pop in POPS:
            donors = [index[n] for n in clean if groups[n][0] == pop]
            check(len(donors) >= 94, "donor pool")
            counts_ref = gt[:,donors[:40]].sum(axis=(1,2)).astype(int)
            pick = np.flatnonzero((counts_ref >= 2) & (counts_ref <= 78))
            h = np.ascontiguousarray(gt[pick][:,donors[40:]])
            check(len({h[:,i].sum(axis=1).tobytes() for i in range(h.shape[1])}) == h.shape[1],
                  "duplicate donor")
            np.savez(out / f"{pop}{c}.npz", bp=bp[pick], cm=cm[pick], ac=counts_ref[pick],
                     tv=tv[pick], hap=h, idx=pick)
            for left in range(start,end-7,8):
                sub = cm[pick]
                block = np.floor(sub[(sub >= left) & (sub < left+8)]-left).astype(int)
                counts.append(dict(pop=pop, chrom=c, start=left, markers=len(block),
                                   blocks=len(set(block)), minimum_block=int(np.bincount(
                                       block, minlength=8).min())))
        inventory.append(dict(chrom=c, matched=len(bp), reverse=int(flip.sum()), tv=int(tv.sum()),
                              start=start, end=end, windows=(end-start)//8,
                              fit_masks=int(fit.sum()), test_masks=int((~fit).sum())))
        print(c, len(take), start, end, flush=True)
        del gt, mask
    write(out/"windows.tsv", counts)
    write(out/"alignment.tsv", inventory)


def modern(folder, out, parents, groups, clean):
    """Keep only modern quartets, their descendants, frequency donors and candidate peers."""
    from cyvcf2 import VCF
    families = quartets(parents, groups)
    regions = {region for _,region,_ in families}
    donors = {r: [s for s in clean if groups[s][1] == r][:59] for r in regions}
    family_ids = {s for family,_,_ in families for s in family}
    for _,_,ext in families:
        for p, spouse, gc in ext:
            family_ids.update([spouse, gc])
    names = sorted(family_ids | {s for pool in donors.values() for s in pool})
    index = {n:i for i,n in enumerate(names)}
    stats = []
    for c in (20,21,22):
        vcf = VCF(str(folder/f"chr{c}.vcf.gz"), lazy=True)
        check(len(vcf.samples) == 3202 and set(vcf.samples) == set(parents), "modern IDs")
        vcf.set_samples(names)
        reorder = [vcf.samples.index(n) for n in names]
        bp, cm, tv, g = [], [], [], []
        for v in vcf:
            if not v.is_snp or len(v.ALT) != 1:
                continue
            a, b = v.REF, v.ALT[0]
            af, pos = v.INFO.get("AF"), v.INFO.get("CM")
            if (a not in set("ACGT") or b not in set("ACGT") or a == b or af is None
                    or not .05 <= af <= .95 or pos is None or not np.isfinite(pos) or pos < 0):
                continue
            check(v.CHROM == f"chr{c}", "chromosome mismatch")
            h = v.genotype.array()[:,:2]
            if h.min() < 0 or h.max() > 1:
                continue
            g.append(h[reorder].sum(axis=1,dtype=np.int8))
            bp.append(v.POS)
            cm.append(pos)
            tv.append((a in "AG") != (b in "AG"))
        vcf.close()
        bp, cm, tv, g = map(np.asarray, (bp, cm, tv, g))
        check(np.all(np.diff(cm) >= 0) and np.all(np.diff(bp) >= 0), "modern marker order")
        unique = np.r_[True, np.diff(bp) > 0] & np.r_[np.diff(bp) > 0, True]
        idx = np.flatnonzero(unique)
        first = np.unique(np.floor(cm[idx]*200),return_index=True)[1]
        idx = idx[first]
        for i, (family, region, extra) in enumerate(families):
            refs = [index[s] for s in donors[region]]
            q = (g[idx][:,refs[:40]].sum(axis=1)+.5) / 81
            cols = list(family)
            mid = -1
            if extra:
                (p, spouse, gc), = extra
                mid = cols.index(p)
                cols += [spouse,gc]
            x = g[idx][:,[index[s] for s in cols]]
            peers = g[idx][:,refs[40:]]
            check(len(set(cols+donors[region])) == len(cols)+59, "relative in references")
            np.savez(out/f"modern{i}_{c}.npz", bp=bp[idx], cm=cm[idx], tv=tv[idx],
                     g=x, q=q, mid=mid, peers=peers)
            stats.append(dict(family=i,region=region,chrom=c,markers=len(idx),grandchild=int(mid>=0)))
        print("modern",c,len(idx),flush=True)
    write(out/"families.tsv",stats)
    for c in (14,22):
        with np.load(folder / f"ancient{c}.npz") as z:
            np.savez(out / f"imputed{c}.npz", bp=z["pos"],cm=z["cm"],tv=z["tv"],g=z["g"],q=z["freq"])


if __name__ == "__main__":
    import h5py
    import cyvcf2
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("inputs", type=Path)
    ap.add_argument("out", type=Path)
    args = ap.parse_args()
    checked(args.inputs)
    args.out.mkdir(exist_ok=False, parents=True)
    parents, groups, clean = roster(args.inputs)
    reference(args.inputs, args.out, groups, clean)
    modern(args.inputs, args.out, parents, groups, clean)
    write(args.out/"runtime.tsv",[dict(python=sys.version.split()[0],numpy=np.__version__,
          cyvcf2=cyvcf2.__version__,h5py=h5py.__version__,code=digest(Path(__file__)))])
    write(args.out/"arrays.tsv",[dict(file=p.name,bytes=p.stat().st_size,sha256=digest(p))
                                for p in sorted(args.out.glob("*.npz"))])
