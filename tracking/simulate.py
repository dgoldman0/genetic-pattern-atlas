"""Paired sparse networks on the v1 autosomal panels. Labels stay outside fitting."""
from dataclasses import dataclass
from pathlib import Path
import argparse
import multiprocessing as mp

import numpy as np

import paths as p

s = p.previous
G, NEIGHBORS, CANDIDATES = 3, 15, 20
METHODS = ("pilot", "window", "chromosome", "independent", "tracked", "scrambled", "new")
REGIMES = ("recurrent", "sparse", "turnover")
N = 8


@dataclass
class Data:
    q: np.ndarray
    block: np.ndarray
    visible: np.ndarray
    dip: np.ndarray
    neighbors: np.ndarray
    candidates: np.ndarray


@dataclass
class Truth:
    copies: np.ndarray
    active: np.ndarray
    target: np.ndarray
    replace: np.ndarray


def transmissions(rng, n):
    switch = rng.random((n, 24)) < p.SWITCH
    switch[:, 0] = rng.integers(2, size=n)
    return np.cumsum(switch, axis=1) % 2


def layout(rng, n, pairs):
    roles = [(0, 1), (1, 2), (0, 2)] * pairs + [(0,), (1,), (2,)]
    roles += [()] * (n - len(roles))
    pattern = np.zeros((n, G), bool)
    for i, role in enumerate(roles):
        for j in role:
            pattern[i, j] = True
    return rng.permutation(pattern)


def generate(rng, z, masks, identities, donors, start, roles, regime):
    """Use independent meioses for each active contribution and either child copy."""
    take = slice(*np.searchsorted(z["cm"], [start, start+24]))
    block = (z["cm"][take]-start).astype(int)
    q = (z["ac"][take]+.5)/81.
    seq = z["hap"][take][:, donors].transpose(1, 2, 0).copy()
    m = len(q)
    parent, child, rest = np.split(seq, [G, 2*G])
    marker = np.arange(m)
    via = transmissions(rng, G)
    a = parent[np.arange(G)[:, None], via[:, block], marker]
    b = parent[np.arange(G)[:, None], 1-via[:, block], marker]
    child[:, 0] = a
    copies = np.stack((a, b), axis=1).reshape(2*G, m)

    perm = np.vstack((rng.permutation(roles[:NEIGHBORS]), rng.permutation(roles[NEIGHBORS:])))
    current = perm if regime == "turnover" else roles
    rate = .15 if regime == "sparse" else .65
    active = current & (rng.random(current.shape) < rate)
    draw = transmissions(rng, len(rest)*G).reshape(len(rest), G, 24)
    full = active[..., None] & (draw == via)
    for person, member in enumerate(active):
        for j, g in enumerate(np.flatnonzero(member)):
            rest[person, j] = parent[g, draw[person, g, block], marker]

    # The stress test substitutes three never-assigned candidates, matching masks.
    replace = rng.choice(np.flatnonzero(~current[NEIGHBORS:].any(axis=1)), G, replace=False)
    extra = rest[NEIGHBORS+replace].copy()
    stress = np.zeros((G, G, 24), bool)
    for g in range(G):
        same = np.ones(24, bool)
        same[np.arange(0, 24, 8) + 7*rng.integers(2, size=3)] = False
        extra[g, 0] = np.where(same[block], a[g], b[g])
        stress[g, g] = same

    withheld = np.arange(0, 24, 4) + rng.integers(4, size=6)
    visible = ~np.isin(block, withheld)
    dip = np.stack((parent, child), axis=1)
    error = rng.random(dip.shape) < p.ERROR
    dip = np.where(rng.random((G, 2, m)) < .2, (dip ^ error).sum(axis=2), -1)
    dip[:, 1, ~visible] = -1
    idx = z["idx"][take]
    mask = masks[identities[:, None], idx//8]
    seen = ((mask >> (7-idx%8).astype(np.uint8)) & 1).astype(bool)
    first = rng.random(seen.shape) < .5
    noise = rng.random(seen.shape) < p.ERROR
    def observe(values, positions):
        x = np.where(first[positions], values[:, 0], values[:, 1]) ^ noise[positions]
        return np.where(seen[positions], x, -1).astype(np.int8)
    observed = observe(rest, slice(None))
    candidates = np.vstack((observed[NEIGHBORS:], observe(extra, NEIGHBORS+replace)))
    candidates[:, ~visible] = -1
    truth = Truth(copies, active[:NEIGHBORS], np.vstack((full[NEIGHBORS:], stress)), replace)
    return Data(q, block, visible, dip, observed[:NEIGHBORS], candidates), truth


def world(panel, expected, pop, repeat, test, regimes):
    rng = np.random.default_rng([90270, s.POPS.index(pop), repeat])
    roles = np.vstack((layout(rng, NEIGHBORS, 2), layout(rng, CANDIDATES, 1)))
    result = {r: [] for r in regimes}
    for c in s.CHROM:
        z = s.load(panel, expected, f"{pop}{c}.npz")
        masks = s.load(panel, expected, f"mask{c}.npz")
        if c == 1:
            donors = rng.choice(z["hap"].shape[1], len(roles)+2*G, replace=False)
            split = masks["fit"]
            identities = rng.choice(np.flatnonzero(~split if test else split), len(roles), replace=False)
        if not np.array_equal(split, masks["fit"]):
            raise ValueError("Mask identities changed")
        start = rng.choice(s.starts(panel, c)[:-2])
        seed = rng.integers(2**60)
        for regime in regimes:
            data, truth = generate(np.random.default_rng(seed), z, masks["mask"], identities,
                                   donors, start, roles, regime)
            result[regime].append((start, data, truth))
    return result


def pilot(d, base, gate):
    out = np.empty((2*G, len(d.q)))
    rank = np.full((3, G, len(d.candidates)), -np.inf)
    for w in range(3):
        ix = (d.block // 8 == w)
        if not ix.any():
            continue
        visible = d.visible[ix]
        q, block = d.q[ix], d.block[ix] % 8
        for g in range(G):
            post, _ = p.local.update(d.neighbors[:, ix], base[g][:, ix], q, p.ERROR, block, visible)
            a, b = p.local.copies(post)
            out[2*g:2*g+2, ix] = (a, b)
            if gate[g, ix][visible].sum() > 0:
                rank[w, g] = p.local.scores(a, b, d.candidates[:, ix], q,
                                             p.ERROR, block, visible)[0]
    return out, rank


def fit(data):
    """Fit without histories, truth labels, candidate answers or pedigree metadata."""
    anchor = [p.anchors(d.dip, d.q) for d in data]
    obs = [p.emissions(d.neighbors, x, d.q, d.block, d.visible, 24)
           for d, (_, _, x) in zip(data, anchor)]
    roles = p.assignments(obs, G, omit=True)
    pred, ranks = {}, {}
    pred["pilot"], ranks["pilot"] = zip(*(pilot(d, base, gate)
                                          for d, (base, gate, _) in zip(data, anchor)))
    for name, path in roles.items():
        pred[name] = [p.reconstruct(base, x, d.neighbors, d.q, d.block, weights,
                                    independent=name == "independent")
                      for d, (base, _, x), weights in zip(data, anchor, path)]
        candidates = [p.emissions(d.candidates, template, d.q, d.block, d.visible, 24)
                      for d, template in zip(data, pred[name])]
        if name == "independent":
            parts = [p.infer([e[..., [0, 1+2*g, 2+2*g]] for e in candidates],
                             1, ["tracked"], omit=False)["tracked"] for g in range(G)]
            result = [np.concatenate(rows, axis=-1) for rows in zip(*parts)]
        elif name == "scrambled":
            parts = [p.infer([e[:, subset] for e in candidates], G, [name], omit=False)[name]
                     for subset in (slice(CANDIDATES), slice(CANDIDATES, None))]
            result = [np.concatenate(rows, axis=1) for rows in zip(*parts)]
        else:
            modes = [name, "chromosome"] if name == "tracked" else [name]
            result = p.infer(candidates, G, modes, omit=False)
            if name == "tracked":
                ranks["new"] = score(result["chromosome"])
            result = result[name]
        ranks[name] = score(result)
    for i, d in enumerate(data):
        for w in range(3):
            supported = np.ones(len(d.candidates), bool)
            for half in range(2):
                pos = (d.block//4 == 2*w+half) & d.visible
                supported &= (d.candidates[:, pos] >= 0).any(axis=1)
            for r in ranks.values():
                r[i][w, :, ~supported] = -np.inf
    return pred, ranks, roles


def score(results):
    return [v[:, :, ::2].reshape(3, 8, len(v[0]), G).min(axis=1).transpose(0, 2, 1)
            for v in results]


def losses(key, data, truth, predictions, roles):
    for name, estimates in predictions.items():
        for subset in ("gap", "all", "opposite"):
            n = correct = 0
            loss = 0.
            for d, y, values in zip(data, truth, estimates):
                ix = slice(int(subset == "opposite"), None, 2)
                mask = np.broadcast_to(~d.visible, (G, len(d.q)))
                if subset == "gap":
                    mask = mask & (d.dip[:, 0] < 0)
                diff = np.abs(y.copies[ix][mask] - values[ix][mask])
                n += len(diff)
                loss += diff @ diff
                correct += (diff < .5).sum() + .5 * (diff == .5).sum()
            yield dict(**key, method=name, metric=subset, n=n, correct=correct,
                       loss=format(loss, ".12g"))
        if name not in roles:
            continue
        n = correct = 0
        for y, path in zip(truth, roles[name]):
            probs = path.mean(axis=0).reshape(NEIGHBORS, G, 2).sum(axis=2)
            dual = y.active.sum(axis=1) == 2
            hit = np.where(y.active, probs, np.inf).min(axis=1) > np.where(
                y.active, -np.inf, probs).max(axis=1)
            n += dual.sum()
            correct += (dual & hit).sum()
        yield dict(**key, method=name, metric="dual", n=n, correct=correct, loss=".")


def searches(key, starts, truth, ranks):
    for i, (start, y) in enumerate(zip(starts, truth)):
        for w in range(3):
            lengths = y.target[:, :, 8*w:8*w+8].sum(axis=2)
            for person, count in enumerate(lengths):
                sample = "stress" if person >= CANDIDATES else (
                    "ordinary" if person in y.replace else "both")
                # Compact rows keep all three group scores for each person.
                row = dict(**key, chrom=i+1, start=start+8*w, person=person, sample=sample,
                           truth="".join(map(str, count)))
                for name in METHODS:
                    row[name] = ",".join(format(x, ".9g") if np.isfinite(x) else "."
                                         for x in ranks[name][i][w, :, person])
                yield row


def task(args):
    panel, expected, pop, repeat, test, out = args
    regimes = REGIMES if test else REGIMES[:1]
    batch = world(panel, expected, pop, repeat, test, regimes)
    summaries = []
    def stream():
        for regime, series in batch.items():
            starts, data, truth = zip(*series)
            key = dict(pop=pop, rep=repeat, regime=regime)
            predictions, ranks, roles = fit(data)
            summaries.extend(losses(key, data, truth, predictions, roles))
            yield from searches(key, starts, truth, ranks)
    path = out / f"{pop}{repeat}.tsv.gz"
    s.table(path, stream())
    print(path.name, flush=True)
    return dict(file=path.name, sha256=s.digest(path)), summaries


def run(panel, out, workers, train):
    from summarize import verify_seal, seal, thresholds
    expected = p.validate_inputs(panel)
    if train:
        verify_seal(train)
    test = bool(train)
    out.mkdir(parents=True, exist_ok=False)
    jobs = [(panel, expected, pop, rep, test, out)
            for pop in (s.TEST if test else s.FIT) for rep in range(N)]
    with mp.Pool(workers) as pool:
        records, metrics = zip(*pool.map(task, jobs))
    s.write(out/"archives.tsv", records)
    s.write(out/"metrics.tsv", [r for block in metrics for r in block])
    if not train:
        thresholds(out)
        seal(out)
    else:
        s.write(out/"binding.tsv", [dict(training=s.digest(train/"freeze.tsv"))])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("panel", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--train", type=Path)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    run(args.panel, args.output, args.workers, args.train)
