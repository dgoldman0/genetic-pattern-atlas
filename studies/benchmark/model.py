"""Local two-copy prediction from diploid anchors and sparse neighbors."""
from pathlib import Path
import sys

import numpy as np

from prepare import digest

TOOLS = {
    "scan_consensus.py": "75fba4cce1f3d52b48781eeb21c2cb26487f914274bd6a3ff55897998ef72c8c",
    "prescreen_global.py": "d70e3835fe0eb32c23611dc5cdfb22a7164ec29c7634e3ec086f5bf7c45bc0fe",
}
# Ordered states for the focal and opposite copy at one marker.
A = np.array([0., 0., 1., 1.])[:, None]
B = np.array([0., 1., 0., 1.])[:, None]
PRIOR = np.array([.5, .125, .125, .125, .125])
PRIMARY = ("joint", "seed", "pooled", "mean", "pair_max", "pair_sum", "consensus", "rewired")
SEARCH = PRIMARY + ("joint_tv", "joint_common")
PREDICT = PRIMARY + ("frequency",)


def scanner(path):
    """Import the two pinned source files from an external directory."""
    for name, expected in TOOLS.items():
        if digest(path / name) != expected:
            raise ValueError(f"Discovery source mismatch in {name}")
    sys.path.insert(0, str(path.resolve()))
    import scan_consensus
    for name in TOOLS:
        if Path(sys.modules[name[:-3]].__file__).resolve() != (path / name).resolve():
            raise ValueError("wrong module origin")
    return scan_consensus


def flip(p, error):
    return error + (1 - 2 * error) * p


def genotype(g, x, y):
    """Likelihood of an unordered genotype. A missing observation contributes one."""
    return np.where(g == 0, (1-x)*(1-y),
                    np.where(g == 1, x*(1-y) + (1-x)*y, np.where(g == 2, x*y, 1.)))


def one(g, p):
    return np.where(g == 0, 1-p, np.where(g == 1, p, 1.))


def normalize(w):
    return w / w.sum(axis=0)


def anchors(dip, q, error):
    """P(A,B | AB,AC), plus site evidence relative to AB,CD."""
    x, y, u = flip(A, error), flip(B, error), flip(q, error)
    prior = np.where(A, q, 1-q) * np.where(B, q, 1-q)
    w = prior * genotype(dip[0], x, y) * genotype(dip[1], x, u)
    null = genotype(dip[0], u, u) * genotype(dip[1], u, u)
    return normalize(w), np.log(w.sum(axis=0) / null)


def copies(w):
    return w[2] + w[3], w[1] + w[3]


def history_weights(sparse, base, q, error, block, visible):
    """Soft assignments by half. Each 1 cM block is predicted without its own votes."""
    a, b = copies(base)
    u = flip(q, error)
    bg = one(sparse, u)
    # Each column indexes the block for which the assignment will be used.
    other = (block[:, None] != np.arange(8)) & visible[:, None]
    loga = np.log(one(sparse, flip((a+q)/2, error)) / bg)
    logb = np.log(one(sparse, flip((b+q)/2, error)) / bg)
    left = loga @ (other & (block[:, None] < 4))
    right = loga @ (other & (block[:, None] >= 4))
    evidence = np.stack((left+right, logb @ other, left, right, np.zeros_like(left)))
    logp = np.log(PRIOR)[:, None, None] + .25 * evidence
    return normalize(np.exp(logp - logp.max(axis=0)))


def update(sparse, base, q, error, block, visible):
    """Compare both local copies while integrating over each uncertain neighbor."""
    h = history_weights(sparse, base, q, error, block, visible)
    wa = (h[0] + np.where(np.arange(8) < 4, h[2], h[3]))[:, block]
    wb = h[1][:, block]
    u = flip(q, error)
    out, pooled = [], []
    for a, b in zip(A[:, 0], B[:, 0]):
        # A single observed allele comes from the shared copy half the time.
        p = u + (.5 - error) * (wa * (a-q) + wb * (b-q))
        out.append(one(sparse, p).prod(axis=0))
        pooled.append(one(sparse, flip((a+q)/2, error)).prod(axis=0))
    return normalize(base * out), normalize(base * pooled)


def separate(dip, sparse, q, error):
    """Posterior of a randomly tagged allele using each person in isolation."""
    u = flip(q, error)
    def lik(t):
        x = flip(t, error)
        return np.vstack((genotype(dip, x, u), one(sparse, (x+u)/2)))
    alt = q * lik(1)
    return alt / (alt + (1-q)*lik(0))


def scores(pred, opposite, target, q, error, block, visible):
    """Log likelihood advantage over partial and absent copies, one row per model."""
    u = flip(q, error)
    def by_half(probs):
        w = flip((np.atleast_2d(probs) + q)/2, error)
        yes = np.log(w/u)
        no = np.log((1-w)/(1-u))
        return [yes @ ((target == 1) & keep).T + no @ ((target == 0) & keep).T
                for keep in (visible & (block < 4), visible & (block >= 4))]
    left, right = by_half(pred)
    competitor = np.maximum(0., np.maximum(left, right))
    if opposite is not None:
        l_b, r_b = by_half(opposite)
        competitor = np.maximum(competitor, l_b + r_b)
    return left + right - competitor


def consensus(tool, dip, target, q, bp, tv, visible):
    """Original forced-allele and split screen, stopping before any flank audit."""
    values, called, conflicts = tool.build_consensus_template(np.where(dip < 0, 3, dip))
    usable = (q >= .05) & (q <= .95)
    forced = usable & ((values == 2) | (values == 0))
    pred = np.where(forced, values / 2, q)
    both = np.full(len(target), np.inf)
    parity = ((bp - bp.min()) // 250_000) % 2
    for side in (0, 1):
        part = visible & usable & (parity == side)
        idx = part & forced
        if idx.sum() < 32 or conflicts[part].sum() > .025 * max(1, called[part].sum()):
            return pred, np.full_like(both, -np.inf)
        g = target[:, idx]
        raw = np.where(g < 0, 3, g*2)
        p = np.where(values[idx] == 2, q[idx], 1-q[idx])
        _, z, _, _, _, _, passed = tool.eval_template_scores(
            raw, values[idx], p, tv[idx], min_n=25, min_tv=5, min_z=2.5, min_ztv=0.)
        both = np.minimum(both, np.where(passed, z, -np.inf))
    return pred, both


def compare(tool, dip, sparse, shuffled, target, q, error, bp, tv, block, visible):
    """No truth, labels, founder phase, candidate order key or hidden outcomes enter."""
    base, evidence = anchors(dip, q, error)
    joint, pooled = update(sparse, base, q, error, block, visible)
    rewired, _ = update(shuffled, base, q, error, block, visible)
    persons = separate(dip, sparse, q, error)
    vals = np.vstack((np.where(dip < 0, -1., dip / 2), sparse))
    mean = (np.maximum(vals, 0).sum(axis=0) + q) / ((vals >= 0).sum(axis=0) + 1)
    con, con_score = consensus(tool, dip, target, q, bp, tv, visible)
    states = dict(joint=joint, seed=base, pooled=pooled, rewired=rewired)
    a, b = zip(*(copies(w) for w in states.values()))
    predict = dict(zip(states, a))
    predict.update(mean=mean, pair_max=persons[0], pair_sum=persons.mean(axis=0),
                   consensus=con, frequency=q)
    reject = np.full(len(target), -np.inf)
    ranking = dict.fromkeys(SEARCH, reject)
    ranking["consensus"] = con_score
    if evidence[visible].sum() > 0:
        ranking.update(zip(states, scores(np.array(a), np.array(b), target, q, error, block, visible)))
        solo = scores(np.vstack((mean, persons)), None, target, q, error, block, visible)
        ranking.update(mean=solo[0], pair_max=solo[1:].max(axis=0), pair_sum=solo[1:].sum(axis=0))
    for name, eligible in (("joint_tv", tv), ("joint_common", (q >= .05) & (q <= .95))):
        mask = visible & eligible
        if evidence[mask].sum() > 0:
            w, _ = update(sparse, base, q, error, block, mask)
            ranking[name] = scores(*copies(w), target, q, error, block, mask)[0]
    return predict, ranking
