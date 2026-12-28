"""Local allele evidence, simultaneous transmission paths and cross-chromosome priors."""
from functools import lru_cache
from itertools import combinations, product
from pathlib import Path
import hashlib
import sys

import numpy as np
from genetic_kinship import model as kinship

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "calibration"))
import survey as previous

local = previous.model
ERROR = .02
SWITCH = kinship.transitions([1, 1], [0, 1])[1]
RELATIVE = 2 * SWITCH * (1 - SWITCH)


@lru_cache(None)
def space(groups):
    """Rows are hidden copy assignments. Columns of membership are active sets."""
    sets = [s for size in range(3) for s in combinations(range(groups), size)]
    state = [(s, bits) for s in sets for bits in product(range(2), repeat=len(s))]
    active = np.array([[s == a for a in sets] for s, _ in state], float)
    design = np.zeros((len(state), 2 * groups))
    move = np.zeros((len(state), len(state)))
    for i, (s, bits) in enumerate(state):
        for g, b in zip(s, bits):
            design[i, 2*g+b] = 1
        for j, (t, other) in enumerate(state):
            if s == t:
                move[i, j] = np.prod([RELATIVE if a != b else 1 - RELATIVE
                                      for a, b in zip(bits, other)])
    sizes = np.array([len(s) for s in sets])
    mass = (.7, .3) if groups == 1 else (.4, .3, .3)
    prior = np.array([mass[n] / (sizes == n).sum() for n in sizes])
    use = np.array([[.6**len(a) * .4**(len(s)-len(a)) if set(a) <= set(s) else 0.
                     for a in sets] for s in sets])
    # A fresh activation can occur even for a person with no previous assignment.
    activation = .9 * use + .1 * (prior @ use)
    return design, move, active, prior, activation


def norm(x):
    return x / x.sum(axis=-1, keepdims=True)


def ratio(calls, q):
    """Derivative of the per-allele likelihood ratio with respect to one copy."""
    u = local.flip(q, ERROR)
    return (.5 - ERROR) * np.where(calls < 0, 0., np.where(calls == 1, 1/u, -1/(1-u)))


def emissions(calls, copies, q, block, visible, length):
    """Each person supplies one allele per marker, including two-group members."""
    design = space(len(copies)//2)[0]
    out = np.ones((length, len(calls), len(design)))
    # At a site the chance of observing either copy is one half.
    offset = design @ (copies - q)
    weight = ratio(calls, q)
    for b in range(length):
        take = (block == b) & visible
        if take.any():
            ll = np.log1p(weight[:, None, take] * offset[None, :, take]).sum(axis=-1)
            out[b] = np.exp(np.clip(.25 * ll, -6., 6.))
    return out


def pass_messages(e, move, active):
    """Batch by tract. Left/right arrays both exclude the current block."""
    left, right = np.empty_like(e), np.empty_like(e)
    left[:, 0] = 1 / (active @ active.sum(axis=0))
    right[:, -1] = 1.
    for b in range(1, e.shape[1]):
        left[:, b] = norm((left[:, b-1] * e[:, b-1]) @ move)
        right[:, -b-1] = norm((right[:, -b] * e[:, -b]) @ move.T)
    # A common scale factor cancels between membership hypotheses.
    likelihood = (left[:, -1] * e[:, -1]) @ active
    return left * right, likelihood


def history(likelihood, prior, activation, scramble=False):
    """Infer active sets from every OTHER chromosome, restarting copy phase."""
    evidence = np.log(likelihood @ activation.T)
    rest = evidence.sum(axis=0) - evidence
    if scramble:
        # All other chromosomes come from a different person of the same role.
        n = rest.shape[1]
        if n < 2:
            raise ValueError("A permutation control needs two people")
        rest = np.stack([np.roll(r, 1 + i % (n - 1), axis=0)
                         for i, r in enumerate(rest)])
    return norm(prior * np.exp(rest - rest.max(axis=-1, keepdims=True))) @ activation


def infer(arrays, groups, modes, *, omit):
    """Return copy probabilities for each chromosome, block and person."""
    design, move, active, prior, activation = space(groups)
    lengths = [len(e) for e in arrays]
    count = len(arrays)
    if any(n < 8 or n % 8 for n in lengths):
        raise ValueError("Expected intact windows")
    data = np.concatenate(arrays)
    output = {}
    for reset in (True, False):
        names = [m for m in modes if (m == "window") == reset]
        if not names:
            continue
        if reset:
            e = data.reshape(-1, 8, *data.shape[1:])
        else:
            # Neutral tails handle chromosomes with different lengths in pedigrees.
            e = np.ones((count, max(lengths), *data.shape[1:]))
            for i, a in enumerate(arrays):
                e[i, :len(a)] = a
        messages, likelihood = pass_messages(e, move, active)
        if not omit:
            messages *= e
        for name in names:
            if name in ("window", "chromosome"):
                weights = prior @ activation
            elif name in ("tracked", "scrambled"):
                weights = history(likelihood, prior, activation, name == "scrambled")[:, None]
            else:
                raise ValueError(name)
            prob = norm(messages * (weights @ active.T)) @ design
            if reset:
                flat = prob.reshape(-1, *prob.shape[2:])
                output[name] = np.split(flat, np.cumsum(lengths)[:-1])
            else:
                output[name] = [p[:n] for n, p in zip(lengths, prob)]
    return output


def assignments(arrays, groups, *, omit, controls=True):
    modes = ["window", "chromosome", "tracked"]
    if controls:
        modes.append("scrambled")
    result = infer(arrays, groups, modes, omit=omit)
    if controls:
        # The state order is null, the singleton pairs, then the doubletons.
        parts = [infer([e[..., [0, 1+2*g, 2+2*g]] for e in arrays], 1, ["tracked"],
                       omit=omit)["tracked"] for g in range(groups)]
        result["independent"] = [np.concatenate(rows, axis=-1) for rows in zip(*parts)]
    return result


def anchors(dip, q):
    base, gate = zip(*(local.anchors(d, q, ERROR) for d in dip))
    copies = np.vstack([local.copies(w) for w in base])
    return np.array(base), np.array(gate), copies


def reconstruct(base, copies, calls, q, block, probability, independent=False):
    """Integrate over uncertain copy assignments without duplicating a person's vote."""
    weights = probability[block].transpose(1, 2, 0)
    diff = copies - q
    overall = (weights * diff).sum(axis=1)
    scale = ratio(calls, q)
    out = []
    for g, w in enumerate(base):
        a, b = weights[:, 2*g:2*g+2].transpose(1, 0, 2)
        # Condition the two copies of this parent. Marginalize the other source.
        rest = 0 if independent else overall - a * diff[2*g] - b * diff[2*g+1]
        term = (rest + a * (local.A[:, None] - q) + b * (local.B[:, None] - q))
        post = local.normalize(w * np.prod(1 + scale * term, axis=1))
        out.extend(local.copies(post))
    return np.array(out)


def validate_inputs(panel):
    index = ROOT.parent / "calibration/evidence/panel/arrays.tsv"
    if previous.digest(index) != "e40f8ae6fed21082deb07cc7414d0ac7c2b45c9e6f4db12cacb7f3afbcc8a79b":
        raise ValueError("Unexpected panel release")
    if previous.digest(panel / "arrays.tsv") != previous.digest(index):
        raise ValueError("Unverified prepared panels")
    if hashlib.sha256(Path(kinship.__file__).read_bytes()).hexdigest() != (
            "1062a4496e5e0e731d189493c64cfb55cbd49f180acd6e2546e40ba40e5b5905"):
        raise ValueError("Unexpected Genetic Kinship model")
    return previous.inputs(panel)
