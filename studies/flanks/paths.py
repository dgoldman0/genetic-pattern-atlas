"""Finite copy paths. Each row of a block likelihood is consumed once per arrangement."""
from itertools import product
import math

import numpy as np

ERROR = 0.005
GAP = 12
WIDTH = 8
METHODS = ('joint', 'separate', 'reset', 'swapped', 'single', 'mean')
BITS = np.array(list(product((0, 1), repeat=2)))
STATES = np.array(list(product(range(4), repeat=2)))
FLIPS = np.bitwise_xor(*np.indices((16, 16)))


def switch(cm):
    return -0.5 * math.expm1(-2 * cm / 100)


def transitions(cm):
    """A switch in the query toggles both sibling labels for that parent."""
    q = switch(cm)
    delta = np.zeros(16)
    for draw in product(range(4), repeat=3):
        query, a, b = draw
        changes = BITS[list(draw)].sum()
        delta[4 * (a ^ query) + (b ^ query)] += q**changes * (1 - q)**(6 - changes)
    return delta[FLIPS]


STEP = transitions(1)
ACROSS = transitions(GAP + 1)  # last left block center to first right center


def emissions():
    """Coefficients of p^k (1-p)^(4-k) for each observation and inheritance partition."""
    founder = np.array(list(product((0, 1), repeat=4)))
    # [person, partition, parental side] gives the index of a parental allele.
    alleles = BITS[np.column_stack([np.zeros(16, int), STATES]).T] + [0, 2]
    freq = founder[:, alleles].mean(axis=-1)
    one = ERROR + (1 - 2 * ERROR) * freq
    likelihood = np.stack([1 - one, one, np.ones_like(one)], axis=-1)
    coeff = np.empty((27, 16, 5))
    for code, draws in enumerate(product(range(3), repeat=3)):
        weight = np.prod([likelihood[:, j, :, obs] for j, obs in enumerate(draws)], axis=0)
        for k in range(5):
            coeff[code, :, k] = weight[founder.sum(axis=1) == k].sum(axis=0)
    return coeff


COEFF = emissions()


def likelihood(draws, p):
    """One row per marker and one column per state. Draws are 0, 1 or 2 (missing)."""
    code = draws @ np.array([9, 3, 1])
    k = np.arange(5)
    prior = p[:, None]**k * (1 - p[:, None])**(4 - k)
    return np.einsum('ijk,ik->ij', COEFF[code], prior)


def block_likelihood(draws, p, block):
    observed = likelihood(draws, p)
    q = ERROR + (1 - 2 * ERROR) * p[:, None]
    base = np.where(draws == 2, 1., np.where(draws == 1, q, 1 - q)).prod(axis=1)
    log_ratio = np.zeros((WIDTH, 16))
    np.add.at(log_ratio, block, np.log(observed / base[:, None]))
    return np.exp(np.clip(0.25 * log_ratio, -6, 6))


def norm(x):
    return x / x.sum(axis=-1, keepdims=True)


def left_posterior(left, p, block):
    prior = np.full(16, 1/16)
    for j, emission in enumerate(block_likelihood(left, p, block)):
        prior = norm(prior * emission) @ (STEP if j < WIDTH - 1 else ACROSS)
    return prior


def alternatives(prior):
    # Sever dependence while preserving both four-way query-to-sibling distributions.
    m = prior.reshape(4, 4)
    separate = np.outer(m.sum(axis=1), m.sum(axis=0))
    return np.stack([prior, separate.ravel(), np.full(16, 1/16), m.T.ravel()])


def leave_block_out(priors, emission):
    """Prior at each block conditional on observations elsewhere on both sides."""
    left = []
    for ev in emission:
        left.append(priors)
        priors = norm(priors * ev) @ STEP
    right = np.ones(16)
    for j in reversed(range(len(emission))):
        left[j] = norm(left[j] * right)
        right = STEP @ norm(right * emission[j])
    return np.stack(left)


def predict(prior, donors, p, block):
    """Return P(query draw = 1). No argument contains the withheld query observations."""
    hidden = np.column_stack([np.full(len(p), 2), donors])
    state = leave_block_out(alternatives(prior), block_likelihood(hidden, p, block))
    denom = likelihood(hidden, p)
    hidden[:, 0] = 1
    numer = likelihood(hidden, p)
    weights = state[block]
    joint = np.einsum('ijk,ik->ij', weights, numer) / np.einsum('ijk,ik->ij', weights, denom)

    # A single observed contributor alone has no information about its copy label.
    # For two single draws, the probability of using the same allele is shared copies / 4.
    values = prior @ ((2 - BITS.sum(axis=1))[STATES] / 4)
    share = np.array([0.25 + (values - 0.25) * math.exp(-4*j/100) for j in range(WIDTH)])
    q = (ERROR + (1 - 2 * ERROR) * p)[:, None]
    slope = share[block] * (1 - 2 * ERROR)**2 * (p * (1 - p))[:, None] / (q * (1 - q))
    individual = q + np.where(donors == 2, 0, slope * (donors - q))
    return np.column_stack([joint, individual[:, values.argmax()], individual.mean(axis=1)])


def flank_messages(templates, calls, p, block):
    """Log likelihood ratios indexed by child and block. Missing calls have ratio one."""
    q = ERROR + (1 - 2 * ERROR) * (templates + p) / 2
    ll = np.where(calls[:, None] == 1, np.log(q), np.log1p(-q))
    ratio = np.where(calls == 2, 0, ll[:, 0] - ll[:, 1])
    out = np.zeros((len(calls), 44))
    np.add.at(out.T, block, ratio.T)
    return np.clip(0.25 * out, -6, 6)


def local_copy(messages):
    """Probability of local copy zero at the inner edge, traversing outer edge first."""
    x = np.full(len(messages), 0.5)
    for ev in messages.T:
        x = switch(1) + (1 - 2 * switch(1)) * x
        weighted = x * np.exp(ev)
        x = weighted / (weighted + 1 - x)
    return x


def to_right(left):
    q = switch(GAP + 1)
    return q + (1 - 2*q) * left


def pair_probability(left, right):
    """Compare A-X-C with A-X-D. Each row must describe a distinct transmission."""
    x = to_right(left)
    odds = (2*x - 1) * (2*right - 1)
    llr = np.log1p(odds) - np.log1p(-odds)
    return 1 / (1 + np.exp(-llr.sum()))
