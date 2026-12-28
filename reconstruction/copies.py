"""Infer two parental homologs from three people, then orient a held-out transmission."""
from dataclasses import dataclass
from itertools import product

import numpy as np

ERROR = .02
SIGNAL = 1 - 2*ERROR
DECAY = np.exp(-.02)
HIDDEN = range(8, 16)
# Each row gives the two founder labels for the parent, first and second contributor.
# Labels 0 and 1 always denote the two parental copies within this configuration.
LABELS = {
    "none":      (0, 1, 2, 3, 4, 5),
    "pa":        (0, 1, 0, 3, 4, 5),
    "pb":        (0, 1, 2, 3, 0, 5),
    "ab":        (0, 1, 2, 3, 2, 5),
    "star":      (0, 1, 0, 3, 0, 5),
    "opposite":  (0, 1, 0, 3, 1, 5),
    "a_center":  (0, 1, 0, 3, 3, 5),
    "b_center":  (0, 1, 2, 3, 0, 3),
    "triangle":  (0, 1, 0, 3, 1, 3),
    "both_pa":   (0, 1, 0, 1, 4, 5),
    "both_pb":   (0, 1, 2, 3, 0, 1),
    "both_ab":   (0, 1, 2, 3, 2, 3),
    "both_pa_b": (0, 1, 0, 1, 0, 5),
    "both_pb_a": (0, 1, 0, 3, 0, 1),
    "both_ab_p": (0, 1, 0, 3, 0, 3),
    "both_all":  (0, 1, 0, 1, 0, 1),
}
STATES = tuple(LABELS)
PRIOR = np.array([.9/9]*9 + [.1/7]*7)
ONE = [STATES.index(name) for name in ("none", "pa", "both_pa")]
PAIR_PRIOR = np.bincount([len({0, 1}.intersection(x[2:4])) for x in LABELS.values()],
                         weights=PRIOR)
METHODS = ("joint", "single", "pool", "population", "direct", "no_flanks")


def coefficients():
    """Sum likelihood and two parental first moments by number of founder alleles.

    All six independent draws are integrated, including unused founder labels.
    Their marginal probability is one. This gives a common degree-six polynomial
    for every configuration and every pattern of calls and missing data.
    """
    founders = np.array(list(product([0, 1], repeat=6)))
    counts = np.eye(7)[founders.sum(axis=1)]
    moments = np.column_stack((np.ones(64), founders[:, :2]))
    result = np.empty((64, 7, len(STATES), 3))
    codes = np.array(list(product(range(4), repeat=3)))
    for k, labels in enumerate(LABELS.values()):
        p = ERROR + SIGNAL * founders[:, labels].reshape(64, 3, 2).mean(axis=2)
        # Likelihood for dosages 0, 1, 2 and missing (3), one draw per person.
        prob = np.stack((1-p, np.full_like(p, .5), p, np.ones_like(p)))
        likelihood = np.prod([prob[codes[:, i], :, i] for i in range(3)], axis=0)
        for j in range(3):
            result[:, :, k, j] = (likelihood * moments[:, j]) @ counts
    return result


COEF = coefficients()


def latent(f):
    return (f - ERROR)/SIGNAL


def child_draw(tx, f):
    """The observation may instead come from the other parent."""
    return .5 * (ERROR + SIGNAL*tx + f)


def sites(donors, q, single=False):
    code = 16*donors[0] + 4*donors[1] + donors[2]
    kernel = COEF[:, :, ONE, :] if single else COEF
    power = np.arange(7)
    prior = q[:, None]**power * (1-q[:, None])**(6-power)
    sums = np.einsum("ij,ijks->iks", prior, kernel[code])
    return sums[:, :, 0], sums[:, :, 1:] / sums[:, :, :1]


def block_sums(log_ratio, block):
    values = np.zeros((24, log_ratio.shape[1]))
    np.add.at(values, block, log_ratio)
    return np.clip(.25*values, -6, 6)


@dataclass(frozen=True)
class Path:
    probability: np.ndarray
    left: np.ndarray
    right: np.ndarray


def smooth(log_emission, prior):
    """Marginal state probabilities and conditional chances of staying on either side."""
    trans = .96*np.eye(len(prior)) + .04*prior
    diagonal = np.diag(trans)
    likelihood = np.exp(log_emission)
    forward = np.empty_like(likelihood)
    backward = np.empty_like(likelihood)
    left = np.zeros_like(likelihood)
    right = np.zeros_like(likelihood)
    before = prior
    for t in range(len(likelihood)):
        if t:
            before = forward[t-1] @ trans
            left[t] = forward[t-1]*diagonal / before
        raw = before*likelihood[t]
        forward[t] = raw / raw.sum()
    backward[-1] = 1
    for t in range(len(likelihood)-2, -1, -1):
        after = likelihood[t+1]*backward[t+1]
        raw = trans @ after
        right[t] = diagonal*after / raw
        backward[t] = raw / raw.sum()
    marginal = forward*backward
    return Path(marginal / marginal.sum(axis=1, keepdims=True), left, right)


@dataclass(frozen=True)
class Fit:
    path: Path
    alleles: np.ndarray


def reconstruct(donors, block, f, single=False):
    """No child data are accepted here."""
    likelihood, alleles = sites(donors, latent(f), single)
    log_ratio = np.log(likelihood / likelihood[:, :1])
    return Fit(smooth(block_sums(log_ratio, block), PAIR_PRIOR if single else PRIOR), alleles)


def flank_messages(evidence, edge, step):
    """Posterior at the flank's inner edge for each possible outer run endpoint."""
    offsets = np.arange(8)
    p = np.full((9, evidence.shape[1]), .5)
    for k in reversed(offsets):
        # Rows k..7 contain this block. Row 8 means no flank was reached.
        previous = .5 + DECAY*(p[k:8]-.5)
        odds = previous*np.exp(evidence[edge + k*step])
        p[k:8] = odds/(odds + 1 - previous)
    return p


def run_weights(stay, t, edge, step):
    """Distribution of the run's endpoint in the flank given the state at t."""
    mass = np.empty((9, stay.shape[1]))
    reach = stay[t:edge:step].prod(axis=0)
    mass[8] = 1-reach
    for k in range(8):
        more = reach * stay[edge + k*step]
        mass[k] = reach - more
        reach = more
    return mass


def orient(path, evidence):
    """Average within-run transmission posteriors without updating contributor fits."""
    left = flank_messages(evidence, 7, -1)
    right = flank_messages(evidence, 16, 1)
    result = []
    for t in HIDDEN:
        a = .5 + DECAY**(t-7)*(left[:, None]-.5)
        b = .5 + DECAY**(16-t)*(right[None, :]-.5)
        prob = a*b / (a*b + (1-a)*(1-b))
        lmass = run_weights(path.left, t, 7, -1)
        rmass = run_weights(path.right, t, 16, 1)
        result.append((prob * lmass[:, None] * rmass[None, :]).sum(axis=(0, 1)))
    return np.asarray(result)


def transmitted(fit, flank, block, f, take):
    """The child must have no visible calls inside the central interval."""
    visible = flank != 3
    if np.any(visible & (block >= 8) & (block < 16)):
        raise ValueError("Child visible inside the hidden interval")
    p = child_draw(fit.alleles[visible], f[visible, None, None])
    observed = flank[visible, None, None]/2.
    likelihood = p*observed + (1-p)*(1-observed)
    log_ratio = np.log(likelihood[:, :, 0]/likelihood[:, :, 1])
    evidence = block_sums(log_ratio, block[visible])
    inherited = orient(fit.path, evidence)[block[take]-8]
    weight = fit.path.probability[block[take]]
    a, b = fit.alleles[take].transpose(2, 0, 1)
    return (weight*(a*inherited + b*(1-inherited))).sum(axis=1), (weight*(a+b)/2).sum(axis=1)


def predict(donors, flank, block, f, best, take):
    """Return transmitted-allele probabilities. Score the recorded draw separately."""
    joint = reconstruct(donors, block, f)
    pairs = []
    for contributor in donors[1:]:
        pair = np.stack((donors[0], contributor, np.full_like(contributor, 3)))
        pairs.append(reconstruct(pair, block, f, single=True))
    tx, no_flanks = transmitted(joint, flank, block, f, take)
    singles = [transmitted(fit, flank, block, f, take)[0] for fit in pairs]
    calls = donors[1:, take]
    seen = calls != 3
    pool = np.average(singles, axis=0, weights=seen.astype(float))
    x = np.average(calls/2., axis=0, weights=seen.astype(float))
    freq = f[take]
    q = latent(freq)
    # Under one shared copy a sampled contributor allele and a transmission
    # draw the same founder with probability 1/4.
    direct = q + .25*SIGNAL*q*(1-q)*(x-freq)/(freq*(1-freq))
    return np.stack((tx, singles[best], pool, q, direct, no_flanks)), joint.path.probability
