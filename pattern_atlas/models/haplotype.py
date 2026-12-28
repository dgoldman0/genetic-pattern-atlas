"""Compatibility names for the numerical models supplied by the Discovery toolkit."""
from ..adapters.discovery import haplotype as _model

ERROR = _model.ERROR
DRIFT = _model.DRIFT
TEMPER = _model.TEMPER
MARKER_CAP = _model.MARKER_CAP
BLOCK_CLIP = _model.BLOCK_CLIP
EM_PRIOR = _model.EM_PRIOR
HMM_STAY = _model.HMM_STAY
HMM_CAND_PRIOR = _model.HMM_CAND_PRIOR
N_EM = _model.N_EM
N_QUAD = _model.N_QUAD
COPY_PENALTY = _model.COPY_PENALTY
MAX_COPIES = _model.MAX_COPIES
HaplotypeCopyModel = _model.HaplotypeCopyModel
MultiCopyCluster = _model.MultiCopyCluster
beta_quadrature = _model.beta_quadrature
block_reduce = _model.block_reduce
hmm_smooth_2state = _model.hmm_smooth_2state
pair_llr_matrix = _model.pair_llr_matrix
fit_single_copy_em = _model.fit_single_copy_em
fit_multicopy_cluster = _model.fit_multicopy_cluster
score_multicopy_cluster = _model.score_multicopy_cluster


def loo_multicopy_alleles(cluster, c_dos, t_dos, block, n_blocks, mu, var, is_rare, p_sld_copies=None):
    """Use the atlas interior short-LD profiles as the alternate predictor."""
    scores = _model.loo_multicopy_alleles(
        cluster, c_dos, t_dos, block, n_blocks, mu, var, is_rare, alternate_profiles=p_sld_copies
    )
    scores["sld_loo"] = scores.pop("alternate_loo")
    return scores
