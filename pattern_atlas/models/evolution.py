"""Multi-chromosome pattern evolution models across Composition, Structure, and Genealogy.

Implements the pre-registered soft-posterior composite mixture, structural metrics
(Tier S1 modular topology and Tier S2 conditional interactions), cis-flank continuity,
and blinded evolutionary-history classification (`EvolutionTracker`) specified in
`audits/EVOLUTION_BENCHMARK_DESIGN.md`.

All inputs are local two-copy posteriors or chromosome-pair likelihood ratios from
`pattern_atlas.models.recognition`. Missing observations marginalize cleanly without
hard marker-count or carrier-probability binarization.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from hashlib import sha256
from itertools import combinations, permutations
import math
from typing import Any

import numpy as np
from scipy.optimize import minimize

from .recognition import TwoCopyModel, two_copy_posterior

_EPS = 1e-8
_LOG_EPS = 1e-300


@dataclass(frozen=True)
class LocusObservation:
    """Per-epoch local recognition sufficient statistics at one genomic locus.

    `ratio_mat` has shape `(N, S, S)` where
    `ratio_mat[i, c1, c2] = P(x_{i,l} | c1, c2) / P_global(x_{i,l})`.
    Unobserved individuals have `ratio_mat[i] = 1.0` everywhere, yielding exact
    likelihood factor `1.0` for any chromosome distribution `(q1, q2)`.

    For binary-only layers (e.g., `local_combination` chain posteriors `p_carry`
    under global prior `pi_carry`), `ratio_mat` is built with `S = 2` directly
    from `p_carry` and `pi_carry` via `locus_obs_from_binary_posterior`.
    """

    locus_id: str
    chrom: int
    tier: str                      # "short_ld" | "local_combination" | "rare_pair"
    n_states: int                  # S >= 2; state 0 is background
    global_pi: np.ndarray          # (S,) global chromosome prior summing to 1
    ratio_mat: np.ndarray          # (N, S, S) symmetric non-negative likelihood ratios
    observed_mask: np.ndarray      # (N,) bool: at least 1 observed marker
    call_frac: np.ndarray          # (N,) float64 fraction of locus markers observed
    binary_like: bool = False      # True when ratio_mat encodes carrier-level S=2 Bayes factor
    flank_post: np.ndarray | None = None  # optional (N, F) soft cis-flank template posteriors
    flank_cm: float = 1.0          # genetic distance (cM) from focal locus to flank


@dataclass(frozen=True)
class TierS2Observation:
    """Per-epoch soft-posterior sufficient statistics for a 4-cell conditional interaction.

    `cell_post` has shape `(N, 4)` in order `(AXC, AXD, BXC, BXD)` (exact carrier
    posteriors for the four local flank-core-flank combinations; `NaN` when unobserved),
    and `partner_post` has shape `(N,)` for the distant-chromosome partner `Y`.
    """

    pair_id: str
    focal_chrom: int
    partner_chrom: int
    cell_post: np.ndarray          # (N, 4) float64 in [0, 1] or NaN
    partner_post: np.ndarray       # (N,) float64 in [0, 1] or NaN


@dataclass(frozen=True)
class EpochData:
    """Discovery and replication observations for one chronological epoch."""

    epoch: int
    loci_disc: tuple[LocusObservation, ...]
    loci_rep: tuple[LocusObservation, ...]
    cov_disc: np.ndarray           # (N_disc, P) standardized LOCO PCs + assay indicators
    cov_rep: np.ndarray            # (N_rep, P)
    s2_disc: tuple[TierS2Observation, ...] = ()
    s2_rep: tuple[TierS2Observation, ...] = ()


@dataclass(frozen=True)
class BaselineFit:
    """Per-locus chromosome-state baseline model (intercept-only or PC-adjusted)."""

    weights: np.ndarray            # (P + 1, S - 1) softmax weights (col 0 = intercept)
    mean_beta: np.ndarray          # (S,) mean baseline chromosome distribution on discovery


@dataclass(frozen=True)
class CompositeFit:
    """Fitted K-component multi-chromosome composite latent mixture."""

    k_components: int
    rho: np.ndarray                # (K,) component prevalences (sum < 1; remainder is bg)
    alpha: tuple[np.ndarray, ...]  # length C_loci; each shape (K, S_l) chromosome state dist
    w_state: tuple[np.ndarray, ...]  # length C_loci; each shape (K, S_l - 1) excess loading
    w_locus: np.ndarray            # (K, C_loci) total locus excess loading
    ll_disc: float
    ll_rep: float
    post_disc: np.ndarray          # (N_disc, K + 1) col 0 = background, cols 1..K = modules
    post_rep: np.ndarray           # (N_rep, K + 1)


@dataclass(frozen=True)
class ModuleRecord:
    """One replicated composite pattern manifestation in a single epoch."""

    epoch: int
    comp_idx: int
    rho_rep: float
    w_state: tuple[np.ndarray, ...]  # length C_loci; each (S_l - 1,)
    w_locus: np.ndarray              # (C_loci,)
    active_loci: tuple[int, ...]
    coupling_mat: np.ndarray         # (A, A) excess cross-chrom coupling among active_loci
    post_rep: np.ndarray             # (N_rep,) module carrier posterior


@dataclass(frozen=True)
class S2EpochSummary:
    """Per-epoch Tier S2 interaction statistics on discovery and replication."""

    pair_id: str
    focal_chrom: int
    partner_chrom: int
    contrast_disc: float
    contrast_rep: float
    se_rep: float
    z_rep: float
    n_min_disc: float
    n_min_rep: float
    rates_rep: tuple[float, float, float, float]
    best_partition_disc: int
    best_partition_rep: int
    partition_score_rep: float
    underpowered: bool


@dataclass(frozen=True)
class EpochSummary:
    """Per-epoch discovery-fit, replication-scored structural summary."""

    epoch: int
    n_disc: int
    n_rep: int
    total_dll_raw_k1: float
    total_dll_adj_k1: float
    total_dll_adj_k2_vs_k1: float
    mean_dll_raw_k1: float
    mean_dll_adj_k1: float
    k_selected: int
    modules: tuple[ModuleRecord, ...]
    k2_overlap_locus: float
    k2_overlap_state: float
    k2_exclusivity_rep: float      # negative => mutually exclusive daughter branches
    mean_beta_rep: tuple[np.ndarray, ...]
    eff_carriers_rep: tuple[np.ndarray, ...]  # length C_loci; (S_l - 1,) expected carriers
    s2_summaries: tuple[S2EpochSummary, ...] = ()
    k1_module: ModuleRecord | None = None
    k2_modules: tuple[ModuleRecord, ...] = ()
    resid_disc: np.ndarray | None = None       # (N_disc, U) PC-adjusted excess residuals
    resid_rep: np.ndarray | None = None        # (N_rep, U) PC-adjusted excess residuals
    obs_state_disc: np.ndarray | None = None   # (N_disc, U) bool locus observed mask per state
    obs_state_rep: np.ndarray | None = None    # (N_rep, U) bool locus observed mask per state
    state_chroms: np.ndarray | None = None     # (U,) int64 chromosome per state
    std_resid_disc: np.ndarray | None = None   # (N_disc, U) standardized residuals (0 where unobs)
    std_resid_rep: np.ndarray | None = None    # (N_rep, U) standardized residuals (0 where unobs)
    pair_zeta_disc: np.ndarray | None = None   # (U, U) exact-mask pairwise Fisher-z effect size
    pair_w_disc: np.ndarray | None = None      # (U, U) exact-mask inverse-variance weights (n_v-3)
    pair_z_disc: np.ndarray | None = None      # (U, U) exact-mask pairwise z-scores
    pair_zeta_rep: np.ndarray | None = None    # (U, U) exact-mask pairwise Fisher-z effect size
    pair_w_rep: np.ndarray | None = None       # (U, U) exact-mask inverse-variance weights (n_v-3)
    pair_z_rep: np.ndarray | None = None       # (U, U) exact-mask pairwise z-scores


@dataclass(frozen=True)
class CorrStats:
    """Exact-mask Fisher-z correlation sufficient statistics (`None` when underpowered)."""

    zeta: float     # atanh(r), sample-size-invariant correlation effect size
    w: float        # inverse variance = n_eff - 3 (> 0)
    z: float        # zeta * sqrt(w)
    n_eff: float    # observed joint count n_v or Kish effective carrier count
    min_block_carriers: float = 0.0  # min Kish effective positive-carrier count across the two signals


@dataclass(frozen=True)
class CrossEpochCache:
    """Threshold-independent cross-epoch Fusion/Branching nominations and refutation probes."""

    fusion: dict[str, Any] | None = None
    branching: dict[str, Any] | None = None
    fusion_refute: dict[str, Any] | None = None
    branching_refute: dict[str, Any] | None = None


def rethreshold_epoch_summary(s: EpochSummary, thresholds: TrackerThresholds) -> EpochSummary:
    """Re-select K in {0, 1, 2} on an already-fitted EpochSummary without re-running EM."""
    if s.total_dll_adj_k1 < thresholds.theta_adj:
        k_sel = 0
        mods: tuple[ModuleRecord, ...] = ()
    elif s.k2_modules and s.total_dll_adj_k2_vs_k1 >= thresholds.theta_k2:
        k_sel = 2
        mods = s.k2_modules
    elif s.k1_module is not None:
        k_sel = 1
        mods = (s.k1_module,)
    else:
        k_sel = s.k_selected
        mods = s.modules
    return EpochSummary(
        epoch=s.epoch,
        n_disc=s.n_disc,
        n_rep=s.n_rep,
        total_dll_raw_k1=s.total_dll_raw_k1,
        total_dll_adj_k1=s.total_dll_adj_k1,
        total_dll_adj_k2_vs_k1=s.total_dll_adj_k2_vs_k1,
        mean_dll_raw_k1=s.mean_dll_raw_k1,
        mean_dll_adj_k1=s.mean_dll_adj_k1,
        k_selected=k_sel,
        modules=mods,
        k2_overlap_locus=s.k2_overlap_locus,
        k2_overlap_state=s.k2_overlap_state,
        k2_exclusivity_rep=s.k2_exclusivity_rep,
        mean_beta_rep=s.mean_beta_rep,
        eff_carriers_rep=s.eff_carriers_rep,
        s2_summaries=s.s2_summaries,
        k1_module=s.k1_module,
        k2_modules=s.k2_modules,
        resid_disc=s.resid_disc,
        resid_rep=s.resid_rep,
        obs_state_disc=s.obs_state_disc,
        obs_state_rep=s.obs_state_rep,
        state_chroms=s.state_chroms,
        std_resid_disc=s.std_resid_disc,
        std_resid_rep=s.std_resid_rep,
        pair_zeta_disc=s.pair_zeta_disc,
        pair_w_disc=s.pair_w_disc,
        pair_z_disc=s.pair_z_disc,
        pair_zeta_rep=s.pair_zeta_rep,
        pair_w_rep=s.pair_w_rep,
        pair_z_rep=s.pair_z_rep,
    )


@dataclass(frozen=True)
class TrackerThresholds:
    """Calibrated decision and abstention thresholds for `EvolutionTracker`."""

    theta_adj: float = 12.0          # min held-out total LL gain (K=1 vs K=0) to call module
    theta_raw: float = 12.0          # min held-out raw LL gain to distinguish N1 from low power
    theta_k2: float = 8.0            # min held-out total LL gain (K=2 vs K=1) to call 2 modules
    theta_active_w: float = 0.08     # min excess loading to mark a locus active in a module
    theta_step_j: float = 0.25       # min adjacent-epoch Jaccard for continuous transition
    theta_disjoint_j: float = 0.12   # max locus Jaccard for disjoint modules / convergence
    theta_iso: float = 0.55          # min unlabeled structural isomorphism for convergence
    theta_excl: float = -0.20        # max carrier-weighted cross-branch correlation for branching exclusivity
    theta_fuse_jump: float = 0.05    # min cross-module coupling jump for fusion
    theta_decouple: float = 4.0      # max intermediate total LL gain for observed decoupling
    theta_mid_pres: float = 0.35     # min intermediate constituent retention ratio for H4
    theta_eff_mid: float = 8.0       # min intermediate expected carrier count for H4 power
    theta_flank_cont: float = 2.0    # cis-flank LLR favoring smooth decay continuity (N2b->H1)
    theta_flank_orth: float = -2.0   # cis-flank LLR favoring orthogonal independent origin (H5b)
    theta_s2_z: float = 2.6          # min |z| on replication for Tier S2 interaction
    theta_s2_flip_z: float = 3.0     # min |z_diff| for Tier S2 sign inversion (H2b)
    theta_perm_p: float = 0.15       # max epoch-order permutation p-value for H1b chain
    delta_abstain: float = 0.15      # ambiguity margin on top-two history scores
    # Direct within-epoch-aggregated cross-epoch Fusion (H3) and Branching (H2a) thresholds
    theta_pair_within: float = 2.0   # min early within-block replication z for both H3 parents
    theta_pair_early_max: float = 1.2  # max early between-block replication z (uncoupled before fusion)
    theta_pair_late_min: float = 3.0   # min late between-block replication z after fusion
    theta_pair_jump: float = 2.5     # min Fisher-z effect-size change Z_delta_zeta for H3 fusion
    theta_br_anc: float = 2.0        # min early ancestral coupling replication z for H2a
    theta_br_attach: float = 2.2     # min late attachment z of both branches to shared core
    theta_br_excl: float = 2.0       # min negative carrier-weighted exclusivity |z| between branches
    theta_br_jump: float = 1.8       # min Fisher-z effect-size shift |Z_delta_zeta| for new H2a branching
    min_pair_w: float = 80.0         # min pooled joint effective weight sum(n_v - 3) per period
    min_excl_w: float = 20.0         # min pooled carrier-weighted Kish weight sum(n_eff - 3)
    min_cut_carriers: float = 8.0    # min pooled Kish effective positive carriers per block for cut power


@dataclass(frozen=True)
class HistoryEvidence:
    """Non-discarded observable support, contradiction, and power status for one history."""

    history: str                     # H1 | H2 | H3 | H4 | H5 | N1
    support: float                   # normalized positive evidence (>= 1.0 clears criterion)
    contradiction: float             # direct refuting evidence (>= 1.0 refutes history)
    observability: str               # "powered" | "partial" | "insufficient"
    reasons: tuple[str, ...] = ()


@dataclass(frozen=True)
class EpochExistenceRecord:
    """Per-epoch held-out manifestation record for a multi-chromosome constellation."""

    epoch: int
    dll_raw: float
    dll_adj: float
    k_selected: int
    active_loci: int
    eff_carriers: float
    state: str                       # "strong" | "weak" | "absent" | "unpowered"


@dataclass(frozen=True)
class PatternExistenceEvidence:
    """Axis 1: Independent confidence in whether a multi-chromosome pattern exists."""

    baseline_mode: str               # "pc_adjusted" | "ancestry_inclusive"
    call: str                        # "PRESENT" | "NULL_ANCESTRY" | "UNRESOLVED"
    epistemic_state: str             # "STRONG_EVIDENCE" | "WEAK_EVIDENCE" | "INSUFFICIENT_EVIDENCE"
    confidence: float                # calibrated P(call) in [0, 1]
    p_present: float                 # calibrated P(pattern exists above active baseline)
    temporal_span: str               # "none" | "single_epoch" | "multi_epoch" | "all_epochs"
    active_epochs: tuple[int, ...]
    strong_epochs: tuple[int, ...]
    max_dll_active: float
    min_active_dll: float
    sum_pos_dll_active: float
    max_dll_raw: float
    max_active_breadth: int
    out_of_envelope_high_snr: bool
    per_epoch: tuple[EpochExistenceRecord, ...]
    reasons: tuple[str, ...] = ()
    narrative: str = ""


@dataclass(frozen=True)
class EvolutionHistoryEvidence:
    """Axis 2: Independent confidence in evolutionary history given pattern manifestation."""

    call: str                        # "H1" | "H2" | "H3" | "H4" | "H5" | "UNRESOLVED"
    subtype: str
    epistemic_state: str             # "STRONG_EVIDENCE" | "WEAK_EVIDENCE" | "CONFLICTING_EVIDENCE" | "INSUFFICIENT_EVIDENCE"
    evaluable: bool                  # False when no active pattern, null-explained, single-epoch, or phase-gated
    unresolved_reason: str | None
    confidence: float | None         # calibrated P(call) when evaluable and called in H1..H5
    calibrated_posteriors: dict[str, float]  # over {H1, H2, H3, H4, H5, N2_gap} when evaluable, else {}
    plausible_histories: tuple[str, ...]
    principal_competitor: str | None
    histories: dict[str, HistoryEvidence]
    competitor_refutation: dict[str, Any]
    missing_discriminators: tuple[str, ...]
    calibration_source: str          # "continuous_calibrator" | "phase1_table_fallback"
    out_of_envelope_high_snr: bool
    narrative: str = ""


@dataclass(frozen=True)
class EvolutionEvidence:
    """Decoupled two-axis evidential ledger: Pattern Existence (Axis 1) and History (Axis 2)."""

    existence: PatternExistenceEvidence
    history: EvolutionHistoryEvidence
    observation_envelope: dict[str, Any]
    existence_features: dict[str, float]
    history_features: dict[str, float]
    narrative: str


@dataclass(frozen=True)
class EvidenceCalibrator:
    """Out-of-sample calibrated continuous probability models for Existence and History."""

    existence_feature_names: tuple[str, ...]
    existence_intercept: float
    existence_weights: tuple[float, ...]
    existence_temp: float
    history_classes: tuple[str, ...]
    history_feature_names: tuple[str, ...]
    history_feature_means: tuple[float, ...]
    history_feature_stds: tuple[float, ...]
    history_intercept: tuple[float, ...]
    history_weights: tuple[tuple[float, ...], ...]
    history_temp: float
    provenance: dict[str, Any] = field(default_factory=dict)

    def predict_existence(self, feats: dict[str, float]) -> float:
        """Calibrated probability that a multi-chromosome pattern exists above the active baseline."""
        x = np.array([float(feats[k]) for k in self.existence_feature_names], dtype=np.float64)
        w = np.asarray(self.existence_weights, dtype=np.float64)
        logit = (float(self.existence_intercept) + float(x @ w)) / max(float(self.existence_temp), 1e-6)
        logit = float(np.clip(logit, -30.0, 30.0))
        return float(1.0 / (1.0 + math.exp(-logit)))

    def predict_history(self, feats: dict[str, float]) -> dict[str, float]:
        """Calibrated posterior distribution over evolutionary histories `{H1..H5, N2_gap}`."""
        x = np.array([float(feats[k]) for k in self.history_feature_names], dtype=np.float64)
        mu = np.asarray(self.history_feature_means, dtype=np.float64)
        sd = np.asarray(self.history_feature_stds, dtype=np.float64)
        xs = (x - mu) / np.maximum(sd, 1e-3)
        w = np.asarray(self.history_weights, dtype=np.float64)   # (K, D)
        b = np.asarray(self.history_intercept, dtype=np.float64)  # (K,)
        logits = (w @ xs + b) / max(float(self.history_temp), 1e-6)
        logits = logits - float(np.max(logits))
        ex = np.exp(np.clip(logits, -40.0, 0.0))
        probs = ex / max(float(ex.sum()), _LOG_EPS)
        return {c: round(float(p), 4) for c, p in zip(self.history_classes, probs, strict=True)}

    def to_dict(self) -> dict[str, Any]:
        return {
            "existence_feature_names": list(self.existence_feature_names),
            "existence_intercept": round(float(self.existence_intercept), 6),
            "existence_weights": [round(float(v), 6) for v in self.existence_weights],
            "existence_temp": round(float(self.existence_temp), 6),
            "history_classes": list(self.history_classes),
            "history_feature_names": list(self.history_feature_names),
            "history_feature_means": [round(float(v), 6) for v in self.history_feature_means],
            "history_feature_stds": [round(float(v), 6) for v in self.history_feature_stds],
            "history_intercept": [round(float(v), 6) for v in self.history_intercept],
            "history_weights": [[round(float(v), 6) for v in row] for row in self.history_weights],
            "history_temp": round(float(self.history_temp), 6),
            "provenance": self.provenance,
        }

    @classmethod
    def from_dict(cls, d: dict[str, Any]) -> EvidenceCalibrator:
        return cls(
            existence_feature_names=tuple(d["existence_feature_names"]),
            existence_intercept=float(d["existence_intercept"]),
            existence_weights=tuple(float(v) for v in d["existence_weights"]),
            existence_temp=float(d["existence_temp"]),
            history_classes=tuple(d["history_classes"]),
            history_feature_names=tuple(d["history_feature_names"]),
            history_feature_means=tuple(float(v) for v in d["history_feature_means"]),
            history_feature_stds=tuple(float(v) for v in d["history_feature_stds"]),
            history_intercept=tuple(float(v) for v in d["history_intercept"]),
            history_weights=tuple(tuple(float(v) for v in row) for row in d["history_weights"]),
            history_temp=float(d["history_temp"]),
            provenance=dict(d.get("provenance", {})),
        )


@dataclass(frozen=True)
class EvolutionCall:
    """Blinded evolutionary-history classification and diagnostic breakdown."""

    label: str                       # H1 | H2 | H3 | H4 | H5 | N1 | ABSTAIN
    subtype: str                     # H1a | H1b_loc | H1b_all | H1_flank | H2a | H2b | H3 | H4 | H5a | H5b | NULL_ANCESTRY | ABSTAIN_GAP | ABSTAIN_LOW_POWER | ABSTAIN_AMBIGUOUS
    scores: dict[str, float]
    epoch_k: tuple[int, ...]
    epoch_dll_raw: tuple[float, ...]
    epoch_dll_adj: tuple[float, ...]
    step_j_state: tuple[float, ...]
    step_j_locus: tuple[float, ...]
    endpoint_j_state: float
    endpoint_j_locus: float
    endpoint_iso: float
    perm_p_chain: float | None
    flank_llr: float | None
    mid_presence_ratio: float | None
    mid_eff_carriers: float | None
    diagnostics: dict[str, Any] = field(default_factory=dict)
    evidence: EvolutionEvidence | None = None


def _seed_int(token: str) -> int:
    return int.from_bytes(sha256(token.encode("utf-8")).digest()[:8], "little")


def locus_obs_from_two_copy(
    obs: np.ndarray,
    model: TwoCopyModel,
    *,
    locus_id: str,
    chrom: int,
    tier: str,
    mode: str = "pseudohaploid",
    flank_post: np.ndarray | None = None,
    flank_cm: float = 1.0,
) -> LocusObservation:
    """Build exact `LocusObservation` sufficient statistics from raw marker calls."""
    gamma, _ = two_copy_posterior(obs, model, model, mode=mode)
    pi = np.clip(np.asarray(model.pi, dtype=np.float64), _EPS, 1.0)
    pi = pi / pi.sum()
    prior_pair = np.outer(pi, pi)
    ratio = gamma / np.maximum(prior_pair[None, :, :], _LOG_EPS)

    if mode == "pseudohaploid":
        valid = obs >= 0
    else:
        valid = (obs >= 0) & (obs <= 2)
    observed = valid.any(axis=1)
    call_frac = valid.mean(axis=1).astype(np.float64) if obs.shape[1] > 0 else np.zeros(obs.shape[0])
    # Exact 1.0 matrix for unobserved rows (zero numerical drift)
    if (~observed).any():
        ratio[~observed] = 1.0
    # Enforce exact symmetry
    ratio = 0.5 * (ratio + np.swapaxes(ratio, 1, 2))
    return LocusObservation(
        locus_id=locus_id,
        chrom=int(chrom),
        tier=str(tier),
        n_states=int(model.n_states),
        global_pi=pi,
        ratio_mat=ratio.astype(np.float64, copy=False),
        observed_mask=observed,
        call_frac=call_frac,
        binary_like=False,
        flank_post=None if flank_post is None else np.asarray(flank_post, dtype=np.float64),
        flank_cm=float(flank_cm),
    )


def locus_obs_from_binary_posterior(
    p_carry: np.ndarray,
    pi_carry: float,
    *,
    locus_id: str,
    chrom: int,
    tier: str,
    call_frac: np.ndarray | None = None,
    flank_post: np.ndarray | None = None,
    flank_cm: float = 1.0,
) -> LocusObservation:
    """Wrap scalar carrier posteriors `P(Z >= 1 | x)` (`NaN` = missing) as `S = 2` locus obs.

    Constructs `ratio_mat` so that for any probability `gamma = P(Z >= 1 | Y)`:
      `[1 - gamma, gamma] @ ratio_mat[i] @ [1, 0]` (or symmetric carrier update)
    reproduces `(p / pi) * gamma + ((1 - p) / (1 - pi)) * (1 - gamma)`.
    Using `binary_like = True`, the composite likelihood uses `r0 = (1-p)/(1-pi)` and
    `r1 = p/pi` directly on copy 1 with dummy copy 2 weight `[1, 0]`.
    """
    p = np.asarray(p_carry, dtype=np.float64)
    n = len(p)
    pi1 = float(np.clip(pi_carry, 1e-5, 1.0 - 1e-5))
    pi0 = 1.0 - pi1
    obs_mask = np.isfinite(p)
    p_clean = np.where(obs_mask, np.clip(p, 0.0, 1.0), pi1)
    r0 = (1.0 - p_clean) / pi0
    r1 = p_clean / pi1
    ratio = np.ones((n, 2, 2), dtype=np.float64)
    ratio[:, 0, 0] = r0
    ratio[:, 1, 0] = r1
    ratio[:, 0, 1] = r1
    ratio[:, 1, 1] = r1
    if (~obs_mask).any():
        ratio[~obs_mask] = 1.0
    if call_frac is None:
        cf = obs_mask.astype(np.float64)
    else:
        cf = np.asarray(call_frac, dtype=np.float64)
    return LocusObservation(
        locus_id=locus_id,
        chrom=int(chrom),
        tier=str(tier),
        n_states=2,
        global_pi=np.array([pi0, pi1], dtype=np.float64),
        ratio_mat=ratio,
        observed_mask=obs_mask,
        call_frac=cf,
        binary_like=True,
        flank_post=None if flank_post is None else np.asarray(flank_post, dtype=np.float64),
        flank_cm=float(flank_cm),
    )


def _binarize_locus_obs(loc: LocusObservation, thresh: float = 0.8) -> LocusObservation:
    """Hard-threshold ablation (`HardBinary`): converts soft posteriors to {0, 1} calls."""
    n = loc.ratio_mat.shape[0]
    s = loc.n_states
    pi = loc.global_pi
    if loc.binary_like:
        # Recover p_carry from r1 = p / pi1
        p1 = np.clip(loc.ratio_mat[:, 1, 0] * pi[1], 0.0, 1.0)
        hard = np.where(loc.observed_mask, (p1 >= thresh).astype(np.float64), np.nan)
        # Smooth slightly to keep finite log-likelihoods
        hard_sm = np.where(np.isfinite(hard), np.where(hard > 0.5, 0.995, 0.005), np.nan)
        return locus_obs_from_binary_posterior(
            hard_sm,
            float(pi[1]),
            locus_id=loc.locus_id,
            chrom=loc.chrom,
            tier=loc.tier,
            call_frac=loc.call_frac,
            flank_post=loc.flank_post,
            flank_cm=loc.flank_cm,
        )
    # Multi-state: compute carrier posterior P(at least one copy in state k)
    prior_pair = np.outer(pi, pi)
    gamma = loc.ratio_mat * prior_pair[None, :, :]
    gamma /= np.maximum(gamma.sum(axis=(1, 2), keepdims=True), _LOG_EPS)
    # Compute state carrier probs for k=1..S-1
    p_states = np.zeros((n, s - 1), dtype=np.float64)
    for k in range(1, s):
        p_states[:, k - 1] = gamma[:, k, :].sum(axis=1) + gamma[:, :, k].sum(axis=1) - gamma[:, k, k]
    best_k = np.argmax(p_states, axis=1) + 1
    best_p = np.max(p_states, axis=1)
    # Construct hard indicator ratio matrix (observed non-carrier -> (0,0), carrier -> (best_k, 0))
    new_gamma = np.full((n, s, s), 1e-4 / (s * s), dtype=np.float64)
    for i in range(n):
        if not loc.observed_mask[i]:
            new_gamma[i] = prior_pair
            continue
        if best_p[i] >= thresh:
            k = int(best_k[i])
            new_gamma[i, k, 0] += 0.495
            new_gamma[i, 0, k] += 0.495
        else:
            new_gamma[i, 0, 0] += 0.99
    new_gamma /= new_gamma.sum(axis=(1, 2), keepdims=True)
    new_ratio = new_gamma / np.maximum(prior_pair[None, :, :], _LOG_EPS)
    if (~loc.observed_mask).any():
        new_ratio[~loc.observed_mask] = 1.0
    return LocusObservation(
        locus_id=loc.locus_id,
        chrom=loc.chrom,
        tier=loc.tier,
        n_states=s,
        global_pi=pi,
        ratio_mat=new_ratio,
        observed_mask=loc.observed_mask,
        call_frac=loc.call_frac,
        binary_like=False,
        flank_post=loc.flank_post,
        flank_cm=loc.flank_cm,
    )


def _softmax_rows(logits: np.ndarray) -> np.ndarray:
    """Row-wise softmax with state 0 fixed at logit 0."""
    # logits shape (N, S - 1) -> probs shape (N, S)
    n, sm1 = logits.shape
    full = np.zeros((n, sm1 + 1), dtype=np.float64)
    full[:, 1:] = np.clip(logits, -20.0, 20.0)
    mx = full.max(axis=1, keepdims=True)
    ex = np.exp(full - mx)
    probs = ex / np.maximum(ex.sum(axis=1, keepdims=True), _LOG_EPS)
    return np.clip(probs, 1e-6, 1.0 - 1e-6)


def _design_matrix(cov: np.ndarray, use_covariates: bool) -> np.ndarray:
    n = cov.shape[0]
    if not use_covariates or cov.shape[1] == 0:
        return np.ones((n, 1), dtype=np.float64)
    return np.hstack([np.ones((n, 1), dtype=np.float64), cov.astype(np.float64, copy=False)])


def fit_locus_baseline(
    loc: LocusObservation,
    cov: np.ndarray,
    *,
    use_covariates: bool = True,
    l2_reg: float = 5.0,
) -> BaselineFit:
    """Fit exact coverage-unbiased chromosome-state baseline `beta(PC)` via L-BFGS.

    Maximizes the exact marginal log-likelihood of observed marker ratios under
    independent background chromosomes (`L0 = beta^T R beta` for two-copy loci,
    or `r0*(1-beta1) + r1*beta1` for binary-like loci), with L2 shrinkage on
    non-intercept covariate weights.
    """
    x_mat = _design_matrix(cov, use_covariates)
    obs = loc.observed_mask
    s = loc.n_states
    p_dim = x_mat.shape[1]
    sm1 = s - 1

    # Initialize intercept from global prior
    w0 = np.zeros((p_dim, sm1), dtype=np.float64)
    pi = np.clip(loc.global_pi, 1e-5, 1.0 - 1e-5)
    w0[0, :] = np.log(pi[1:] / pi[0])

    if int(obs.sum()) < 5:
        beta_all = _softmax_rows(x_mat @ w0)
        return BaselineFit(weights=w0, mean_beta=beta_all.mean(axis=0))

    x_obs = x_mat[obs]
    r_obs = loc.ratio_mat[obs]  # (N_obs, S, S)
    is_bin = loc.binary_like

    def _neg_ll_and_grad(w_flat: np.ndarray) -> tuple[float, np.ndarray]:
        w = w_flat.reshape(p_dim, sm1)
        probs = _softmax_rows(x_obs @ w)  # (N_obs, S)
        if is_bin:
            r_vec = r_obs[:, :, 0]  # (N_obs, 2)
            lik = np.maximum((probs * r_vec).sum(axis=1), _LOG_EPS)
            # d log(lik) / d probs_k = r_vec_k / lik
            # d log(lik) / d logit_k = probs_k * (r_vec_k / lik - 1)
            dl_deta = probs[:, 1:] * (r_vec[:, 1:] / lik[:, None] - 1.0)
        else:
            # v[i, c1] = sum_{c2} R[i, c1, c2] * probs[i, c2]
            v = np.einsum("nij,nj->ni", r_obs, probs)
            lik = np.maximum((probs * v).sum(axis=1), _LOG_EPS)
            # Because L = p^T R p with symmetric R:
            # d log L / d p = 2 * v / L; d log L / d eta_k = 2 * p_k * (v_k / L - 1)
            dl_deta = 2.0 * probs[:, 1:] * (v[:, 1:] / lik[:, None] - 1.0)

        # Tiny prior on intercept (0.05) to avoid +/-inf when a state has 0 carriers
        reg_mask = np.full((p_dim, sm1), l2_reg, dtype=np.float64)
        reg_mask[0, :] = 0.05
        w_diff = w.copy()
        w_diff[0, :] -= w0[0, :]
        nll = -float(np.log(lik).sum()) + 0.5 * float((reg_mask * (w_diff ** 2)).sum())
        grad = -(x_obs.T @ dl_deta) + reg_mask * w_diff
        return nll, grad.ravel()

    res = minimize(
        _neg_ll_and_grad,
        w0.ravel(),
        method="L-BFGS-B",
        jac=True,
        options={"maxiter": 60, "ftol": 1e-9},
    )
    w_hat = res.x.reshape(p_dim, sm1)
    beta_all = _softmax_rows(x_mat @ w_hat)
    mean_beta = beta_all[obs].mean(axis=0)
    mean_beta = np.clip(mean_beta, 1e-6, 1.0)
    mean_beta /= mean_beta.sum()
    return BaselineFit(weights=w_hat, mean_beta=mean_beta)


def predict_locus_baseline(
    fit: BaselineFit,
    cov: np.ndarray,
    *,
    use_covariates: bool = True,
) -> np.ndarray:
    """Predict per-individual baseline chromosome distribution `(N, S)`."""
    x_mat = _design_matrix(cov, use_covariates)
    probs = _softmax_rows(x_mat @ fit.weights)
    probs /= probs.sum(axis=1, keepdims=True)
    return probs


def _precompute_locus_factors(
    loci: tuple[LocusObservation, ...],
    betas: list[np.ndarray],
) -> tuple[np.ndarray, list[np.ndarray], np.ndarray]:
    """Precompute `log_L0 (N,)`, `V_list [len C, each (N, S_l)]`, and excess residuals `(N, U)`.

    For each locus `l` and individual `i`:
    - `L0[i, l]`: exact likelihood ratio under background `beta[i, l]` on both copies
      (or binary baseline `beta[i, l]` for `binary_like`).
    - `V[i, s]`: exact likelihood ratio when copy 1 is state `s` and copy 2 is `beta[i, l]`,
      normalized by `L0[i, l]` so that `sum_s alpha[s] * V_norm[i, s] = L1[i, l] / L0[i, l]`.
    """
    n = loci[0].ratio_mat.shape[0]
    log_l0 = np.zeros(n, dtype=np.float64)
    v_norm_list: list[np.ndarray] = []
    resid_cols: list[np.ndarray] = []

    for loc, beta in zip(loci, betas, strict=True):
        if loc.binary_like:
            v = loc.ratio_mat[:, :, 0]  # (N, 2)
            l0 = np.maximum((beta * v).sum(axis=1), _LOG_EPS)
            # Posterior carrier probability under baseline beta
            p_car = (beta[:, 1] * v[:, 1]) / l0
            e_car = np.where(loc.observed_mask, p_car - beta[:, 1], 0.0)
            resid_cols.append(e_car[:, None])
        else:
            v = np.einsum("nij,nj->ni", loc.ratio_mat, beta)  # (N, S)
            l0 = np.maximum((beta * v).sum(axis=1), _LOG_EPS)
            # Expected carrier indicator per non-bg state under baseline beta
            # P(c1=s or c2=s | x, beta) = (2 * beta_s * v_s - beta_s^2 * R_ss) / l0
            diag_r = np.diagonal(loc.ratio_mat, axis1=1, axis2=2)  # (N, S)
            p_car = (2.0 * beta[:, 1:] * v[:, 1:] - (beta[:, 1:] ** 2) * diag_r[:, 1:]) / l0[:, None]
            p_car = np.clip(p_car, 0.0, 1.0)
            exp_bg = 1.0 - (1.0 - beta[:, 1:]) ** 2
            e_car = np.where(loc.observed_mask[:, None], p_car - exp_bg, 0.0)
            resid_cols.append(e_car)
        log_l0 += np.log(l0)
        v_norm = v / l0[:, None]
        if (~loc.observed_mask).any():
            v_norm[~loc.observed_mask] = 1.0
        v_norm_list.append(v_norm)

    resid_mat = np.hstack(resid_cols) if resid_cols else np.zeros((n, 0), dtype=np.float64)
    return log_l0, v_norm_list, resid_mat


def _cross_chrom_cov(resid: np.ndarray, state_chroms: np.ndarray) -> np.ndarray:
    """Cross-chromosome excess covariance matrix with within-chromosome blocks zeroed."""
    n = max(resid.shape[0], 1)
    cov = (resid.T @ resid) / float(n)
    same = state_chroms[:, None] == state_chroms[None, :]
    cov[same] = 0.0
    return cov


def _pack_loci_for_em(
    loci: tuple[LocusObservation, ...],
    betas: list[np.ndarray],
    mean_betas: list[np.ndarray],
    log_l0_per_locus: list[np.ndarray],
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Pack ragged loci into padded contiguous arrays for fully vectorized EM across all loci.

    Returns `(beta_pad (C, N, S), mb_pad (C, S), inv_l0 (C, N), obs_mask (C, N),
              r_bin (C, N, S), r_mat (C, N, S, S), is_bin (C,))`.
    """
    c_len = len(loci)
    n = loci[0].ratio_mat.shape[0]
    s_max = max(loc.n_states for loc in loci)
    beta_pad = np.zeros((c_len, n, s_max), dtype=np.float64)
    mb_pad = np.zeros((c_len, s_max), dtype=np.float64)
    inv_l0 = np.ones((c_len, n), dtype=np.float64)
    obs_mask = np.zeros((c_len, n), dtype=bool)
    r_bin = np.zeros((c_len, n, s_max), dtype=np.float64)
    r_mat = np.zeros((c_len, n, s_max, s_max), dtype=np.float64)
    is_bin = np.zeros(c_len, dtype=bool)

    for i, (loc, b, mb, ll0) in enumerate(zip(loci, betas, mean_betas, log_l0_per_locus, strict=True)):
        s = loc.n_states
        beta_pad[i, :, :s] = b
        mb_pad[i, :s] = mb
        inv_l0[i] = np.exp(-ll0)
        obs_mask[i] = loc.observed_mask
        is_bin[i] = loc.binary_like
        if loc.binary_like:
            r_bin[i, :, :s] = loc.ratio_mat[:, :, 0]
        else:
            r_mat[i, :, :s, :s] = loc.ratio_mat
    return beta_pad, mb_pad, inv_l0, obs_mask, r_bin, r_mat, is_bin


def _eval_packed_likelihoods(
    alpha_pad: np.ndarray,          # (C, K+1, S)
    beta_pad: np.ndarray,           # (C, N, S)
    mb_pad: np.ndarray,             # (C, S)
    inv_l0: np.ndarray,             # (C, N)
    obs_mask: np.ndarray,           # (C, N)
    r_bin: np.ndarray,              # (C, N, S)
    r_mat: np.ndarray,              # (C, N, S, S)
    is_bin: np.ndarray,             # (C,)
    state_valid: np.ndarray,        # (C, S) bool
    *,
    need_exp: bool = True,
) -> tuple[np.ndarray, np.ndarray | None, np.ndarray | None]:
    """Vectorized likelihood ratios across all C loci simultaneously.

    Returns `(log_lr_sum (N, K+1), q (C, N, K+1, S) or None, exp_state (C, N, K+1, S) or None)`.
    """
    c_len, n, s_max = beta_pad.shape
    k_all = alpha_pad.shape[1]
    eta = np.where(state_valid[:, None, :], np.clip(alpha_pad, 1e-6, 1.0) / np.maximum(mb_pad[:, None, :], 1e-6), 0.0)
    # q shape (C, N, K+1, S)
    q = beta_pad[:, :, None, :] * eta[:, None, :, :]
    q_sum = np.maximum(q.sum(axis=3, keepdims=True), _LOG_EPS)
    q /= q_sum

    # Compute effective per-state emission vector v_eff (C, N, S)
    v_eff = np.empty((c_len, n, s_max), dtype=np.float64)
    if is_bin.any():
        v_eff[is_bin] = r_bin[is_bin]
    not_bin = ~is_bin
    if not_bin.any():
        # Copy 2 is non-carrier background q[:, :, 0, :]
        v_eff[not_bin] = np.einsum("cnij,cnj->cni", r_mat[not_bin], q[not_bin, :, 0, :])

    num = q * v_eff[:, :, None, :]                 # (C, N, K+1, S)
    lik = np.maximum(num.sum(axis=3), _LOG_EPS)    # (C, N, K+1)
    lr = lik * inv_l0[:, :, None]                  # (C, N, K+1)
    log_lr = np.where(obs_mask[:, :, None], np.log(np.maximum(lr, _LOG_EPS)), 0.0)
    log_lr_sum = log_lr.sum(axis=0)                # (N, K+1)

    if not need_exp:
        return log_lr_sum, None, None
    exp_state = num / lik[:, :, :, None]
    unobs = ~obs_mask
    if unobs.any():
        exp_state[unobs] = q[unobs]
    return log_lr_sum, q, exp_state


def _run_composite_em(
    packed: tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray],
    state_valid: np.ndarray,
    init_resp: np.ndarray,
    *,
    dirichlet_alpha: float = 2.0,
    max_iter: int = 18,
    tol: float = 2e-2,
) -> tuple[np.ndarray, np.ndarray, float, np.ndarray]:
    """Fully vectorized deterministic EM for (K+1)-component PC-tilted composite mixture.

    Component 0 models true non-carrier background while preserving per-individual LOCO PC offsets.
    Returns `(rho_modules (K,), alpha_pad (C, K+1, S), total_ll_gain, post (N, K+1))`.
    """
    beta_pad, mb_pad, inv_l0, obs_mask, r_bin, r_mat, is_bin = packed
    c_len, n, s_max = beta_pad.shape
    k_all = init_resp.shape[1]
    resp = np.clip(init_resp.astype(np.float64, copy=True), 1e-6, 1.0)
    resp /= resp.sum(axis=1, keepdims=True)

    mix = np.clip(resp.mean(axis=0), 0.005, 0.98)
    mix /= mix.sum()
    alpha_pad = np.broadcast_to(mb_pad[:, None, :], (c_len, k_all, s_max)).copy()

    if s_max == 2 and bool(is_bin.all()):
        # Contiguous 2-state binary fast path (exact float operations in identical order)
        b0 = np.ascontiguousarray(beta_pad[:, :, 0])[:, :, None]
        b1 = np.ascontiguousarray(beta_pad[:, :, 1])[:, :, None]
        r0 = np.ascontiguousarray(r_bin[:, :, 0])[:, :, None]
        r1 = np.ascontiguousarray(r_bin[:, :, 1])[:, :, None]
        inv_l0_3 = inv_l0[:, :, None]
        obs_3 = obs_mask[:, :, None]
        unobs = ~obs_mask
        has_unobs = bool(unobs.any())
        mb_denom = np.maximum(mb_pad[:, None, :], 1e-6)
        prior_pad = dirichlet_alpha * mb_pad[:, None, :]

        def _eval_s2(a_pad: np.ndarray, need_exp: bool) -> tuple[
            np.ndarray, np.ndarray | None, np.ndarray | None, np.ndarray | None, np.ndarray | None
        ]:
            eta = np.where(state_valid[:, None, :], np.clip(a_pad, 1e-6, 1.0) / mb_denom, 0.0)
            q0 = b0 * eta[:, None, :, 0]
            q1 = b1 * eta[:, None, :, 1]
            qs = np.maximum(q0 + q1, _LOG_EPS)
            q0 /= qs
            q1 /= qs
            n0 = q0 * r0
            n1 = q1 * r1
            lik = np.maximum(n0 + n1, _LOG_EPS)
            lr = lik * inv_l0_3
            log_lr = np.where(obs_3, np.log(np.maximum(lr, _LOG_EPS)), 0.0)
            log_lr_sum = log_lr.sum(axis=0)
            if not need_exp:
                return log_lr_sum, None, None, None, None
            e0 = n0 / lik
            e1 = n1 / lik
            if has_unobs:
                e0[unobs] = q0[unobs]
                e1[unobs] = q1[unobs]
            return log_lr_sum, q0, q1, e0, e1

        _, _, _, e0, e1 = _eval_s2(alpha_pad, need_exp=True)
        assert e0 is not None and e1 is not None
        counts = np.empty((c_len, k_all, 2), dtype=np.float64)
        counts[:, :, 0] = np.einsum("nk,cnk->ck", resp, e0)
        counts[:, :, 1] = np.einsum("nk,cnk->ck", resp, e1)
        num = np.where(state_valid[:, None, :], counts + prior_pad, 0.0)
        alpha_pad = num / np.maximum(num.sum(axis=2, keepdims=True), _LOG_EPS)

        prev_ll = -math.inf
        post = resp
        obs_post = np.empty((c_len, k_all, 2), dtype=np.float64)
        pred_post = np.empty((c_len, k_all, 2), dtype=np.float64)
        for _ in range(max_iter):
            log_lr_sum, q0, q1, e0, e1 = _eval_s2(alpha_pad, need_exp=True)
            assert q0 is not None and q1 is not None and e0 is not None and e1 is not None
            log_lik = log_lr_sum + np.log(np.clip(mix, 1e-6, 1.0))[None, :]
            mx = log_lik.max(axis=1, keepdims=True)
            ex = np.exp(log_lik - mx)
            denom = ex.sum(axis=1, keepdims=True)
            total_ll = float((mx[:, 0] + np.log(denom[:, 0])).sum())
            post = ex / np.maximum(denom, _LOG_EPS)

            mix = np.clip((post.sum(axis=0) + 0.5) / (n + 0.5 * k_all), 0.003, 0.99)
            mix /= mix.sum()

            obs_post[:, :, 0] = np.einsum("nk,cnk->ck", post, e0)
            obs_post[:, :, 1] = np.einsum("nk,cnk->ck", post, e1)
            pred_post[:, :, 0] = np.einsum("nk,cnk->ck", post, q0)
            pred_post[:, :, 1] = np.einsum("nk,cnk->ck", post, q1)
            ratio = (obs_post + prior_pad) / np.maximum(pred_post + prior_pad, _LOG_EPS)
            a_new = np.where(state_valid[:, None, :], np.clip(alpha_pad * ratio, 1e-5, 1.0), 0.0)
            alpha_pad = a_new / np.maximum(a_new.sum(axis=2, keepdims=True), _LOG_EPS)

            if abs(total_ll - prev_ll) < tol:
                prev_ll = total_ll
                break
            prev_ll = total_ll

        log_lr_sum, _, _, _, _ = _eval_s2(alpha_pad, need_exp=False)
        log_lik = log_lr_sum + np.log(np.clip(mix, 1e-6, 1.0))[None, :]
        mx = log_lik.max(axis=1, keepdims=True)
        ex = np.exp(log_lik - mx)
        denom = ex.sum(axis=1, keepdims=True)
        total_ll = float((mx[:, 0] + np.log(denom[:, 0])).sum())
        post = ex / np.maximum(denom, _LOG_EPS)

        bg_idx = int(np.argmax(mix))
        if bg_idx != 0:
            perm = [bg_idx] + [i for i in range(k_all) if i != bg_idx]
            mix = mix[perm]
            alpha_pad = alpha_pad[:, perm, :]
            post = post[:, perm]

        return mix[1:].copy(), alpha_pad, total_ll, post

    # Initial M-step from seed responsibilities
    _, _, exp_st = _eval_packed_likelihoods(
        alpha_pad, beta_pad, mb_pad, inv_l0, obs_mask, r_bin, r_mat, is_bin, state_valid, need_exp=True
    )
    assert exp_st is not None
    counts = np.einsum("nk,cnks->cks", resp, exp_st)
    num = np.where(state_valid[:, None, :], counts + dirichlet_alpha * mb_pad[:, None, :], 0.0)
    alpha_pad = num / np.maximum(num.sum(axis=2, keepdims=True), _LOG_EPS)

    prev_ll = -math.inf
    post = resp
    for _ in range(max_iter):
        log_lr_sum, q_cur, exp_st = _eval_packed_likelihoods(
            alpha_pad, beta_pad, mb_pad, inv_l0, obs_mask, r_bin, r_mat, is_bin, state_valid, need_exp=True
        )
        assert q_cur is not None and exp_st is not None
        log_lik = log_lr_sum + np.log(np.clip(mix, 1e-6, 1.0))[None, :]
        mx = log_lik.max(axis=1, keepdims=True)
        ex = np.exp(log_lik - mx)
        denom = ex.sum(axis=1, keepdims=True)
        total_ll = float((mx[:, 0] + np.log(denom[:, 0])).sum())
        post = ex / np.maximum(denom, _LOG_EPS)

        mix = np.clip((post.sum(axis=0) + 0.5) / (n + 0.5 * k_all), 0.003, 0.99)
        mix /= mix.sum()

        # Vectorized IPF/GEM M-step across all C loci at once
        obs_post = np.einsum("nk,cnks->cks", post, exp_st)
        pred_post = np.einsum("nk,cnks->cks", post, q_cur)
        prior_pad = dirichlet_alpha * mb_pad[:, None, :]
        ratio = (obs_post + prior_pad) / np.maximum(pred_post + prior_pad, _LOG_EPS)
        a_new = np.where(state_valid[:, None, :], np.clip(alpha_pad * ratio, 1e-5, 1.0), 0.0)
        alpha_pad = a_new / np.maximum(a_new.sum(axis=2, keepdims=True), _LOG_EPS)

        if abs(total_ll - prev_ll) < tol:
            prev_ll = total_ll
            break
        prev_ll = total_ll

    # Final E-step at converged parameters
    log_lr_sum, _, _ = _eval_packed_likelihoods(
        alpha_pad, beta_pad, mb_pad, inv_l0, obs_mask, r_bin, r_mat, is_bin, state_valid, need_exp=False
    )
    log_lik = log_lr_sum + np.log(np.clip(mix, 1e-6, 1.0))[None, :]
    mx = log_lik.max(axis=1, keepdims=True)
    ex = np.exp(log_lik - mx)
    denom = ex.sum(axis=1, keepdims=True)
    total_ll = float((mx[:, 0] + np.log(denom[:, 0])).sum())
    post = ex / np.maximum(denom, _LOG_EPS)

    bg_idx = int(np.argmax(mix))
    if bg_idx != 0:
        perm = [bg_idx] + [i for i in range(k_all) if i != bg_idx]
        mix = mix[perm]
        alpha_pad = alpha_pad[:, perm, :]
        post = post[:, perm]

    return mix[1:].copy(), alpha_pad, total_ll, post


def _score_composite_heldout(
    packed_rep: tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray],
    state_valid: np.ndarray,
    rho: np.ndarray,
    alpha_pad: np.ndarray,
) -> tuple[float, np.ndarray]:
    """Evaluate frozen discovery (K+1)-component model on held-out replication split."""
    beta_pad, mb_pad, inv_l0, obs_mask, r_bin, r_mat, is_bin = packed_rep
    k_all = len(rho) + 1
    mix = np.empty(k_all, dtype=np.float64)
    mix[0] = max(1.0 - float(rho.sum()), 1e-6)
    mix[1:] = np.clip(rho, 1e-6, 1.0)
    mix /= mix.sum()

    if beta_pad.shape[2] == 2 and bool(is_bin.all()):
        eta = np.where(state_valid[:, None, :], np.clip(alpha_pad, 1e-6, 1.0) / np.maximum(mb_pad[:, None, :], 1e-6), 0.0)
        q0 = beta_pad[:, :, 0:1] * eta[:, None, :, 0]
        q1 = beta_pad[:, :, 1:2] * eta[:, None, :, 1]
        qs = np.maximum(q0 + q1, _LOG_EPS)
        q0 /= qs
        q1 /= qs
        lik = np.maximum(q0 * r_bin[:, :, 0:1] + q1 * r_bin[:, :, 1:2], _LOG_EPS)
        lr = lik * inv_l0[:, :, None]
        log_lr = np.where(obs_mask[:, :, None], np.log(np.maximum(lr, _LOG_EPS)), 0.0)
        log_lr_sum = log_lr.sum(axis=0)
    else:
        log_lr_sum, _, _ = _eval_packed_likelihoods(
            alpha_pad, beta_pad, mb_pad, inv_l0, obs_mask, r_bin, r_mat, is_bin, state_valid, need_exp=False
        )
    log_lik = log_lr_sum + np.log(mix)[None, :]
    mx = log_lik.max(axis=1, keepdims=True)
    ex = np.exp(log_lik - mx)
    denom = ex.sum(axis=1, keepdims=True)
    total_ll = float((mx[:, 0] + np.log(denom[:, 0])).sum())
    post = ex / np.maximum(denom, _LOG_EPS)
    return total_ll, post


def _seed_k1_responsibilities(
    resid: np.ndarray,
    state_chroms: np.ndarray,
    *,
    max_seeds: int = 2,
) -> list[np.ndarray]:
    """Deterministic multi-start seeds for K=1 EM."""
    n, u = resid.shape
    seeds: list[np.ndarray] = []
    if u < 2:
        r = np.full((n, 2), 0.1, dtype=np.float64)
        r[:, 0] = 0.9
        return [r]

    cov = _cross_chrom_cov(resid, state_chroms)
    # 1. Strongest cross-chrom positive pair seed (fast, directly targets rare or common couples)
    max_idx = int(np.argmax(cov))
    i_max, j_max = divmod(max_idx, u)
    if cov[i_max, j_max] > 1e-6:
        pair_score = resid[:, i_max] + resid[:, j_max]
        q = float(np.quantile(pair_score, 0.85))
        r1 = np.where(pair_score > max(q, 1e-6), 0.80, 0.04)
        seeds.append(np.column_stack([1.0 - r1, r1]))

    if len(seeds) >= max_seeds:
        return seeds

    # 2. Leading spectral eigenvector oriented toward positive excess skewness
    _, eigvecs = np.linalg.eigh(cov)
    top_v = eigvecs[:, -1]
    proj = resid @ top_v
    # Choose pole with heavier upper tail (excess carriers sit in the positive tail)
    q_hi = float(np.quantile(proj, 0.95) - np.median(proj))
    q_lo = float(np.median(proj) - np.quantile(proj, 0.05))
    s_proj = proj if q_hi >= q_lo else -proj
    q = float(np.quantile(s_proj, 0.85))
    r1 = np.where(s_proj > max(q, 1e-6), 0.75, 0.05)
    seeds.append(np.column_stack([1.0 - r1, r1]))
    return seeds[:max_seeds]


def _seed_k2_responsibilities(
    resid: np.ndarray,
    state_chroms: np.ndarray,
    k1_post_disc: np.ndarray,
) -> list[np.ndarray]:
    """Deterministic two-mechanism seeds for K=2 EM: branch split (H2a) and disjoint residual (H3)."""
    n, u = resid.shape
    seeds: list[np.ndarray] = []
    p1 = k1_post_disc[:, 1]

    # Start A (Branch split): split K=1 carriers along most-negative residual eigenvector within carriers
    if float(p1.sum()) > 5.0 and u >= 2:
        w_sqrt = np.sqrt(np.clip(p1, 0.0, 1.0))[:, None]
        centered = resid - (p1[:, None] * resid).sum(axis=0, keepdims=True) / max(float(p1.sum()), 1e-6)
        cov_c = ((w_sqrt * centered).T @ (w_sqrt * centered)) / max(float(p1.sum()), 1.0)
        cov_c[state_chroms[:, None] == state_chroms[None, :]] = 0.0
        _, evecs = np.linalg.eigh(cov_c)
        score = centered @ evecs[:, 0]
        med = float(np.median(score[p1 > 0.2])) if (p1 > 0.2).any() else 0.0
        c1 = np.where(score >= med, 0.85 * p1, 0.15 * p1)
        c2 = np.where(score < med, 0.85 * p1, 0.15 * p1)
        c0 = np.clip(1.0 - c1 - c2, 0.02, 0.98)
        mat = np.column_stack([c0, np.clip(c1, 0.01, 0.9), np.clip(c2, 0.01, 0.9)])
        mat /= mat.sum(axis=1, keepdims=True)
        seeds.append(mat)

    # Start B (Disjoint second module, H3): top cross-chrom positive pair/eigenvector among non-K1 rows
    rem_w = np.clip(1.0 - p1, 0.0, 1.0)
    if float(rem_w.sum()) > 10.0 and u >= 2:
        rw = np.sqrt(rem_w)[:, None]
        cov_rem = ((rw * resid).T @ (rw * resid)) / max(float(rem_w.sum()), 1.0)
        cov_rem[state_chroms[:, None] == state_chroms[None, :]] = 0.0
        _, evecs = np.linalg.eigh(cov_rem)
        proj = resid @ evecs[:, -1]
        sub_p = proj[rem_w > 0.5] if (rem_w > 0.5).any() else proj
        q_hi = float(np.quantile(sub_p, 0.95) - np.median(sub_p))
        q_lo = float(np.median(sub_p) - np.quantile(sub_p, 0.05))
        s_proj = proj if q_hi >= q_lo else -proj
        sub_s = s_proj[rem_w > 0.5] if (rem_w > 0.5).any() else s_proj
        q = float(np.quantile(sub_s, 0.85))
        c2 = np.where((rem_w > 0.3) & (s_proj > max(q, 1e-6)), 0.75 * rem_w, 0.03)
        c1 = np.clip(p1 * 0.9, 0.02, 0.90)
        c0 = np.clip(1.0 - c1 - c2, 0.02, 0.96)
        mat = np.column_stack([c0, c1, c2])
        mat /= mat.sum(axis=1, keepdims=True)
        seeds.append(mat)

    return seeds


def _per_locus_log_l0(
    loci: tuple[LocusObservation, ...],
    betas: list[np.ndarray],
) -> list[np.ndarray]:
    """Per-locus log P(x | beta_i) arrays, each shape `(N,)`."""
    out: list[np.ndarray] = []
    for loc, beta in zip(loci, betas, strict=True):
        if loc.binary_like:
            l0 = np.maximum((beta * loc.ratio_mat[:, :, 0]).sum(axis=1), _LOG_EPS)
        else:
            v = np.einsum("nij,nj->ni", loc.ratio_mat, beta)
            l0 = np.maximum((beta * v).sum(axis=1), _LOG_EPS)
        ll0 = np.log(l0)
        if (~loc.observed_mask).any():
            ll0[~loc.observed_mask] = 0.0
        out.append(ll0)
    return out


def fit_and_score_composite(
    loci_disc: tuple[LocusObservation, ...],
    loci_rep: tuple[LocusObservation, ...],
    betas_disc: list[np.ndarray],
    betas_rep: list[np.ndarray],
    mean_betas: list[np.ndarray],
    *,
    k_components: int,
    k1_fit: CompositeFit | None = None,
    dirichlet_alpha: float = 2.0,
    max_seeds: int = 2,
    disc_cache: dict[Any, Any] | None = None,
    disc_cache_key: Any = None,
    precomputed_disc_prep: tuple[
        np.ndarray,
        tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray],
        np.ndarray,
        np.ndarray,
    ] | None = None,
    precomputed_packed_rep: tuple[
        np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray
    ] | None = None,
) -> CompositeFit:
    """Fit (K+1)-component PC-tilted composite model strictly on discovery and score on replication."""
    if precomputed_packed_rep is not None:
        packed_rep = precomputed_packed_rep
    else:
        ll0_rep = _per_locus_log_l0(loci_rep, betas_rep)
        packed_rep = _pack_loci_for_em(loci_rep, betas_rep, mean_betas, ll0_rep)

    cached = disc_cache.get(disc_cache_key) if (disc_cache is not None and disc_cache_key is not None) else None
    if cached is not None:
        ll_disc, rho, alpha_pad, alpha_list, post_disc, w_state, w_locus, state_valid = cached
    else:
        if precomputed_disc_prep is not None:
            resid_disc, packed_disc, state_valid, state_chroms = precomputed_disc_prep
        else:
            _, _, resid_disc = _precompute_locus_factors(loci_disc, betas_disc)
            ll0_disc = _per_locus_log_l0(loci_disc, betas_disc)
            packed_disc = _pack_loci_for_em(loci_disc, betas_disc, mean_betas, ll0_disc)
            s_max = packed_disc[0].shape[2]
            state_valid = np.zeros((len(loci_disc), s_max), dtype=bool)
            for i, loc in enumerate(loci_disc):
                state_valid[i, :loc.n_states] = True
            state_chroms = np.array(
                [loc.chrom for loc in loci_disc for _ in range(loc.n_states - 1)],
                dtype=np.int64,
            )

        if k_components == 1:
            seeds = _seed_k1_responsibilities(resid_disc, state_chroms, max_seeds=max_seeds)
        elif k_components == 2:
            if k1_fit is None:
                raise ValueError("k1_fit required for k_components == 2")
            seeds = _seed_k2_responsibilities(resid_disc, state_chroms, k1_fit.post_disc)
        else:
            raise ValueError(f"Unsupported k_components={k_components}")

        best: tuple[float, np.ndarray, np.ndarray, np.ndarray] | None = None
        for s_resp in seeds:
            rho_s, a_pad_s, ll_d_s, post_d_s = _run_composite_em(
                packed_disc, state_valid, s_resp, dirichlet_alpha=dirichlet_alpha
            )
            if best is None or ll_d_s > best[0]:
                best = (ll_d_s, rho_s, a_pad_s, post_d_s)
        assert best is not None
        ll_disc, rho, alpha_pad, post_disc = best

        alpha_list = [alpha_pad[i, :, :loc.n_states].copy() for i, loc in enumerate(loci_disc)]

        # Canonical component ordering among modules 1..K by descending (rho, total excess)
        if k_components > 1:
            order = sorted(
                range(k_components),
                key=lambda k: (
                    -round(float(rho[k]), 6),
                    -round(float(sum(np.maximum(0.0, a[k + 1, 1:] - a[0, 1:]).sum() for a in alpha_list)), 6),
                    k,
                ),
            )
            rho = rho[order]
            perm_all = [0] + [k + 1 for k in order]
            alpha_pad = alpha_pad[:, perm_all, :]
            alpha_list = [a[perm_all] for a in alpha_list]
            post_disc = post_disc[:, perm_all]

        # Excess loading of each module k=1..K relative to true non-carrier background (row 0)
        w_state = tuple(
            np.maximum(0.0, a[1:, 1:] - a[0:1, 1:])
            for a in alpha_list
        )
        w_locus = np.column_stack([ws.sum(axis=1) for ws in w_state])  # (K, C_loci)
        if disc_cache is not None and disc_cache_key is not None:
            disc_cache[disc_cache_key] = (
                ll_disc, rho, alpha_pad, alpha_list, post_disc, w_state, w_locus, state_valid,
            )

    ll_rep, post_rep = _score_composite_heldout(packed_rep, state_valid, rho, alpha_pad)
    return CompositeFit(
        k_components=k_components,
        rho=rho,
        alpha=tuple(alpha_list),
        w_state=w_state,
        w_locus=w_locus,
        ll_disc=ll_disc,
        ll_rep=ll_rep,
        post_disc=post_disc,
        post_rep=post_rep,
    )


def weighted_jaccard_state(
    w1: tuple[np.ndarray, ...],
    w2: tuple[np.ndarray, ...],
) -> float:
    """State-level weighted Jaccard similarity across all loci."""
    num = 0.0
    den = 0.0
    for a, b in zip(w1, w2, strict=True):
        num += float(np.minimum(a, b).sum())
        den += float(np.maximum(a, b).sum())
    return num / den if den > 1e-9 else 0.0


def weighted_jaccard_locus(w1: np.ndarray, w2: np.ndarray) -> float:
    """Locus-level weighted Jaccard similarity (invariant to allele turnover at fixed loci)."""
    num = float(np.minimum(w1, w2).sum())
    den = float(np.maximum(w1, w2).sum())
    return num / den if den > 1e-9 else 0.0


def structural_isomorphism(mat_a: np.ndarray, mat_b: np.ndarray) -> float:
    """Unlabeled coupling-graph isomorphism score in [0, 1] between two active subgraphs.

    Exact maximization over vertex permutations for size <= 6; top-eigenvalue spectral
    cosine similarity for larger graphs.
    """
    na = int(mat_a.shape[0])
    nb = int(mat_b.shape[0])
    if na < 2 or nb < 2:
        return 0.0
    size = max(na, nb)
    a = np.zeros((size, size), dtype=np.float64)
    b = np.zeros((size, size), dtype=np.float64)
    a[:na, :na] = mat_a
    b[:nb, :nb] = mat_b
    np.fill_diagonal(a, 0.0)
    np.fill_diagonal(b, 0.0)
    norm_a = float(np.linalg.norm(a))
    norm_b = float(np.linalg.norm(b))
    if norm_a < 1e-9 or norm_b < 1e-9:
        return 0.0
    a /= norm_a
    b /= norm_b
    if size <= 6:
        best = 0.0
        for perm in permutations(range(size)):
            p = list(perm)
            bp = b[np.ix_(p, p)]
            sim = float((a * bp).sum())
            if sim > best:
                best = sim
        return float(np.clip(best, 0.0, 1.0))
    # Spectral fallback for larger subgraphs
    ea = np.sort(np.linalg.eigvalsh(a))
    eb = np.sort(np.linalg.eigvalsh(b))
    na_e = float(np.linalg.norm(ea))
    nb_e = float(np.linalg.norm(eb))
    if na_e < 1e-9 or nb_e < 1e-9:
        return 0.0
    return float(np.clip(float((ea @ eb) / (na_e * nb_e)), 0.0, 1.0))


def _module_coupling_matrix(
    resid_rep: np.ndarray,
    state_offsets: list[tuple[int, int]],
    active_loci: tuple[int, ...],
    w_state: tuple[np.ndarray, ...],
) -> np.ndarray:
    """Active-locus excess cross-chromosome correlation matrix on replication."""
    a_len = len(active_loci)
    if a_len < 2:
        return np.zeros((a_len, a_len), dtype=np.float64)
    # Collapse each active locus to its module-weighted excess residual vector
    vecs = np.zeros((resid_rep.shape[0], a_len), dtype=np.float64)
    for idx, loc_i in enumerate(active_loci):
        lo, hi = state_offsets[loc_i]
        weights = w_state[loc_i]
        ws = float(weights.sum())
        if ws > 1e-9:
            vecs[:, idx] = resid_rep[:, lo:hi] @ (weights / ws)
    # Standardize columns safely
    stds = vecs.std(axis=0)
    stds = np.where(stds > 1e-8, stds, 1.0)
    z = (vecs - vecs.mean(axis=0)) / stds
    corr = (z.T @ z) / max(float(z.shape[0]), 1.0)
    np.fill_diagonal(corr, 0.0)
    return np.clip(corr, -1.0, 1.0)


def _k2_branch_exclusivity(
    resid_rep: np.ndarray,
    state_offsets: list[tuple[int, int]],
    w_state_0: tuple[np.ndarray, ...],
    w_state_1: tuple[np.ndarray, ...],
    carrier_weights: np.ndarray | None = None,
) -> float:
    """Scale-invariant PC-adjusted correlation between branch-private signals on replication.

    When `carrier_weights` (`post_rep[:, 1] + post_rep[:, 2]`) is supplied, computes the
    weighted correlation across union carriers so mutual exclusivity yields ~`-0.7..-0.95`
    regardless of branch prevalence `rho`. Without weights, computes unweighted population
    correlation (used for fusion coupling jump across all individuals).
    """
    n = resid_rep.shape[0]
    sig0 = np.zeros(n, dtype=np.float64)
    sig1 = np.zeros(n, dtype=np.float64)
    tot0 = 0.0
    tot1 = 0.0
    for loc_i, (lo, hi) in enumerate(state_offsets):
        w0 = w_state_0[loc_i]
        w1 = w_state_1[loc_i]
        priv0 = np.maximum(0.0, w0 - w1)
        priv1 = np.maximum(0.0, w1 - w0)
        if float(priv0.sum()) > 1e-6:
            sig0 += resid_rep[:, lo:hi] @ priv0
            tot0 += float(priv0.sum())
        if float(priv1.sum()) > 1e-6:
            sig1 += resid_rep[:, lo:hi] @ priv1
            tot1 += float(priv1.sum())
    if tot0 < 1e-6 or tot1 < 1e-6:
        return 0.0
    if carrier_weights is not None and float(carrier_weights.sum()) >= 5.0:
        w = np.clip(carrier_weights, 0.0, 1.0)
        w_sum = float(w.sum())
        m0 = float((w @ sig0) / w_sum)
        m1 = float((w @ sig1) / w_sum)
        d0 = sig0 - m0
        d1 = sig1 - m1
        v0 = float((w @ (d0 ** 2)) / w_sum)
        v1 = float((w @ (d1 ** 2)) / w_sum)
        if v0 < 1e-12 or v1 < 1e-12:
            return 0.0
        return float(((w @ (d0 * d1)) / w_sum) / math.sqrt(v0 * v1))
    s0 = float(sig0.std())
    s1 = float(sig1.std())
    if s0 < 1e-8 or s1 < 1e-8:
        return 0.0
    return float(((sig0 - sig0.mean()) @ (sig1 - sig1.mean())) / (n * s0 * s1))


def score_tier_s2_epoch(
    obs_disc: TierS2Observation,
    obs_rep: TierS2Observation,
    *,
    min_cell_mass: float = 4.0,
) -> S2EpochSummary:
    """Compute soft-posterior Tier S2 interaction contrast and 14-partition profile."""
    # All 14 non-trivial directional partitions of the 4 cells (high mask in 1..14)
    masks = [np.array([(m >> b) & 1 for b in range(4)], dtype=np.float64) for m in range(1, 15)]

    def _rates_and_mass(obs: TierS2Observation) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        c = obs.cell_post   # (N, 4)
        y = obs.partner_post  # (N,)
        valid = np.isfinite(y)[:, None] & np.isfinite(c)
        c_v = np.where(valid, np.clip(c, 0.0, 1.0), 0.0)
        y_v = np.where(np.isfinite(y), np.clip(y, 0.0, 1.0), 0.0)[:, None]
        mass = c_v.sum(axis=0)
        hits = (c_v * y_v).sum(axis=0)
        # Jeffreys-smoothed cell rates for stable SE even at moderate mass
        rates = (hits + 0.25) / (mass + 0.5)
        var = rates * (1.0 - rates) / np.maximum(mass, 1.0)
        return rates, mass, var

    r_d, m_d, _ = _rates_and_mass(obs_disc)
    r_r, m_r, v_r = _rates_and_mass(obs_rep)
    i_d = 0.5 * (r_d[0] + r_d[3]) - 0.5 * (r_d[1] + r_d[2])
    i_r = 0.5 * (r_r[0] + r_r[3]) - 0.5 * (r_r[1] + r_r[2])
    se_r = math.sqrt(0.25 * float(v_r.sum()))
    z_r = i_r / se_r if se_r > 1e-12 else 0.0

    def _best_part(rates: np.ndarray) -> tuple[int, float]:
        best_idx = 1
        best_val = -1.0
        for idx, mask in enumerate(masks, start=1):
            hi = float((rates * mask).sum() / mask.sum())
            lo = float((rates * (1.0 - mask)).sum() / (4.0 - mask.sum()))
            diff = hi - lo
            if diff > best_val:
                best_val = diff
                best_idx = idx
        return best_idx, best_val

    bp_d, _ = _best_part(r_d)
    bp_r, _ = _best_part(r_r)
    m_best = masks[bp_d - 1]
    p_score_r = float((r_r * m_best).sum() / m_best.sum() - (r_r * (1.0 - m_best)).sum() / (4.0 - m_best.sum()))
    n_min_d = float(m_d.min())
    n_min_r = float(m_r.min())
    return S2EpochSummary(
        pair_id=obs_disc.pair_id,
        focal_chrom=obs_disc.focal_chrom,
        partner_chrom=obs_disc.partner_chrom,
        contrast_disc=float(i_d),
        contrast_rep=float(i_r),
        se_rep=float(se_r),
        z_rep=float(z_r),
        n_min_disc=n_min_d,
        n_min_rep=n_min_r,
        rates_rep=(float(r_r[0]), float(r_r[1]), float(r_r[2]), float(r_r[3])),
        best_partition_disc=bp_d,
        best_partition_rep=bp_r,
        partition_score_rep=p_score_r,
        underpowered=(n_min_d < min_cell_mass or n_min_r < min_cell_mass),
    )


def compute_cis_flank_continuity_llr(
    loci_early: tuple[LocusObservation, ...],
    loci_late: tuple[LocusObservation, ...],
    active_loci: tuple[int, ...],
    post_early: np.ndarray,
    post_late: np.ndarray,
    *,
    generations: float = 180.0,
) -> float | None:
    """Log-likelihood ratio comparing late carrier cis-flanks under smooth decay vs independent redraw.

    Positive LLR favors continuous survival of the early cis-flank distribution along one
    lineage (`P_intact = exp(-generations * flank_cm / 100)`); negative LLR favors
    orthogonal flank replacement (independent recurrent origin or post-disintegration reassembly).
    Returns `None` when no active locus carries flanking observations.
    """
    total_llr = 0.0
    n_used = 0
    w_e = np.clip(post_early, 0.0, 1.0)
    w_l = np.clip(post_late, 0.0, 1.0)
    if float(w_e.sum()) < 2.0 or float(w_l.sum()) < 2.0:
        return None

    for loc_i in active_loci:
        fe = loci_early[loc_i].flank_post
        fl = loci_late[loc_i].flank_post
        if fe is None or fl is None:
            continue
        valid_e = np.isfinite(fe).all(axis=1)
        valid_l = np.isfinite(fl).all(axis=1)
        we_v = w_e * valid_e
        wl_v = w_l * valid_l
        bg_l = (1.0 - w_l) * valid_l
        if float(we_v.sum()) < 2.0 or float(wl_v.sum()) < 2.0 or float(bg_l.sum()) < 5.0:
            continue

        f_dim = fe.shape[1]
        fe_clean = np.where(valid_e[:, None], fe, 0.0)
        fl_clean = np.where(valid_l[:, None], fl, 0.0)

        # Early carrier flank profile (Dirichlet smoothed)
        p_early = (we_v @ fe_clean + 0.25) / (float(we_v.sum()) + 0.25 * f_dim)
        p_early /= p_early.sum()
        # Late non-carrier background flank profile
        p_bg = (bg_l @ fl_clean + 0.25) / (float(bg_l.sum()) + 0.25 * f_dim)
        p_bg /= p_bg.sum()

        # Recombination-decayed expectation for continuous lineage
        p_intact = math.exp(-generations * max(loci_early[loc_i].flank_cm, 0.05) / 100.0)
        p_cont = np.clip(p_intact * p_early + (1.0 - p_intact) * p_bg, 1e-6, 1.0)
        p_cont /= p_cont.sum()
        p_indep = np.clip(p_bg, 1e-6, 1.0)

        # Late carrier expected flank counts under soft posterior weights
        late_counts = wl_v @ fl_clean  # (F,)
        # Evaluate log P(late_counts | p_cont) - log P(late_counts | p_indep)
        llr_l = float((late_counts * (np.log(p_cont) - np.log(p_indep))).sum())
        total_llr += llr_l
        n_used += 1

    return total_llr if n_used > 0 else None


def _chain_order_permutation_p(
    modules_by_epoch: list[ModuleRecord],
    *,
    use_locus: bool = False,
    n_rewire: int = 49,
    seed_token: str = "chain_perm",
) -> float:
    """Combined epoch-order and bridge-rewiring permutation p-value for unanchored chains.

    Tests whether the observed sequential adjacent overlap across epochs exceeds
    scrambled epoch orderings (exact over non-trivial middle/full orderings) and
    locus-relabeled middle-epoch bridge rewirings.
    """
    m = len(modules_by_epoch)
    if m < 3:
        return 1.0

    def _sim(a: ModuleRecord, b: ModuleRecord) -> float:
        return (
            weighted_jaccard_locus(a.w_locus, b.w_locus)
            if use_locus
            else weighted_jaccard_state(a.w_state, b.w_state)
        )

    sim_mat = np.zeros((m, m), dtype=np.float64)
    for i in range(m):
        for j in range(m):
            if i != j:
                sim_mat[i, j] = _sim(modules_by_epoch[i], modules_by_epoch[j])

    def _path_score(order: tuple[int, ...]) -> float:
        steps = [sim_mat[order[k], order[k + 1]] for k in range(len(order) - 1)]
        return 0.5 * float(np.mean(steps)) + 0.5 * float(np.min(steps))

    obs_order = tuple(range(m))
    obs_score = _path_score(obs_order)

    # 1. Exact undirected epoch-ordering permutations (excluding forward and exact reverse)
    rev_order = tuple(reversed(obs_order))
    order_exceed = 0
    order_total = 0
    for perm in permutations(range(m)):
        if perm == obs_order or perm == rev_order:
            continue
        if perm[0] > perm[-1]:
            continue  # deduplicate reversals
        order_total += 1
        if _path_score(perm) >= obs_score - 1e-12:
            order_exceed += 1
    p_order = (order_exceed + 1.0) / (order_total + 1.0)

    # 2. Middle-epoch locus/state-rewiring permutations (guards against accidental overlap)
    rng = np.random.default_rng(_seed_int(seed_token))
    n_loci = len(modules_by_epoch[0].w_locus)
    rewire_exceed = 0
    for _ in range(n_rewire):
        if use_locus:
            perm_vecs = [mod.w_locus.copy() for mod in modules_by_epoch]
            for t in range(1, m - 1):
                perm_vecs[t] = perm_vecs[t][rng.permutation(n_loci)]
            steps = [weighted_jaccard_locus(perm_vecs[k], perm_vecs[k + 1]) for k in range(m - 1)]
        else:
            perm_states = [tuple(arr.copy() for arr in mod.w_state) for mod in modules_by_epoch]
            for t in range(1, m - 1):
                # Permute states within each locus (for allele-turnover null) and across equal-shape loci
                new_t: list[np.ndarray] = []
                for arr in perm_states[t]:
                    if len(arr) > 1:
                        new_t.append(arr[rng.permutation(len(arr))])
                    else:
                        new_t.append(arr.copy())
                perm_states[t] = tuple(new_t)
            steps = [weighted_jaccard_state(perm_states[k], perm_states[k + 1]) for k in range(m - 1)]
        sc = 0.5 * float(np.mean(steps)) + 0.5 * float(np.min(steps))
        if sc >= obs_score - 1e-12:
            rewire_exceed += 1
    p_rewire = (rewire_exceed + 1.0) / (n_rewire + 1.0)
    return float(max(p_order, p_rewire))


def summarize_epoch(
    ep: EpochData,
    thresholds: TrackerThresholds,
    *,
    use_covariates: bool = True,
    hard_binary: bool = False,
    baseline_cache: dict[tuple[str, int, str, int, bool], BaselineFit] | None = None,
    disc_cache_tag: str = "disc",
    rep_cache_tag: str = "rep",
    disc_cache: dict[Any, Any] | None = None,
) -> EpochSummary:
    """Fit discovery composite models (K=0, 1, 2) and score on held-out replication.

    When `baseline_cache` is provided (scoped to a single geographic cohort and covariate
    representation), per-locus background `BaselineFit` results are reused across overlapping
    constellations without altering any numerical output (keyed by
    `(split_tag, epoch, locus_id, cov_dim, hard_binary)`). When `disc_cache` is provided
    (scoped to identical discovery observations per `disc_cache_tag`), discovery-only EM fits,
    standardized residuals, and pairwise Fisher-z matrices are reused across replication splits
    (e.g., `held_all` vs. `fit_only`) bit-for-bit identically.
    """
    loci_d = tuple(_binarize_locus_obs(x) for x in ep.loci_disc) if hard_binary else ep.loci_disc
    loci_r = tuple(_binarize_locus_obs(x) for x in ep.loci_rep) if hard_binary else ep.loci_rep

    n_disc = loci_d[0].ratio_mat.shape[0]
    n_rep = loci_r[0].ratio_mat.shape[0]
    loci_ids = tuple(loc.locus_id for loc in loci_d)

    def _get_baseline(loc: LocusObservation, cov: np.ndarray, *, use_cov: bool, split_tag: str) -> BaselineFit:
        if baseline_cache is None:
            return fit_locus_baseline(loc, cov, use_covariates=use_cov)
        cov_dim = int(cov.shape[1]) if use_cov else 0
        key = (split_tag, int(ep.epoch), loc.locus_id, cov_dim, bool(hard_binary))
        fit = baseline_cache.get(key)
        if fit is None:
            fit = fit_locus_baseline(loc, cov, use_covariates=use_cov)
            baseline_cache[key] = fit
        return fit

    use_cov_eff = bool(use_covariates and ep.cov_disc.shape[1] > 0)
    disc_scope_key = (
        disc_cache_tag,
        int(ep.epoch),
        loci_ids,
        int(n_disc),
        use_cov_eff,
        int(ep.cov_disc.shape[1]) if use_cov_eff else 0,
        bool(hard_binary),
    )

    bundle = disc_cache.get(("disc_bundle", disc_scope_key)) if disc_cache is not None else None
    if bundle is None:
        adj_fits = [_get_baseline(loc, ep.cov_disc, use_cov=use_cov_eff, split_tag=disc_cache_tag) for loc in loci_d]
        adj_b_d = [predict_locus_baseline(f, ep.cov_disc, use_covariates=use_cov_eff) for f in adj_fits]
        adj_mb = [f.mean_beta for f in adj_fits]
        _, _, resid_disc = _precompute_locus_factors(loci_d, adj_b_d)
        ll0_disc = _per_locus_log_l0(loci_d, adj_b_d)
        packed_disc = _pack_loci_for_em(loci_d, adj_b_d, adj_mb, ll0_disc)
        s_max = packed_disc[0].shape[2]
        state_valid = np.zeros((len(loci_d), s_max), dtype=bool)
        for i, loc in enumerate(loci_d):
            state_valid[i, :loc.n_states] = True
        state_chroms = np.array(
            [loc.chrom for loc in loci_d for _ in range(loc.n_states - 1)],
            dtype=np.int64,
        )
        obs_state_disc = np.hstack([
            np.repeat(loc.observed_mask[:, None], loc.n_states - 1, axis=1) for loc in loci_d
        ])
        std_resid_disc = _std_resid_matrix(resid_disc, obs_state_disc)
        pair_zeta_disc, pair_w_disc, pair_z_disc = _epoch_pair_corr_mats(std_resid_disc, obs_state_disc, state_chroms)
        disc_prep = (resid_disc, packed_disc, state_valid, state_chroms)
        bundle = (
            adj_fits, adj_b_d, adj_mb, disc_prep,
            resid_disc, obs_state_disc, state_chroms,
            std_resid_disc, pair_zeta_disc, pair_w_disc, pair_z_disc,
        )
        if disc_cache is not None:
            disc_cache[("disc_bundle", disc_scope_key)] = bundle
    else:
        (
            adj_fits, adj_b_d, adj_mb, disc_prep,
            resid_disc, obs_state_disc, state_chroms,
            std_resid_disc, pair_zeta_disc, pair_w_disc, pair_z_disc,
        ) = bundle

    # 1. Primary baselines & replication packing (shared across K=1 and K=2)
    adj_b_r = [predict_locus_baseline(f, ep.cov_rep, use_covariates=use_cov_eff) for f in adj_fits]
    ll0_rep = _per_locus_log_l0(loci_r, adj_b_r)
    packed_rep = _pack_loci_for_em(loci_r, adj_b_r, adj_mb, ll0_rep)
    adj_k1 = fit_and_score_composite(
        loci_d, loci_r, adj_b_d, adj_b_r, adj_mb,
        k_components=1,
        disc_cache=disc_cache,
        disc_cache_key=("em", disc_scope_key, 1, 2),
        precomputed_disc_prep=disc_prep,
        precomputed_packed_rep=packed_rep,
    )
    total_dll_adj_k1 = adj_k1.ll_rep
    if use_cov_eff and total_dll_adj_k1 < thresholds.theta_adj:
        # Fit unadjusted raw K=1 only when needed (to separate N1 from low power)
        raw_scope_key = (disc_cache_tag, int(ep.epoch), loci_ids, int(n_disc), False, 0, bool(hard_binary))
        raw_bundle = disc_cache.get(("disc_bundle", raw_scope_key)) if disc_cache is not None else None
        if raw_bundle is not None:
            raw_fits, raw_b_d, raw_mb, raw_prep = raw_bundle[0], raw_bundle[1], raw_bundle[2], raw_bundle[3]
        else:
            raw_fits = [_get_baseline(loc, ep.cov_disc, use_cov=False, split_tag=disc_cache_tag) for loc in loci_d]
            raw_b_d = [predict_locus_baseline(f, ep.cov_disc, use_covariates=False) for f in raw_fits]
            raw_mb = [f.mean_beta for f in raw_fits]
            raw_prep = None
        raw_b_r = [predict_locus_baseline(f, ep.cov_rep, use_covariates=False) for f in raw_fits]
        raw_k1 = fit_and_score_composite(
            loci_d, loci_r, raw_b_d, raw_b_r, raw_mb,
            k_components=1,
            max_seeds=1,
            disc_cache=disc_cache,
            disc_cache_key=("em", raw_scope_key, 1, 1),
            precomputed_disc_prep=raw_prep,
        )
        total_dll_raw = raw_k1.ll_rep
    else:
        total_dll_raw = total_dll_adj_k1

    # Expected carrier count per locus/state on replication (using raw epoch frequency)
    eff_carriers_list: list[np.ndarray] = []
    mean_beta_rep_list: list[np.ndarray] = []
    for loc_r in loci_r:
        rf_rep = _get_baseline(loc_r, ep.cov_rep, use_cov=False, split_tag=rep_cache_tag)
        mb_r = rf_rep.mean_beta
        mean_beta_rep_list.append(mb_r)
        n_obs_l = float(loc_r.observed_mask.sum())
        # Expected diploid carrier individuals for each non-bg state
        p_carry_r = mb_r[1:] if loc_r.binary_like else (1.0 - (1.0 - mb_r[1:]) ** 2)
        eff_carriers_list.append(n_obs_l * p_carry_r)

    # Precompute replication residuals for structural coupling, K=2, and cross-epoch tests
    _, _, resid_rep = _precompute_locus_factors(loci_r, adj_b_r)
    obs_state_rep = np.hstack([
        np.repeat(loc.observed_mask[:, None], loc.n_states - 1, axis=1) for loc in loci_r
    ])
    state_offsets: list[tuple[int, int]] = []
    cur = 0
    for loc in loci_r:
        state_offsets.append((cur, cur + loc.n_states - 1))
        cur += loc.n_states - 1

    # 3. Fit K=2 when K=1 clears half the module threshold (or unconditionally if force_k2=True)
    total_dll_k2_vs_k1 = 0.0
    k2_fit: CompositeFit | None = None
    k2_ov_locus = 0.0
    k2_ov_state = 0.0
    k2_excl = 0.0
    k2_modules: tuple[ModuleRecord, ...] = ()
    if total_dll_adj_k1 >= min(0.5 * thresholds.theta_adj, 2.0):
        k2_fit = fit_and_score_composite(
            loci_d, loci_r, adj_b_d, adj_b_r, adj_mb,
            k_components=2,
            k1_fit=adj_k1,
            disc_cache=disc_cache,
            disc_cache_key=("em", disc_scope_key, 2, 2),
            precomputed_disc_prep=disc_prep,
            precomputed_packed_rep=packed_rep,
        )
        total_dll_k2_vs_k1 = k2_fit.ll_rep - adj_k1.ll_rep
        ws0 = tuple(ws[0] for ws in k2_fit.w_state)
        ws1 = tuple(ws[1] for ws in k2_fit.w_state)
        k2_ov_state = weighted_jaccard_state(ws0, ws1)
        k2_ov_locus = weighted_jaccard_locus(k2_fit.w_locus[0], k2_fit.w_locus[1])
        k2_excl = _k2_branch_exclusivity(
            resid_rep, state_offsets, ws0, ws1,
            carrier_weights=k2_fit.post_rep[:, 1] + k2_fit.post_rep[:, 2],
        )
        tmp_k2: list[ModuleRecord] = []
        for comp in range(2):
            ws_c = tuple(ws[comp] for ws in k2_fit.w_state)
            wl_c = k2_fit.w_locus[comp]
            active = tuple(int(i) for i, val in enumerate(wl_c) if float(val) >= thresholds.theta_active_w)
            if len(active) < 2:
                active = tuple(int(i) for i in np.argsort(-wl_c)[:2])
            cmat = _module_coupling_matrix(resid_rep, state_offsets, active, ws_c)
            tmp_k2.append(ModuleRecord(
                epoch=ep.epoch,
                comp_idx=comp,
                rho_rep=float(k2_fit.post_rep[:, comp + 1].mean()),
                w_state=ws_c,
                w_locus=wl_c,
                active_loci=active,
                coupling_mat=cmat,
                post_rep=k2_fit.post_rep[:, comp + 1],
            ))
        k2_modules = tuple(tmp_k2)

    ws_k1 = tuple(ws[0] for ws in adj_k1.w_state)
    wl_k1 = adj_k1.w_locus[0]
    act_k1 = tuple(int(i) for i, val in enumerate(wl_k1) if float(val) >= thresholds.theta_active_w)
    if len(act_k1) < 2:
        act_k1 = tuple(int(i) for i in np.argsort(-wl_k1)[:2])
    cmat_k1 = _module_coupling_matrix(resid_rep, state_offsets, act_k1, ws_k1)
    k1_module = ModuleRecord(
        epoch=ep.epoch,
        comp_idx=0,
        rho_rep=float(adj_k1.post_rep[:, 1].mean()),
        w_state=ws_k1,
        w_locus=wl_k1,
        active_loci=act_k1,
        coupling_mat=cmat_k1,
        post_rep=adj_k1.post_rep[:, 1],
    )

    # 4. Select K in {0, 1, 2} strictly by held-out replication gain
    if total_dll_adj_k1 < thresholds.theta_adj:
        k_sel = 0
        modules: tuple[ModuleRecord, ...] = ()
    elif k2_modules and total_dll_k2_vs_k1 >= thresholds.theta_k2:
        k_sel = 2
        modules = k2_modules
    else:
        k_sel = 1
        modules = (k1_module,)

    # 5. Tier S2 conditional interactions (if supplied)
    s2_sums = tuple(
        score_tier_s2_epoch(sd, sr)
        for sd, sr in zip(ep.s2_disc, ep.s2_rep, strict=True)
    )

    # Precompute cached replication standardized residuals and exact-mask pairwise Fisher-z matrices once
    std_resid_rep = _std_resid_matrix(resid_rep, obs_state_rep)
    pair_zeta_rep, pair_w_rep, pair_z_rep = _epoch_pair_corr_mats(std_resid_rep, obs_state_rep, state_chroms)

    return EpochSummary(
        epoch=ep.epoch,
        n_disc=n_disc,
        n_rep=n_rep,
        total_dll_raw_k1=float(total_dll_raw),
        total_dll_adj_k1=float(total_dll_adj_k1),
        total_dll_adj_k2_vs_k1=float(total_dll_k2_vs_k1),
        mean_dll_raw_k1=float(total_dll_raw / max(n_rep, 1)),
        mean_dll_adj_k1=float(total_dll_adj_k1 / max(n_rep, 1)),
        k_selected=k_sel,
        modules=modules,
        k2_overlap_locus=float(k2_ov_locus),
        k2_overlap_state=float(k2_ov_state),
        k2_exclusivity_rep=float(k2_excl),
        mean_beta_rep=tuple(mean_beta_rep_list),
        eff_carriers_rep=tuple(eff_carriers_list),
        s2_summaries=s2_sums,
        k1_module=k1_module,
        k2_modules=k2_modules,
        resid_disc=resid_disc,
        resid_rep=resid_rep,
        obs_state_disc=obs_state_disc,
        obs_state_rep=obs_state_rep,
        state_chroms=state_chroms,
        std_resid_disc=std_resid_disc,
        std_resid_rep=std_resid_rep,
        pair_zeta_disc=pair_zeta_disc,
        pair_w_disc=pair_w_disc,
        pair_z_disc=pair_z_disc,
        pair_zeta_rep=pair_zeta_rep,
        pair_w_rep=pair_w_rep,
        pair_z_rep=pair_z_rep,
    )


def _best_module_pair(mods_a: tuple[ModuleRecord, ...], mods_b: tuple[ModuleRecord, ...]) -> tuple[float, float, float]:
    """Max `(J_state, J_locus, Phi_struct)` across module pairs from two epochs."""
    if not mods_a or not mods_b:
        return 0.0, 0.0, 0.0
    best_s, best_l, best_iso = 0.0, 0.0, 0.0
    for ma in mods_a:
        for mb in mods_b:
            js = weighted_jaccard_state(ma.w_state, mb.w_state)
            jl = weighted_jaccard_locus(ma.w_locus, mb.w_locus)
            iso = structural_isomorphism(ma.coupling_mat, mb.coupling_mat)
            if js > best_s:
                best_s = js
            if jl > best_l:
                best_l = jl
            if iso > best_iso:
                best_iso = iso
    return best_s, best_l, best_iso


def _module_private_signals(
    resid: np.ndarray,
    obs_state: np.ndarray,
    loci: tuple[LocusObservation, ...],
    w_state_0: tuple[np.ndarray, ...],
    w_state_1: tuple[np.ndarray, ...],
    *,
    min_priv_w: float = 0.08,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, float, float]:
    """Build per-individual private branch residual signals and exact observed masks.

    Only genuinely active private loci (`sum(priv) >= min_priv_w`) contribute to the
    signal and observed mask so tiny decoy background loadings cannot fabricate joint
    observability when the true parent blocks never overlap in an epoch.
    """
    n = resid.shape[0]
    sig0 = np.zeros(n, dtype=np.float64)
    sig1 = np.zeros(n, dtype=np.float64)
    obs0 = np.zeros(n, dtype=bool)
    obs1 = np.zeros(n, dtype=bool)
    tot0 = 0.0
    tot1 = 0.0
    cur = 0
    for loc_i, loc in enumerate(loci):
        lo, hi = cur, cur + loc.n_states - 1
        cur = hi
        w0 = w_state_0[loc_i]
        w1 = w_state_1[loc_i]
        priv0 = np.maximum(0.0, w0 - w1)
        priv1 = np.maximum(0.0, w1 - w0)
        p0_sum = float(priv0.sum())
        p1_sum = float(priv1.sum())
        if p0_sum >= min_priv_w:
            sig0 += resid[:, lo:hi] @ priv0
            obs0 |= obs_state[:, lo]
            tot0 += p0_sum
        if p1_sum >= min_priv_w:
            sig1 += resid[:, lo:hi] @ priv1
            obs1 |= obs_state[:, lo]
            tot1 += p1_sum
    return sig0, sig1, obs0, obs1, tot0, tot1


def _cross_module_coupling_stats(
    s: EpochSummary,
    loci_rep: tuple[LocusObservation, ...],
    mod_a: ModuleRecord,
    mod_b: ModuleRecord,
    *,
    carrier_weights: np.ndarray | None = None,
    min_priv_w: float = 0.08,
) -> tuple[CorrStats | None, float]:
    """Exact-mask PC-adjusted correlation stats between two module signatures on cached `EpochSummary`.

    Returns `(stats_or_none, joint_obs_neff)` so callers distinguish genuine low variance
    (observed loci, unmutated rare branch) from missing joint observations (`joint_obs_neff < floor`).
    """
    if s.resid_rep is None or s.obs_state_rep is None:
        return None, 0.0
    sig0, sig1, obs0, obs1, tot0, tot1 = _module_private_signals(
        s.resid_rep, s.obs_state_rep, loci_rep, mod_a.w_state, mod_b.w_state,
        min_priv_w=min_priv_w,
    )
    if tot0 < 1e-6 or tot1 < 1e-6:
        return None, 0.0
    valid = obs0 & obs1
    if carrier_weights is not None:
        wv = np.where(valid, np.clip(carrier_weights, 0.0, 3.0), 0.0)
        ws = float(wv.sum())
        wsq = float((wv * wv).sum())
        neff_mask = (ws * ws / wsq) if (ws > 1e-6 and wsq > 1e-9) else 0.0
        return _weighted_corr_stats(sig0, sig1, carrier_weights, valid), neff_mask
    return _corr_stats(sig0, sig1, valid), float(valid.sum())


def _neff_positive(centered: np.ndarray) -> float:
    """Kish effective count of positive-residual carriers (exact k for binary k-of-N rare indicators)."""
    pos = np.maximum(centered, 0.0)
    s = float(pos.sum())
    sq = float((pos * pos).sum())
    return float((s * s) / sq) if (s > 1e-9 and sq > 1e-12) else 0.0


def _corr_stats(
    x: np.ndarray,
    y: np.ndarray,
    valid: np.ndarray,
    *,
    min_n: int = 12,
) -> CorrStats | None:
    """Exact-mask Fisher-z correlation sufficient statistics; returns `None` when underpowered."""
    n_v = int(valid.sum())
    if n_v < min_n:
        return None
    xv = x[valid]
    yv = y[valid]
    dx = xv - xv.mean()
    dy = yv - yv.mean()
    vx = float(dx @ dx)
    vy = float(dy @ dy)
    if vx < 1e-12 or vy < 1e-12:
        return None
    r_raw = float(dx @ dy) / math.sqrt(vx * vy)
    r = -0.995 if r_raw < -0.995 else (0.995 if r_raw > 0.995 else r_raw)
    zeta = float(math.atanh(r))
    w = float(max(n_v - 3, 1))
    min_car = min(_neff_positive(dx), _neff_positive(dy))
    return CorrStats(
        zeta=zeta,
        w=w,
        z=float(zeta * math.sqrt(w)),
        n_eff=float(n_v),
        min_block_carriers=float(min_car),
    )


def _weighted_corr_stats(
    x: np.ndarray,
    y: np.ndarray,
    weights: np.ndarray,
    valid: np.ndarray,
    *,
    min_neff: float = 10.0,
) -> CorrStats | None:
    """Carrier-weighted Fisher-z stats with Kish effective sample size; returns `None` when underpowered."""
    wv = np.where(valid, np.clip(weights, 0.0, 3.0), 0.0)
    w_sum = float(wv.sum())
    w_sq = float((wv * wv).sum())
    if w_sum < 1e-6 or w_sq < 1e-9:
        return None
    n_eff = (w_sum * w_sum) / w_sq
    if n_eff < min_neff:
        return None
    mx = float((wv @ x) / w_sum)
    my = float((wv @ y) / w_sum)
    dx = x - mx
    dy = y - my
    vx = float(wv @ (dx * dx))
    vy = float(wv @ (dy * dy))
    if vx < 1e-12 or vy < 1e-12:
        return None
    r_raw = float(wv @ (dx * dy)) / math.sqrt(vx * vy)
    r = -0.995 if r_raw < -0.995 else (0.995 if r_raw > 0.995 else r_raw)
    zeta = float(math.atanh(r))
    w = float(max(n_eff - 3.0, 1.0))
    return CorrStats(zeta=zeta, w=w, z=float(zeta * math.sqrt(w)), n_eff=float(n_eff))


def _ivw_pool(per_t: list[CorrStats | None]) -> CorrStats | None:
    """Inverse-variance-weighted pooled Fisher-z effect size across observed epochs."""
    vals = [s for s in per_t if s is not None and s.w > 0.0]
    if not vals:
        return None
    w_tot = float(sum(s.w for s in vals))
    if w_tot <= 0.0:
        return None
    zeta_p = float(sum(s.w * s.zeta for s in vals) / w_tot)
    n_eff_tot = float(sum(s.n_eff for s in vals))
    car_tot = float(sum(s.min_block_carriers for s in vals))
    return CorrStats(
        zeta=zeta_p,
        w=w_tot,
        z=float(zeta_p * math.sqrt(w_tot)),
        n_eff=n_eff_tot,
        min_block_carriers=car_tot,
    )


def _fisher_diff_z(early: CorrStats | None, late: CorrStats | None) -> float | None:
    """Two-sample Fisher-z test of effect-size change `(zeta_late - zeta_early) / SE`."""
    if early is None or late is None or early.w <= 0.0 or late.w <= 0.0:
        return None
    se = math.sqrt((1.0 / early.w) + (1.0 / late.w))
    return float((late.zeta - early.zeta) / se)


def _std_resid_matrix(
    resid: np.ndarray,
    obs: np.ndarray,
    *,
    min_sd: float = 0.02,
    min_max_abs: float = 0.15,
    min_pos_count: int = 3,
    min_pos_val: float = 0.10,
) -> np.ndarray:
    """Standardize each observed state residual column with genuine carrier variation.

    Columns lacking actual carrier variance (e.g., 0-carrier rare loci whose tiny residual
    spread `sd ~ 0.002` reflects only sequencing-depth prior shrinkage) are left at `0.0`
    so missingness depth cannot be inflated into unit-variance spurious correlations.
    """
    out = np.zeros_like(resid, dtype=np.float64)
    for j in range(resid.shape[1]):
        m = obs[:, j]
        if int(m.sum()) < 10:
            continue
        col = resid[m, j]
        centered = col - float(col.mean())
        sd = float(centered.std())
        if (
            sd >= min_sd
            and float(np.abs(centered).max()) >= min_max_abs
            and int((centered >= min_pos_val).sum()) >= min_pos_count
        ):
            out[m, j] = centered / sd
    return out


def _epoch_pair_corr_mats(
    std_r: np.ndarray,
    obs: np.ndarray,
    chroms: np.ndarray,
    *,
    min_n: int = 12,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Exact-mask vectorized cross-chromosome pairwise `(zeta, w, z)` matrices `(U, U)`.

    Preserves exact pairwise missing-data masks (`obs[:, i] & obs[:, j]`) via BLAS
    matrix products (`M^T M`, `X^T M`, `X2^T M`, `X^T X`) with zero within-chrom entries.
    """
    u = std_r.shape[1]
    if u == 0:
        empty = np.zeros((0, 0), dtype=np.float64)
        return empty, empty, empty
    m_f = obs.astype(np.float64, copy=False)
    x = np.where(obs, std_r, 0.0)
    x2 = x * x

    n_ij = m_f.T @ m_f
    sx = x.T @ m_f
    sy = sx.T
    sxx = x2.T @ m_f
    syy = sxx.T
    sxy = x.T @ x

    n_safe = np.maximum(n_ij, 1.0)
    vx = sxx - (sx * sx) / n_safe
    vy = syy - (sy * sy) / n_safe
    cov = sxy - (sx * sy) / n_safe
    diff_chr = chroms[:, None] != chroms[None, :]
    valid = diff_chr & (n_ij >= float(min_n)) & (vx > 1e-12) & (vy > 1e-12)

    denom = np.sqrt(np.where(valid, vx * vy, 1.0))
    r = np.where(valid, np.clip(cov / denom, -0.995, 0.995), 0.0)
    zeta = np.where(valid, np.arctanh(r), 0.0)
    w = np.where(valid, np.maximum(n_ij - 3.0, 1.0), 0.0)
    z = zeta * np.sqrt(w)
    # Enforce exact symmetry and zero diagonal
    zeta = 0.5 * (zeta + zeta.T)
    w = 0.5 * (w + w.T)
    z = 0.5 * (z + z.T)
    np.fill_diagonal(zeta, 0.0)
    np.fill_diagonal(w, 0.0)
    np.fill_diagonal(z, 0.0)
    return zeta, w, z


def _block_signal(std_r: np.ndarray, obs: np.ndarray, cols: tuple[int, ...]) -> tuple[np.ndarray, np.ndarray]:
    """Composite standardized residual sum strictly over carrier-active columns.

    Zeroed columns (lacking genuine carrier variance in `_std_resid_matrix`) are excluded
    from both the signal sum and the observation mask so non-carrier observations at
    inactive rare loci cannot fabricate powered zero-correlation cuts. Multi-locus blocks
    require at least half of their constituent loci to be active in the epoch.
    """
    n = std_r.shape[0]
    act_cols = [c for c in cols if bool(np.any(std_r[:, c] != 0.0))]
    min_active = 1 if len(cols) <= 1 else max(1, (len(cols) + 1) // 2)
    if len(act_cols) < min_active:
        return np.zeros(n, dtype=np.float64), np.zeros(n, dtype=bool)
    if len(act_cols) == 1:
        c = act_cols[0]
        return std_r[:, c], obs[:, c]
    sub_r = std_r[:, act_cols]
    sub_o = obs[:, act_cols]
    return sub_r.sum(axis=1), sub_o.any(axis=1)


def _ivw_pair_z_mat(
    zeta_mats: list[np.ndarray],
    w_mats: list[np.ndarray],
    epochs_idx: tuple[int, ...],
) -> np.ndarray:
    """Pooled inverse-variance-weighted pairwise Fisher-z matrix across `epochs_idx`."""
    w_sum = sum(w_mats[t] for t in epochs_idx)
    wz_sum = sum(w_mats[t] * zeta_mats[t] for t in epochs_idx)
    valid = w_sum > 0.0
    zeta_p = np.where(valid, wz_sum / np.where(valid, w_sum, 1.0), 0.0)
    return np.where(valid, zeta_p * np.sqrt(np.where(valid, w_sum, 0.0)), 0.0)


def _ivw_within_block(
    zeta_mats: list[np.ndarray],
    w_mats: list[np.ndarray],
    epochs_idx: tuple[int, ...],
    cols: tuple[int, ...],
) -> tuple[float, float] | None:
    """Mean pairwise IVW z-score and min pairwise weight inside a block across `epochs_idx`.

    Returns `None` if any cross-chromosome pair in the block lacks observations.
    """
    if len(cols) < 2:
        return None
    pair_zs: list[float] = []
    min_w = math.inf
    for a, b in combinations(cols, 2):
        w_ab = float(sum(float(w_mats[t][a, b]) for t in epochs_idx))
        if w_ab <= 0.0:
            return None
        zeta_ab = float(sum(float(w_mats[t][a, b]) * float(zeta_mats[t][a, b]) for t in epochs_idx) / w_ab)
        pair_zs.append(zeta_ab * math.sqrt(w_ab))
        if w_ab < min_w:
            min_w = w_ab
    if not pair_zs:
        return None
    return float(np.mean(pair_zs)), float(min_w)


def _ivw_between_blocks(
    std_rs: list[np.ndarray],
    obs_list: list[np.ndarray],
    epochs_idx: tuple[int, ...],
    s1: tuple[int, ...],
    s2: tuple[int, ...],
) -> tuple[CorrStats | None, list[CorrStats | None]]:
    """Exact-mask within-epoch IVW pooled block-to-block correlation stats across `epochs_idx`."""
    per_t: list[CorrStats | None] = []
    for t in epochs_idx:
        u1, m1 = _block_signal(std_rs[t], obs_list[t], s1)
        u2, m2 = _block_signal(std_rs[t], obs_list[t], s2)
        per_t.append(_corr_stats(u1, u2, m1 & m2))
    return _ivw_pool(per_t), per_t


def _ivw_branch_excl(
    std_rs: list[np.ndarray],
    obs_list: list[np.ndarray],
    epochs_idx: tuple[int, ...],
    a_sh: tuple[int, ...],
    p1: tuple[int, ...],
    p2: tuple[int, ...],
) -> CorrStats | None:
    """Exact-mask within-epoch IVW carrier-weighted exclusivity stats between `p1` and `p2`."""
    per_t: list[CorrStats | None] = []
    for t in epochs_idx:
        u_sh, m_sh = _block_signal(std_rs[t], obs_list[t], a_sh)
        u1, m1 = _block_signal(std_rs[t], obs_list[t], p1)
        u2, m2 = _block_signal(std_rs[t], obs_list[t], p2)
        w_car = np.where(m_sh, np.clip(u_sh, 0.0, 3.0), 0.0)
        per_t.append(_weighted_corr_stats(u1, u2, w_car, m_sh & m1 & m2))
    return _ivw_pool(per_t)


def _select_distinct_chrom_states(score_vec: np.ndarray, chroms: np.ndarray, max_m: int, min_score: float) -> list[int]:
    """Pick up to `max_m` top-scoring states with strictly distinct chromosomes."""
    order = np.argsort(-score_vec)
    picked: list[int] = []
    used_c: set[int] = set()
    for idx in order.tolist():
        if float(score_vec[idx]) < min_score:
            break
        c = int(chroms[idx])
        if c in used_c:
            continue
        used_c.add(c)
        picked.append(idx)
        if len(picked) >= max_m:
            break
    return picked


def _extract_cached_pair_views(
    sums: list[EpochSummary],
) -> tuple[
    np.ndarray,
    list[np.ndarray], list[np.ndarray],
    list[np.ndarray], list[np.ndarray],
    list[np.ndarray], list[np.ndarray],
    list[np.ndarray], list[np.ndarray],
] | None:
    """Fetch (or compute once if absent) standardized residuals and exact-mask pair matrices."""
    if any(s.resid_disc is None or s.resid_rep is None or s.obs_state_disc is None or s.obs_state_rep is None or s.state_chroms is None for s in sums):
        return None
    chroms = sums[0].state_chroms
    assert chroms is not None
    std_d: list[np.ndarray] = []
    std_r: list[np.ndarray] = []
    obs_d: list[np.ndarray] = []
    obs_r: list[np.ndarray] = []
    zeta_d: list[np.ndarray] = []
    w_d: list[np.ndarray] = []
    zeta_r: list[np.ndarray] = []
    w_r: list[np.ndarray] = []
    for s in sums:
        od = s.obs_state_disc
        or_ = s.obs_state_rep
        assert od is not None and or_ is not None and s.resid_disc is not None and s.resid_rep is not None
        sd = s.std_resid_disc if s.std_resid_disc is not None else _std_resid_matrix(s.resid_disc, od)
        sr = s.std_resid_rep if s.std_resid_rep is not None else _std_resid_matrix(s.resid_rep, or_)
        if s.pair_zeta_disc is not None and s.pair_w_disc is not None:
            zd, wd = s.pair_zeta_disc, s.pair_w_disc
        else:
            zd, wd, _ = _epoch_pair_corr_mats(sd, od, chroms)
        if s.pair_zeta_rep is not None and s.pair_w_rep is not None:
            zr, wr = s.pair_zeta_rep, s.pair_w_rep
        else:
            zr, wr, _ = _epoch_pair_corr_mats(sr, or_, chroms)
        std_d.append(sd)
        std_r.append(sr)
        obs_d.append(od)
        obs_r.append(or_)
        zeta_d.append(zd)
        w_d.append(wd)
        zeta_r.append(zr)
        w_r.append(wr)
    return chroms, std_d, std_r, obs_d, obs_r, zeta_d, w_d, zeta_r, w_r


class _CrossEpochDiscMemo:
    """Bit-preserving discovery memo for transposed `_block_signal` and IVW block stats."""

    __slots__ = (
        "std_t",
        "obs_t",
        "active",
        "zero_f",
        "zero_b",
        "block_cache",
        "between_cache",
        "branch_excl_cache",
    )

    def __init__(self, std_list: list[np.ndarray], obs_list: list[np.ndarray]) -> None:
        self.std_t = [np.ascontiguousarray(s.T) for s in std_list]
        self.obs_t = [np.ascontiguousarray(o.T) for o in obs_list]
        self.active = [
            tuple(bool(np.any(st[c] != 0.0)) for c in range(st.shape[0]))
            for st in self.std_t
        ]
        self.zero_f = [np.zeros(s.shape[0], dtype=np.float64) for s in std_list]
        self.zero_b = [np.zeros(s.shape[0], dtype=bool) for s in std_list]
        self.block_cache: dict[tuple[int, tuple[int, ...]], tuple[np.ndarray, np.ndarray]] = {}
        self.between_cache: dict[
            tuple[tuple[int, ...], tuple[int, ...], tuple[int, ...]],
            tuple[CorrStats | None, list[CorrStats | None]],
        ] = {}
        self.branch_excl_cache: dict[
            tuple[tuple[int, ...], tuple[int, ...], tuple[int, ...], tuple[int, ...]],
            CorrStats | None,
        ] = {}

    def block_signal(self, t: int, cols: tuple[int, ...]) -> tuple[np.ndarray, np.ndarray]:
        act = self.active[t]
        act_cols = tuple(c for c in cols if act[c])
        min_active = 1 if len(cols) <= 1 else max(1, (len(cols) + 1) // 2)
        if len(act_cols) < min_active:
            return self.zero_f[t], self.zero_b[t]
        if len(act_cols) == 1:
            c = act_cols[0]
            return self.std_t[t][c], self.obs_t[t][c]
        key = (t, act_cols)
        hit = self.block_cache.get(key)
        if hit is not None:
            return hit
        st = self.std_t[t]
        ot = self.obs_t[t]
        # Sequential left-to-right sum matches `std_r[:, act_cols].sum(axis=1)` bit-for-bit
        u = st[act_cols[0]].copy()
        m = ot[act_cols[0]].copy()
        for c in act_cols[1:]:
            u += st[c]
            m |= ot[c]
        res = (u, m)
        if len(act_cols) <= 4 and len(self.block_cache) < 512:
            self.block_cache[key] = res
        return res

    def ivw_between(
        self,
        epochs_idx: tuple[int, ...],
        s1: tuple[int, ...],
        s2: tuple[int, ...],
    ) -> tuple[CorrStats | None, list[CorrStats | None]]:
        key = (epochs_idx, s1, s2)
        hit = self.between_cache.get(key)
        if hit is not None:
            return hit
        per_t: list[CorrStats | None] = []
        for t in epochs_idx:
            u1, m1 = self.block_signal(t, s1)
            u2, m2 = self.block_signal(t, s2)
            per_t.append(_corr_stats(u1, u2, m1 & m2))
        res = (_ivw_pool(per_t), per_t)
        self.between_cache[key] = res
        return res

    def ivw_branch_excl(
        self,
        epochs_idx: tuple[int, ...],
        a_sh: tuple[int, ...],
        p1: tuple[int, ...],
        p2: tuple[int, ...],
    ) -> CorrStats | None:
        key = (epochs_idx, a_sh, p1, p2)
        if key in self.branch_excl_cache:
            return self.branch_excl_cache[key]
        per_t: list[CorrStats | None] = []
        for t in epochs_idx:
            u_sh, m_sh = self.block_signal(t, a_sh)
            u1, m1 = self.block_signal(t, p1)
            u2, m2 = self.block_signal(t, p2)
            w_car = np.where(m_sh, np.clip(u_sh, 0.0, 3.0), 0.0)
            per_t.append(_weighted_corr_stats(u1, u2, w_car, m_sh & m1 & m2))
        res = _ivw_pool(per_t)
        self.branch_excl_cache[key] = res
        return res


def _nominate_cross_epoch_fusion(
    views: tuple[
        np.ndarray,
        list[np.ndarray], list[np.ndarray],
        list[np.ndarray], list[np.ndarray],
        list[np.ndarray], list[np.ndarray],
        list[np.ndarray], list[np.ndarray],
    ],
    *,
    _disc_memo: _CrossEpochDiscMemo | None = None,
    _disc_cache: dict[str, Any] | None = None,
) -> dict[str, Any] | None:
    """Threshold-independent discovery nomination and exact held-out replication stats for Fusion (`H3`)."""
    chroms, std_d, std_r, obs_d, obs_r, zeta_d, w_d, zeta_r, w_r = views
    if _disc_cache is not None and "fusion" in _disc_cache:
        best_disc = _disc_cache["fusion"]
    else:
        z_late_d = _ivw_pair_z_mat(zeta_d, w_d, (2, 3, 4))
        pos_deg_late = np.maximum(0.0, z_late_d - 1.0).sum(axis=1)
        cand = _select_distinct_chrom_states(pos_deg_late, chroms, max_m=8, min_score=1.2)
        if len(cand) < 4:
            if _disc_cache is not None:
                _disc_cache["fusion"] = None
            return None

        memo = _disc_memo if _disc_memo is not None else _CrossEpochDiscMemo(std_d, obs_d)

        def _eval_disc_bipartition(s1: tuple[int, ...], s2: tuple[int, ...]) -> float | None:
            w1 = _ivw_within_block(zeta_d, w_d, (0, 1), s1)
            w2 = _ivw_within_block(zeta_d, w_d, (0, 1), s2)
            if w1 is None or w2 is None or min(w1[1], w2[1]) < 60.0 or min(w1[0], w2[0]) < 1.3:
                return None
            be_d, be_d_list = memo.ivw_between((0, 1), s1, s2)
            if be_d is None or be_d.w < 60.0:
                return None
            t0_d = be_d_list[0]
            if t0_d is None or t0_d.w < 20.0:
                return None
            if be_d.z > 1.2 or t0_d.z > 1.8:
                return None
            bl_d, _ = memo.ivw_between((2, 3, 4), s1, s2)
            if bl_d is None or bl_d.w < 60.0:
                return None
            if bl_d.z < 2.5 or bl_d.zeta <= 0.0 or be_d.zeta > 0.35 * bl_d.zeta:
                return None
            z_diff_d = _fisher_diff_z(be_d, bl_d)
            if z_diff_d is None or z_diff_d < 1.8:
                return None
            return float(min(w1[0], w2[0], z_diff_d))

        best_disc: tuple[float, tuple[int, ...], tuple[int, ...]] | None = None
        m = len(cand)
        for sz in range(2, m // 2 + 1):
            for s1_idx in combinations(range(m), sz):
                if 2 * sz == m and s1_idx[0] != 0:
                    continue
                s1 = tuple(cand[i] for i in s1_idx)
                s2 = tuple(cand[i] for i in range(m) if i not in s1_idx)
                sc_d = _eval_disc_bipartition(s1, s2)
                if sc_d is not None and (best_disc is None or sc_d > best_disc[0]):
                    best_disc = (sc_d, s1, s2)

        if m > 4:
            for sz_each in (2, 3):
                if 2 * sz_each > m:
                    continue
                for sub in combinations(cand[:min(m, 7)], 2 * sz_each):
                    for s1_i in combinations(range(2 * sz_each), sz_each):
                        if s1_i[0] != 0:
                            continue
                        s1 = tuple(sub[i] for i in s1_i)
                        s2 = tuple(sub[i] for i in range(2 * sz_each) if i not in s1_i)
                        sc_d = _eval_disc_bipartition(s1, s2)
                        if sc_d is not None and (best_disc is None or sc_d > best_disc[0]):
                            best_disc = (sc_d, s1, s2)

        if _disc_cache is not None:
            _disc_cache["fusion"] = best_disc

    if best_disc is None:
        return None

    _, s1_star, s2_star = best_disc
    # Strictly evaluate frozen discovery bipartition on held-out replication
    w1_r = _ivw_within_block(zeta_r, w_r, (0, 1), s1_star)
    w2_r = _ivw_within_block(zeta_r, w_r, (0, 1), s2_star)
    be_r, be_r_list = _ivw_between_blocks(std_r, obs_r, (0, 1), s1_star, s2_star)
    bl_r, _ = _ivw_between_blocks(std_r, obs_r, (2, 3, 4), s1_star, s2_star)
    z_diff_r = _fisher_diff_z(be_r, bl_r)
    return {
        "s1_size": len(s1_star),
        "s2_size": len(s2_star),
        "s1_chroms": sorted(int(chroms[i]) for i in s1_star),
        "s2_chroms": sorted(int(chroms[i]) for i in s2_star),
        "w1_r": w1_r,
        "w2_r": w2_r,
        "be_r": be_r,
        "t0_r": be_r_list[0],
        "bl_r": bl_r,
        "z_diff_r": z_diff_r,
    }


def _score_fusion_from_cache(
    cand: dict[str, Any] | None,
    thresholds: TrackerThresholds,
) -> tuple[float, dict[str, Any]]:
    """Apply Fusion (`H3`) observability and Fisher-z effect-size change thresholds to cached stats."""
    if cand is None:
        return 0.0, {}
    w1_r: tuple[float, float] | None = cand["w1_r"]
    w2_r: tuple[float, float] | None = cand["w2_r"]
    be_r: CorrStats | None = cand["be_r"]
    t0_r: CorrStats | None = cand["t0_r"]
    bl_r: CorrStats | None = cand["bl_r"]
    z_diff_r: float | None = cand["z_diff_r"]

    diag: dict[str, Any] = {
        "pair_fusion": True,
        "s1_size": cand["s1_size"],
        "s2_size": cand["s2_size"],
        "z_w1_early_r": None if w1_r is None else round(w1_r[0], 3),
        "z_w2_early_r": None if w2_r is None else round(w2_r[0], 3),
        "w_bet_early_r": None if be_r is None else round(be_r.w, 1),
        "w_bet_late_r": None if bl_r is None else round(bl_r.w, 1),
        "zeta_bet_early_r": None if be_r is None else round(be_r.zeta, 4),
        "zeta_bet_late_r": None if bl_r is None else round(bl_r.zeta, 4),
        "z_bet_early_r": None if be_r is None else round(be_r.z, 3),
        "z_bet_t0_r": None if t0_r is None else round(t0_r.z, 3),
        "z_bet_late_r": None if bl_r is None else round(bl_r.z, 3),
        "z_diff_r": None if z_diff_r is None else round(z_diff_r, 3),
    }
    if (
        w1_r is None
        or w2_r is None
        or be_r is None
        or t0_r is None
        or bl_r is None
        or z_diff_r is None
    ):
        return 0.0, diag

    # Explicit observability / minimum joint sample & carrier weight gates
    if (
        min(w1_r[1], w2_r[1], be_r.w, bl_r.w) < thresholds.min_pair_w
        or t0_r.w < 25.0
        or min(be_r.min_block_carriers, bl_r.min_block_carriers) < thresholds.min_cut_carriers
    ):
        return 0.0, diag

    if (
        min(w1_r[0], w2_r[0]) >= thresholds.theta_pair_within
        and be_r.z <= thresholds.theta_pair_early_max
        and t0_r.z <= thresholds.theta_pair_early_max + 0.8
        and bl_r.zeta > 0.0
        and be_r.zeta <= 0.35 * bl_r.zeta
        and bl_r.z >= thresholds.theta_pair_late_min
        and z_diff_r >= thresholds.theta_pair_jump
    ):
        score = min(w1_r[0], w2_r[0], z_diff_r) / 3.0
        return float(score), diag
    return 0.0, diag


def _nominate_cross_epoch_branching(
    views: tuple[
        np.ndarray,
        list[np.ndarray], list[np.ndarray],
        list[np.ndarray], list[np.ndarray],
        list[np.ndarray], list[np.ndarray],
        list[np.ndarray], list[np.ndarray],
    ],
    *,
    _disc_memo: _CrossEpochDiscMemo | None = None,
    _disc_cache: dict[str, Any] | None = None,
) -> dict[str, Any] | None:
    """Threshold-independent discovery nomination and exact held-out replication stats for Branching (`H2a`)."""
    chroms, std_d, std_r, obs_d, obs_r, zeta_d, w_d, zeta_r, w_r = views
    if _disc_cache is not None and "branching" in _disc_cache:
        best_disc = _disc_cache["branching"]
    else:
        z_early_d = _ivw_pair_z_mat(zeta_d, w_d, (0, 1))
        z_late_d = _ivw_pair_z_mat(zeta_d, w_d, (2, 3, 4))
        deg_e = np.maximum(0.0, z_early_d - 1.0).sum(axis=1)
        deg_l = np.maximum(0.0, z_late_d - 1.0).sum(axis=1)

        anc_pool = _select_distinct_chrom_states(deg_e, chroms, max_m=6, min_score=1.2)
        if len(anc_pool) < 2:
            if _disc_cache is not None:
                _disc_cache["branching"] = None
            return None
        shared_cands = [i for i in anc_pool if float(deg_l[i]) >= 1.0]
        if not shared_cands:
            if _disc_cache is not None:
                _disc_cache["branching"] = None
            return None
        shared_cands.sort(key=lambda i: -(float(deg_e[i]) + float(deg_l[i])))
        shared_cands = shared_cands[:3]

        sh_sets: list[tuple[int, ...]] = [(i,) for i in shared_cands[:2]]
        if len(shared_cands) >= 2:
            sh_sets.append((shared_cands[0], shared_cands[1]))

        anc_tuple = tuple(anc_pool[:min(len(anc_pool), 4)])
        anc_d = _ivw_within_block(zeta_d, w_d, (0, 1), anc_tuple)
        if anc_d is None or anc_d[1] < 60.0 or anc_d[0] < 1.5:
            if _disc_cache is not None:
                _disc_cache["branching"] = None
            return None

        memo = _disc_memo if _disc_memo is not None else _CrossEpochDiscMemo(std_d, obs_d)
        best_disc: tuple[float, tuple[int, ...], tuple[int, ...], tuple[int, ...], tuple[int, ...]] | None = None
        for a_sh in sh_sets:
            sh_chroms = {int(chroms[i]) for i in a_sh}
            att_scores = np.array([
                float(np.mean([z_late_d[a, j] for a in a_sh])) if int(chroms[j]) not in sh_chroms else -10.0
                for j in range(len(chroms))
            ])
            priv_cands = _select_distinct_chrom_states(att_scores, chroms, max_m=6, min_score=1.2)
            if len(priv_cands) < 2:
                continue
            m_p = len(priv_cands)
            max_sz = min(3, m_p - 1)
            for sz1 in range(1, max_sz + 1):
                for p1_idx in combinations(range(m_p), sz1):
                    p1 = tuple(priv_cands[k] for k in p1_idx)
                    att1_l_d, _ = memo.ivw_between((2, 3, 4), a_sh, p1)
                    if att1_l_d is None or att1_l_d.w < 60.0 or att1_l_d.z < 1.8 or att1_l_d.zeta <= 0.0:
                        continue
                    att1_e_d, _ = memo.ivw_between((0, 1), a_sh, p1)
                    if att1_e_d is None or att1_e_d.w < 60.0:
                        continue
                    z_da1_d = _fisher_diff_z(att1_e_d, att1_l_d)
                    rem = [k for k in range(m_p) if k not in p1_idx]
                    for sz2 in range(1, min(3, len(rem)) + 1):
                        if sz2 < sz1:
                            continue
                        for p2_idx in combinations(rem, sz2):
                            if sz1 == sz2 and p2_idx[0] < p1_idx[0]:
                                continue
                            p2 = tuple(priv_cands[k] for k in p2_idx)
                            att2_l_d, _ = memo.ivw_between((2, 3, 4), a_sh, p2)
                            if att2_l_d is None or att2_l_d.w < 60.0 or att2_l_d.z < 1.8 or att2_l_d.zeta <= 0.0:
                                continue
                            att2_e_d, _ = memo.ivw_between((0, 1), a_sh, p2)
                            if att2_e_d is None or att2_e_d.w < 60.0:
                                continue
                            p12_l_d, _ = memo.ivw_between((2, 3, 4), p1, p2)
                            if p12_l_d is None or p12_l_d.z > 0.8:
                                continue
                            ex_l_d = memo.ivw_branch_excl((2, 3, 4), a_sh, p1, p2)
                            if ex_l_d is None or ex_l_d.w < 18.0 or ex_l_d.z > -1.5 or ex_l_d.zeta >= 0.0:
                                continue

                            ex_e_d = memo.ivw_branch_excl((0, 1), a_sh, p1, p2)
                            z_da2_d = _fisher_diff_z(att2_e_d, att2_l_d)
                            z_dex_d = _fisher_diff_z(ex_e_d, ex_l_d) if (ex_e_d is not None and ex_e_d.w >= 18.0) else None

                            # Reject if branches were already mutually exclusive in early epochs
                            if ex_e_d is not None and ex_e_d.w >= 18.0:
                                if ex_e_d.z <= -1.5 or ex_e_d.zeta < 0.40 * ex_l_d.zeta:
                                    continue
                                if z_dex_d is None or z_dex_d > -1.2:
                                    continue

                            # Require genuine effect-size transition: new branch attachment OR exclusivity shift
                            new_att_ok = (
                                z_da1_d is not None and z_da2_d is not None
                                and min(z_da1_d, z_da2_d) >= 1.5
                                and max(att1_e_d.z, att2_e_d.z) <= 1.5
                                and att1_e_d.zeta <= 0.45 * att1_l_d.zeta
                                and att2_e_d.zeta <= 0.45 * att2_l_d.zeta
                            )
                            new_excl_ok = (
                                ex_e_d is not None and ex_e_d.w >= 18.0
                                and z_dex_d is not None and z_dex_d <= -1.8
                                and ex_e_d.z > -1.2 and ex_e_d.zeta >= 0.35 * ex_l_d.zeta
                            )
                            if not (new_att_ok or new_excl_ok):
                                continue
                            change_sc = max(
                                min(z_da1_d, z_da2_d) if (new_att_ok and z_da1_d is not None and z_da2_d is not None) else 0.0,
                                (-z_dex_d) if (new_excl_ok and z_dex_d is not None) else 0.0,
                            )
                            sc_d = min(att1_l_d.z, att2_l_d.z, -ex_l_d.z, change_sc)
                            if best_disc is None or sc_d > best_disc[0]:
                                best_disc = (sc_d, anc_tuple, a_sh, p1, p2)

        if _disc_cache is not None:
            _disc_cache["branching"] = best_disc

    if best_disc is None:
        return None

    _, anc_star, sh_star, p1_star, p2_star = best_disc
    # Strictly evaluate frozen discovery tripartition on held-out replication
    anc_r = _ivw_within_block(zeta_r, w_r, (0, 1), anc_star)
    att1_l_r, _ = _ivw_between_blocks(std_r, obs_r, (2, 3, 4), sh_star, p1_star)
    att2_l_r, _ = _ivw_between_blocks(std_r, obs_r, (2, 3, 4), sh_star, p2_star)
    att1_e_r, _ = _ivw_between_blocks(std_r, obs_r, (0, 1), sh_star, p1_star)
    att2_e_r, _ = _ivw_between_blocks(std_r, obs_r, (0, 1), sh_star, p2_star)
    p12_l_r, _ = _ivw_between_blocks(std_r, obs_r, (2, 3, 4), p1_star, p2_star)
    ex_l_r = _ivw_branch_excl(std_r, obs_r, (2, 3, 4), sh_star, p1_star, p2_star)
    ex_e_r = _ivw_branch_excl(std_r, obs_r, (0, 1), sh_star, p1_star, p2_star)
    z_da1_r = _fisher_diff_z(att1_e_r, att1_l_r)
    z_da2_r = _fisher_diff_z(att2_e_r, att2_l_r)
    z_dex_r = _fisher_diff_z(ex_e_r, ex_l_r)
    return {
        "sh_size": len(sh_star),
        "p1_size": len(p1_star),
        "p2_size": len(p2_star),
        "anc_r": anc_r,
        "att1_l_r": att1_l_r,
        "att2_l_r": att2_l_r,
        "att1_e_r": att1_e_r,
        "att2_e_r": att2_e_r,
        "p12_l_r": p12_l_r,
        "ex_l_r": ex_l_r,
        "ex_e_r": ex_e_r,
        "z_da1_r": z_da1_r,
        "z_da2_r": z_da2_r,
        "z_dex_r": z_dex_r,
    }


def _score_branching_from_cache(
    cand: dict[str, Any] | None,
    thresholds: TrackerThresholds,
) -> tuple[float, dict[str, Any]]:
    """Apply Branching (`H2a`) observability and Fisher-z effect-size change thresholds to cached stats."""
    if cand is None:
        return 0.0, {}
    anc_r: tuple[float, float] | None = cand["anc_r"]
    att1_l_r: CorrStats | None = cand["att1_l_r"]
    att2_l_r: CorrStats | None = cand["att2_l_r"]
    att1_e_r: CorrStats | None = cand["att1_e_r"]
    att2_e_r: CorrStats | None = cand["att2_e_r"]
    p12_l_r: CorrStats | None = cand["p12_l_r"]
    ex_l_r: CorrStats | None = cand["ex_l_r"]
    ex_e_r: CorrStats | None = cand["ex_e_r"]
    z_da1_r: float | None = cand["z_da1_r"]
    z_da2_r: float | None = cand["z_da2_r"]
    z_dex_r: float | None = cand["z_dex_r"]

    diag: dict[str, Any] = {
        "pair_branching": True,
        "sh_size": cand["sh_size"],
        "p1_size": cand["p1_size"],
        "p2_size": cand["p2_size"],
        "z_anc_early_r": None if anc_r is None else round(anc_r[0], 3),
        "z_attach_late_r": [
            None if att1_l_r is None else round(att1_l_r.z, 3),
            None if att2_l_r is None else round(att2_l_r.z, 3),
        ],
        "z_attach_diff_r": [
            None if z_da1_r is None else round(z_da1_r, 3),
            None if z_da2_r is None else round(z_da2_r, 3),
        ],
        "z_p12_late_r": None if p12_l_r is None else round(p12_l_r.z, 3),
        "z_excl_late_r": None if ex_l_r is None else round(ex_l_r.z, 3),
        "z_excl_early_r": None if ex_e_r is None else round(ex_e_r.z, 3),
        "z_excl_diff_r": None if z_dex_r is None else round(z_dex_r, 3),
    }
    if (
        anc_r is None
        or att1_l_r is None
        or att2_l_r is None
        or att1_e_r is None
        or att2_e_r is None
        or p12_l_r is None
        or ex_l_r is None
    ):
        return 0.0, diag

    # Explicit observability / minimum joint sample weight gates
    if (
        min(anc_r[1], att1_e_r.w, att2_e_r.w, att1_l_r.w, att2_l_r.w) < thresholds.min_pair_w
        or ex_l_r.w < thresholds.min_excl_w
    ):
        return 0.0, diag

    if (
        anc_r[0] < thresholds.theta_br_anc
        or min(att1_l_r.z, att2_l_r.z) < thresholds.theta_br_attach
        or min(att1_l_r.zeta, att2_l_r.zeta) <= 0.0
        or p12_l_r.z > 1.0
        or ex_l_r.z > -thresholds.theta_br_excl
        or ex_l_r.zeta >= 0.0
    ):
        return 0.0, diag

    # Hard guard against static pre-existing two-branch structures (already exclusive in early epochs)
    if ex_e_r is not None and ex_e_r.w >= thresholds.min_excl_w:
        if ex_e_r.z <= -1.5 or ex_e_r.zeta < 0.40 * ex_l_r.zeta:
            return 0.0, diag
        if z_dex_r is None or z_dex_r > -1.2:
            return 0.0, diag

    # Require genuine effect-size transition from early to late (invariant to N_early vs N_late)
    new_att_ok = (
        z_da1_r is not None
        and z_da2_r is not None
        and min(z_da1_r, z_da2_r) >= thresholds.theta_br_jump
        and max(att1_e_r.z, att2_e_r.z) <= 1.5
        and att1_e_r.zeta <= 0.40 * att1_l_r.zeta
        and att2_e_r.zeta <= 0.40 * att2_l_r.zeta
    )
    new_excl_ok = (
        ex_e_r is not None
        and ex_e_r.w >= thresholds.min_excl_w
        and z_dex_r is not None
        and z_dex_r <= -thresholds.theta_br_jump
        and ex_e_r.z > -1.2
        and ex_e_r.zeta >= 0.35 * ex_l_r.zeta
    )
    if new_att_ok or new_excl_ok:
        score = min(att1_l_r.z, att2_l_r.z, -ex_l_r.z) / 3.0
        return float(score), diag
    return 0.0, diag


def _probe_fusion_refutation(
    views: tuple[
        np.ndarray,
        list[np.ndarray], list[np.ndarray],
        list[np.ndarray], list[np.ndarray],
        list[np.ndarray], list[np.ndarray],
        list[np.ndarray], list[np.ndarray],
    ],
    *,
    _disc_memo: _CrossEpochDiscMemo | None = None,
    _disc_cache: dict[str, Any] | None = None,
) -> dict[str, Any] | None:
    """Discovery-selected weakest early cut evaluated on replication to test anti-Fusion (`H3`).

    Searches balanced distinct-chromosome bipartitions across ALL powered chromosomes in
    the constellation (exhaustive for `m <= 8`; spectral Fiedler, early/late degree-ratio,
    and top-8-extended seeds with deterministic 1-swap refinement for `m > 8`), requiring
    carrier-powered blocks on discovery, then freezes that cut and evaluates held-out
    early/late between-block coupling, effective carrier counts, and Fisher-z change.
    """
    chroms, std_d, std_r, obs_d, obs_r, zeta_d, w_d, _, _ = views
    if _disc_cache is not None and "fusion_refute" in _disc_cache:
        chosen = _disc_cache["fusion_refute"]
    else:
        z_late_d = _ivw_pair_z_mat(zeta_d, w_d, (2, 3, 4))
        z_early_d = _ivw_pair_z_mat(zeta_d, w_d, (0, 1))
        pos_deg_late = np.maximum(0.0, z_late_d - 1.0).sum(axis=1)
        pos_deg_early = np.maximum(0.0, z_early_d - 1.0).sum(axis=1)
        cand = _select_distinct_chrom_states(pos_deg_late, chroms, max_m=22, min_score=0.8)
        if len(cand) < 4:
            pos_deg_all = pos_deg_late + pos_deg_early
            cand = _select_distinct_chrom_states(pos_deg_all, chroms, max_m=22, min_score=0.4)
        if len(cand) < 4:
            if _disc_cache is not None:
                _disc_cache["fusion_refute"] = None
            return None

        m = len(cand)
        memo = _disc_memo if _disc_memo is not None else _CrossEpochDiscMemo(std_d, obs_d)

        def _eval_disc(s1: tuple[int, ...], s2: tuple[int, ...]) -> tuple[tuple[float, float], bool] | None:
            be_d, _ = memo.ivw_between((0, 1), s1, s2)
            if be_d is None or be_d.w < 60.0 or be_d.min_block_carriers < 6.0:
                return None
            bl_d, _ = memo.ivw_between((2, 3, 4), s1, s2)
            if bl_d is None or bl_d.w < 60.0 or bl_d.min_block_carriers < 6.0:
                return None
            return (be_d.z, be_d.zeta / max(abs(bl_d.zeta), 1e-4)), (bl_d.z >= 1.5)

        best_late_ok: tuple[float, float, tuple[int, ...], tuple[int, ...]] | None = None
        best_any: tuple[float, float, tuple[int, ...], tuple[int, ...]] | None = None

        def _consider(s1: tuple[int, ...], s2: tuple[int, ...]) -> tuple[tuple[float, float], bool] | None:
            nonlocal best_late_ok, best_any
            res = _eval_disc(s1, s2)
            if res is None:
                return None
            key, late_ok = res
            if late_ok and (best_late_ok is None or key < (best_late_ok[0], best_late_ok[1])):
                best_late_ok = (key[0], key[1], s1, s2)
            if best_any is None or key < (best_any[0], best_any[1]):
                best_any = (key[0], key[1], s1, s2)
            return res

        if m <= 8:
            if m <= 5:
                sz_list: tuple[int, ...] = (2,)
            elif m == 6:
                sz_list = (2, 3)
            elif m == 7:
                sz_list = (3,)
            else:
                sz_list = (4,)
            for sz in sz_list:
                for s1_idx in combinations(range(m), sz):
                    if 2 * sz == m and s1_idx[0] != 0:
                        continue
                    s1 = tuple(cand[i] for i in s1_idx)
                    s2 = tuple(cand[i] for i in range(m) if i not in s1_idx)
                    _consider(s1, s2)
        else:
            sz1 = m // 2
            sz2 = m - sz1
            seeds: list[tuple[list[int], list[int]]] = []

            # Seed 1: Spectral Fiedler bipartition of early discovery coupling graph across all m chroms
            a_sub = np.maximum(0.0, z_early_d[np.ix_(cand, cand)])
            np.fill_diagonal(a_sub, 0.0)
            lap = np.diag(a_sub.sum(axis=1)) - a_sub
            _, vecs = np.linalg.eigh(lap)
            fied = vecs[:, 1].copy()
            for val in fied:
                if abs(float(val)) > 1e-12:
                    if val < 0.0:
                        fied = -fied
                    break
            ord_f = sorted(range(m), key=lambda idx: (round(float(fied[idx]), 10), idx))
            seeds.append(([cand[i] for i in ord_f[:sz1]], [cand[i] for i in ord_f[sz1:]]))

            # Seed 2: Early-to-late degree ratio split (separates early-weak / late-attaching blocks)
            ord_r = sorted(
                range(m),
                key=lambda idx: (float(pos_deg_early[cand[idx]]) / (float(pos_deg_late[cand[idx]]) + 1.0), idx),
            )
            seeds.append(([cand[i] for i in ord_r[:sz1]], [cand[i] for i in ord_r[sz1:]]))

            # Seed 3: Top-8 exhaustive weakest cut extended greedily to remaining m - 8 chromosomes
            top8 = cand[:8]
            best8: tuple[float, float, tuple[int, ...], tuple[int, ...]] | None = None
            for s1_idx in combinations(range(8), 4):
                if s1_idx[0] != 0:
                    continue
                s1_8 = tuple(top8[i] for i in s1_idx)
                s2_8 = tuple(top8[i] for i in range(8) if i not in s1_idx)
                r8 = _eval_disc(s1_8, s2_8)
                if r8 is not None and r8[1]:
                    if best8 is None or r8[0] < (best8[0], best8[1]):
                        best8 = (r8[0][0], r8[0][1], s1_8, s2_8)
            if best8 is not None:
                g1, g2 = list(best8[2]), list(best8[3])
                for node in cand[8:]:
                    if len(g1) >= sz1:
                        g2.append(node)
                    elif len(g2) >= sz2:
                        g1.append(node)
                    else:
                        c1 = float(np.mean([z_early_d[node, x] for x in g2]))
                        c2 = float(np.mean([z_early_d[node, x] for x in g1]))
                        if c1 <= c2:
                            g1.append(node)
                        else:
                            g2.append(node)
                seeds.append((g1, g2))

            # Deterministic greedy 1-swap refinement on discovery for each full-m seed
            for init_s1, init_s2 in seeds:
                cur_s1, cur_s2 = list(init_s1), list(init_s2)
                cur_res = _consider(tuple(cur_s1), tuple(cur_s2))
                for _ in range(10):
                    best_swap: tuple[tuple[float, float], int, int, bool] | None = None
                    cur_key = (math.inf, math.inf) if cur_res is None else cur_res[0]
                    cur_ok = False if cur_res is None else cur_res[1]
                    for i1 in range(len(cur_s1)):
                        for i2 in range(len(cur_s2)):
                            ns1 = list(cur_s1)
                            ns2 = list(cur_s2)
                            ns1[i1], ns2[i2] = ns2[i2], ns1[i1]
                            res = _consider(tuple(ns1), tuple(ns2))
                            if res is None:
                                continue
                            nkey, nok = res
                            better = (nok and not cur_ok) or (nok == cur_ok and nkey < cur_key)
                            if better:
                                if best_swap is None or (nok and not best_swap[3]) or (nok == best_swap[3] and nkey < best_swap[0]):
                                    best_swap = (nkey, i1, i2, nok)
                    if best_swap is None:
                        break
                    _, i1, i2, nok = best_swap
                    cur_s1[i1], cur_s2[i2] = cur_s2[i2], cur_s1[i1]
                    cur_res = (best_swap[0], nok)

        chosen = best_late_ok if best_late_ok is not None else best_any
        if _disc_cache is not None:
            _disc_cache["fusion_refute"] = chosen

    if chosen is None:
        return None
    _, _, s1_star, s2_star = chosen
    be_r, _ = _ivw_between_blocks(std_r, obs_r, (0, 1), s1_star, s2_star)
    bl_r, _ = _ivw_between_blocks(std_r, obs_r, (2, 3, 4), s1_star, s2_star)
    z_diff_r = _fisher_diff_z(be_r, bl_r)
    return {
        "s1_size": len(s1_star),
        "s2_size": len(s2_star),
        "s1_chroms": sorted(int(chroms[i]) for i in s1_star),
        "s2_chroms": sorted(int(chroms[i]) for i in s2_star),
        "be_r": be_r,
        "bl_r": bl_r,
        "z_diff_r": z_diff_r,
    }


def _probe_branching_refutation(
    views: tuple[
        np.ndarray,
        list[np.ndarray], list[np.ndarray],
        list[np.ndarray], list[np.ndarray],
        list[np.ndarray], list[np.ndarray],
        list[np.ndarray], list[np.ndarray],
    ],
    *,
    _disc_memo: _CrossEpochDiscMemo | None = None,
    _disc_cache: dict[str, Any] | None = None,
) -> dict[str, Any] | None:
    """Discovery-selected most-branching-like tripartition evaluated on replication (`H2a` probe).

    Searches balanced late tripartitions `(a_sh, p1, p2)` on discovery for the most negative
    late carrier-weighted exclusivity (giving `H2a` branching its strongest shot), then evaluates
    that frozen tripartition on held-out replication (`ex_l_r`, `ex_e_r`, `z_dex_r`, `p12_l_r`).
    """
    chroms, std_d, std_r, obs_d, obs_r, zeta_d, w_d, _, _ = views
    if _disc_cache is not None and "branching_refute" in _disc_cache:
        best_disc = _disc_cache["branching_refute"]
    else:
        z_early_d = _ivw_pair_z_mat(zeta_d, w_d, (0, 1))
        z_late_d = _ivw_pair_z_mat(zeta_d, w_d, (2, 3, 4))
        deg_e = np.maximum(0.0, z_early_d - 1.0).sum(axis=1)
        deg_l = np.maximum(0.0, z_late_d - 1.0).sum(axis=1)

        anc_pool = _select_distinct_chrom_states(deg_e, chroms, max_m=6, min_score=0.8)
        if len(anc_pool) < 2:
            anc_pool = _select_distinct_chrom_states(deg_l, chroms, max_m=6, min_score=0.8)
        if len(anc_pool) < 2:
            if _disc_cache is not None:
                _disc_cache["branching_refute"] = None
            return None
        shared_cands = [i for i in anc_pool if float(deg_l[i]) >= 0.5]
        if not shared_cands:
            shared_cands = list(anc_pool[:2])
        shared_cands.sort(key=lambda i: -(float(deg_e[i]) + float(deg_l[i])))
        shared_cands = shared_cands[:3]

        sh_sets: list[tuple[int, ...]] = [(i,) for i in shared_cands[:2]]
        if len(shared_cands) >= 2:
            sh_sets.append((shared_cands[0], shared_cands[1]))

        memo = _disc_memo if _disc_memo is not None else _CrossEpochDiscMemo(std_d, obs_d)
        best_disc: tuple[float, tuple[int, ...], tuple[int, ...], tuple[int, ...]] | None = None
        for a_sh in sh_sets:
            sh_chroms = {int(chroms[i]) for i in a_sh}
            att_scores = np.array([
                float(np.mean([z_late_d[a, j] for a in a_sh])) if int(chroms[j]) not in sh_chroms else -10.0
                for j in range(len(chroms))
            ])
            priv_cands = _select_distinct_chrom_states(att_scores, chroms, max_m=6, min_score=0.5)
            if len(priv_cands) < 2:
                continue
            m_p = len(priv_cands)
            sz1 = max(1, m_p // 2)
            for p1_idx in combinations(range(m_p), sz1):
                if 2 * sz1 == m_p and p1_idx[0] != 0:
                    continue
                p1 = tuple(priv_cands[k] for k in p1_idx)
                p2 = tuple(priv_cands[k] for k in range(m_p) if k not in p1_idx)
                ex_l_d = memo.ivw_branch_excl((2, 3, 4), a_sh, p1, p2)
                if ex_l_d is None or ex_l_d.w < 15.0:
                    continue
                if best_disc is None or ex_l_d.z < best_disc[0]:
                    best_disc = (ex_l_d.z, a_sh, p1, p2)

        if _disc_cache is not None:
            _disc_cache["branching_refute"] = best_disc

    if best_disc is None:
        return None
    _, sh_star, p1_star, p2_star = best_disc
    ex_l_r = _ivw_branch_excl(std_r, obs_r, (2, 3, 4), sh_star, p1_star, p2_star)
    ex_e_r = _ivw_branch_excl(std_r, obs_r, (0, 1), sh_star, p1_star, p2_star)
    z_dex_r = _fisher_diff_z(ex_e_r, ex_l_r)
    p12_l_r, _ = _ivw_between_blocks(std_r, obs_r, (2, 3, 4), p1_star, p2_star)
    return {
        "sh_size": len(sh_star),
        "p1_size": len(p1_star),
        "p2_size": len(p2_star),
        "ex_l_r": ex_l_r,
        "ex_e_r": ex_e_r,
        "z_dex_r": z_dex_r,
        "p12_l_r": p12_l_r,
    }


def prepare_cross_epoch_cache(
    sums: list[EpochSummary],
    *,
    disc_cache: dict[Any, Any] | None = None,
) -> CrossEpochCache:
    """Precompute threshold-independent cross-epoch Fusion/Branching candidates and refutation probes.

    When `disc_cache` is supplied (scoped to identical discovery matrices and baseline mode,
    e.g., comparing `held_all` vs. `fit_only` replication splits of the same constellation),
    the four frozen discovery nominations/cuts are reused verbatim and scored only on `rep`.
    """
    views = _extract_cached_pair_views(sums)
    if views is None:
        return CrossEpochCache(fusion=None, branching=None, fusion_refute=None, branching_refute=None)
    sub_cache: dict[str, Any] | None = None
    if disc_cache is not None:
        sig = (tuple(int(c) for c in views[0]), tuple(s.shape for s in views[1]))
        sub_cache = disc_cache.setdefault(sig, {})
    need_disc_memo = (
        sub_cache is None
        or not all(k in sub_cache for k in ("fusion", "branching", "fusion_refute", "branching_refute"))
    )
    disc_memo = _CrossEpochDiscMemo(views[1], views[3]) if need_disc_memo else None
    return CrossEpochCache(
        fusion=_nominate_cross_epoch_fusion(views, _disc_memo=disc_memo, _disc_cache=sub_cache),
        branching=_nominate_cross_epoch_branching(views, _disc_memo=disc_memo, _disc_cache=sub_cache),
        fusion_refute=_probe_fusion_refutation(views, _disc_memo=disc_memo, _disc_cache=sub_cache),
        branching_refute=_probe_branching_refutation(views, _disc_memo=disc_memo, _disc_cache=sub_cache),
    )


def classify_evolution(
    epochs: list[EpochData],
    thresholds: TrackerThresholds = TrackerThresholds(),
    *,
    use_covariates: bool = True,
    hard_binary: bool = False,
    anchored_core_only: bool = False,
    single_locus_only: bool = False,
    seed_token: str = "evolution",
    precomputed_summaries: list[EpochSummary] | None = None,
    cross_epoch_cache: CrossEpochCache | None = None,
    calibrator: EvidenceCalibrator | None = None,
) -> EvolutionCall:
    """Blinded end-to-end evolutionary-history classification across `T = 5` epochs."""
    t_len = len(epochs)
    if t_len != 5:
        raise ValueError(f"Expected 5 epochs, got {t_len}")

    # Single-locus marginal ablation (`SingleLocus_Marginal`): ignores cross-chrom coupling
    if single_locus_only:
        # Can only see per-locus frequency shifts -> cannot establish multi-locus structure
        return EvolutionCall(
            label="ABSTAIN",
            subtype="ABSTAIN_SINGLE_LOCUS",
            scores={"ABSTAIN": 1.0},
            epoch_k=(0, 0, 0, 0, 0),
            epoch_dll_raw=(0.0,) * 5,
            epoch_dll_adj=(0.0,) * 5,
            step_j_state=(0.0,) * 4,
            step_j_locus=(0.0,) * 4,
            endpoint_j_state=0.0,
            endpoint_j_locus=0.0,
            endpoint_iso=0.0,
            perm_p_chain=None,
            flank_llr=None,
            mid_presence_ratio=None,
            mid_eff_carriers=None,
            diagnostics={"ablation": "single_locus_only"},
        )

    if precomputed_summaries is not None:
        sums = [rethreshold_epoch_summary(s, thresholds) for s in precomputed_summaries]
    else:
        sums = [
            summarize_epoch(ep, thresholds, use_covariates=use_covariates, hard_binary=hard_binary)
            for ep in epochs
        ]
    epoch_k = tuple(s.k_selected for s in sums)
    dll_raw = tuple(round(s.total_dll_raw_k1, 4) for s in sums)
    dll_adj = tuple(round(s.total_dll_adj_k1, 4) for s in sums)

    # Stepwise similarities
    step_js: list[float] = []
    step_jl: list[float] = []
    for t in range(4):
        js, jl, _ = _best_module_pair(sums[t].modules, sums[t + 1].modules)
        step_js.append(js)
        step_jl.append(jl)

    # Endpoint similarities (earliest active vs latest active)
    active_epochs = [t for t in range(5) if sums[t].k_selected >= 1]
    if len(active_epochs) >= 2:
        t_first, t_last = active_epochs[0], active_epochs[-1]
        ep_js, ep_jl, ep_iso = _best_module_pair(sums[t_first].modules, sums[t_last].modules)
    else:
        t_first, t_last = 0, 4
        ep_js, ep_jl, ep_iso = 0.0, 0.0, 0.0

    # --- Tier S2 check (when Tier S2 candidate pairs are present) ---
    s2_call = _classify_tier_s2(sums, thresholds)
    if s2_call is not None:
        return EvolutionCall(
            label=s2_call["label"],
            subtype=s2_call["subtype"],
            scores=s2_call["scores"],
            epoch_k=epoch_k,
            epoch_dll_raw=dll_raw,
            epoch_dll_adj=dll_adj,
            step_j_state=tuple(round(x, 4) for x in step_js),
            step_j_locus=tuple(round(x, 4) for x in step_jl),
            endpoint_j_state=round(ep_js, 4),
            endpoint_j_locus=round(ep_jl, 4),
            endpoint_iso=round(ep_iso, 4),
            perm_p_chain=None,
            flank_llr=None,
            mid_presence_ratio=None,
            mid_eff_carriers=None,
            diagnostics=s2_call["diagnostics"],
        )

    # --- Tier S1 modular trajectory classification (preserving all competing observables) ---
    max_raw = max(s.total_dll_raw_k1 for s in sums)
    ce_cache = cross_epoch_cache if cross_epoch_cache is not None else prepare_cross_epoch_cache(sums)
    pf_sc, pf_d = _score_fusion_from_cache(ce_cache.fusion, thresholds)
    pb_sc, pb_d = _score_branching_from_cache(ce_cache.branching, thresholds)

    early_has_k2 = any(sums[t].k_selected == 2 for t in (0, 1))
    late_has_k2 = any(sums[t].k_selected == 2 for t in (2, 3, 4))
    mid_epochs_inactive = [t for t in range(t_first + 1, t_last) if sums[t].k_selected == 0] if len(active_epochs) >= 2 else []

    # A. Fusion (H3): EM early K=2 -> late K=1 OR direct cross-epoch pairwise effect-size jump
    fuse_score = 0.0
    fuse_diag: dict[str, Any] = {}
    if len(active_epochs) >= 2 and early_has_k2 and sums[t_last].k_selected == 1:
        t_e2 = 1 if sums[1].k_selected == 2 else 0
        m_e0, m_e1 = sums[t_e2].modules[0], sums[t_e2].modules[1]
        early_disjoint = sums[t_e2].k2_overlap_locus <= max(thresholds.theta_disjoint_j, 0.28)
        m_late = sums[t_last].modules[0]
        def _contain(parent: ModuleRecord, child: ModuleRecord) -> float:
            p_sum = float(parent.w_locus.sum())
            if p_sum < 1e-9:
                return 0.0
            return float(np.minimum(parent.w_locus, child.w_locus).sum() / p_sum)
        c0 = _contain(m_e0, m_late)
        c1 = _contain(m_e1, m_late)
        min_c = min(c0, c1)
        early_cs, _ = _cross_module_coupling_stats(
            sums[t_e2], epochs[t_e2].loci_rep, m_e0, m_e1, min_priv_w=thresholds.theta_active_w
        )
        late_cs, _ = _cross_module_coupling_stats(
            sums[t_last], epochs[t_last].loci_rep, m_e0, m_e1, min_priv_w=thresholds.theta_active_w
        )
        z_em_fuse = _fisher_diff_z(early_cs, late_cs)
        early_kappa = math.tanh(early_cs.zeta) if early_cs is not None else None
        late_kappa = math.tanh(late_cs.zeta) if late_cs is not None else None
        kappa_jump = (late_kappa - early_kappa) if (early_kappa is not None and late_kappa is not None) else None
        fuse_diag = {
            "early_disjoint": early_disjoint,
            "contain": [round(c0, 4), round(c1, 4)],
            "early_kappa": None if early_kappa is None else round(early_kappa, 4),
            "late_kappa": None if late_kappa is None else round(late_kappa, 4),
            "kappa_jump": None if kappa_jump is None else round(kappa_jump, 4),
            "z_em_fuse": None if z_em_fuse is None else round(z_em_fuse, 3),
        }
        if (
            early_disjoint
            and min_c >= 0.25
            and early_cs is not None
            and late_cs is not None
            and early_cs.w >= 25.0
            and late_cs.w >= 25.0
            and kappa_jump is not None
            and kappa_jump >= thresholds.theta_fuse_jump
            and z_em_fuse is not None
            and z_em_fuse >= 1.8
        ):
            fuse_score = min_c + max(0.0, kappa_jump)

    if pf_sc > fuse_score:
        fuse_score = pf_sc
        fuse_diag = {**fuse_diag, **pf_d}
    elif pf_d:
        fuse_diag = {**pf_d, **fuse_diag}

    # B. Branching (H2a): EM early K=1 -> late K=2 OR direct cross-epoch pairwise effect-size shift
    branch_score = 0.0
    branch_diag: dict[str, Any] = {}
    if len(active_epochs) >= 2 and not early_has_k2 and late_has_k2 and sums[t_first].k_selected == 1:
        t_l2 = max(t for t in (2, 3, 4) if sums[t].k_selected == 2)
        m_anc = sums[t_first].modules[0]
        m_b0, m_b1 = sums[t_l2].modules[0], sums[t_l2].modules[1]
        ov0 = weighted_jaccard_locus(m_anc.w_locus, m_b0.w_locus)
        ov1 = weighted_jaccard_locus(m_anc.w_locus, m_b1.w_locus)
        excl = sums[t_l2].k2_exclusivity_rep
        div_between = 1.0 - sums[t_l2].k2_overlap_state
        early_ex, early_neff_mask = _cross_module_coupling_stats(
            sums[t_first], epochs[t_first].loci_rep, m_b0, m_b1,
            carrier_weights=m_anc.post_rep, min_priv_w=thresholds.theta_active_w,
        )
        late_ex, _ = _cross_module_coupling_stats(
            sums[t_l2], epochs[t_l2].loci_rep, m_b0, m_b1,
            carrier_weights=m_b0.post_rep + m_b1.post_rep, min_priv_w=thresholds.theta_active_w,
        )
        z_em_ex = _fisher_diff_z(early_ex, late_ex)
        early_unobs = (early_ex is None and early_neff_mask < 10.0)
        early_already_excl = (
            early_ex is not None
            and early_ex.w >= 12.0
            and late_ex is not None
            and (
                early_ex.z <= -1.5
                or early_ex.zeta < 0.45 * late_ex.zeta
                or (z_em_ex is not None and z_em_ex > -1.2)
            )
        )
        branch_diag = {
            "t_l2": t_l2,
            "anc_overlaps": [round(ov0, 4), round(ov1, 4)],
            "excl": round(excl, 4),
            "div_between": round(div_between, 4),
            "early_em_excl_z": None if early_ex is None else round(early_ex.z, 3),
            "z_em_excl_diff": None if z_em_ex is None else round(z_em_ex, 3),
            "early_unobs": early_unobs,
            "early_already_excl": early_already_excl,
        }
        if (
            min(ov0, ov1) >= 0.15
            and excl <= thresholds.theta_excl
            and div_between >= 0.25
            and not early_unobs
            and not early_already_excl
        ):
            branch_score = min(ov0, ov1) + abs(excl) + 0.5 * div_between

    if pb_sc > branch_score:
        branch_score = pb_sc
        branch_diag = {**branch_diag, **pb_d}
    elif pb_d:
        branch_diag = {**pb_d, **branch_diag}

    # C. Continuous descent (H1): always evaluate stepwise persistence so competing H1 evidence is never discarded
    h1_score = 0.0
    h1_subtype = "H1a"
    perm_p: float | None = None
    if len(active_epochs) >= 4 and not mid_epochs_inactive:
        chain_mods = [sums[t].modules[0] for t in active_epochs]
        min_step_l = min(step_jl[t] for t in range(t_first, t_last))
        min_step_s = min(step_js[t] for t in range(t_first, t_last))
        if min_step_l >= thresholds.theta_step_j or min_step_s >= thresholds.theta_step_j:
            if ep_js >= 0.15:
                h1_subtype = "H1a"
                h1_score = 0.5 * min_step_l + 0.5 * ep_js + 0.25
            elif anchored_core_only:
                h1_score = 0.0
            else:
                use_loc = ep_jl < 0.15
                perm_p = _chain_order_permutation_p(
                    chain_mods, use_locus=use_loc, seed_token=f"{seed_token}:perm"
                )
                if perm_p <= thresholds.theta_perm_p:
                    h1_subtype = "H1b_loc" if ep_jl < 0.15 else "H1b_all"
                    h1_score = 0.6 * max(min_step_l, min_step_s) + 0.4 * (1.0 - perm_p)

    # D. Valley / Gap / Convergence observables (always evaluated when an intermediate valley exists)
    flank_llr: float | None = None
    mid_pres: float | None = None
    mid_eff: float | None = None
    max_mid_dll: float | None = None
    max_bridge_jl: float = ep_jl
    spec_loci_gap: tuple[int, ...] = ()
    if len(mid_epochs_inactive) >= 1 and len(active_epochs) >= 2 and sums[t_first].k_selected >= 1 and sums[t_last].k_selected >= 1:
        gap_lo = min(mid_epochs_inactive)
        gap_hi = max(mid_epochs_inactive)
        early_act = [t for t in active_epochs if t < gap_lo]
        late_act = [t for t in active_epochs if t > gap_hi]
        t_e = early_act[-1] if early_act else t_first
        t_l = late_act[0] if late_act else t_last
        m_e = sums[t_e].modules[0]
        m_l = sums[t_l].modules[0]
        max_bridge_jl = max(
            (_best_module_pair(sums[te].modules, sums[tl].modules)[1] for te in early_act for tl in late_act),
            default=ep_jl,
        )
        shared_loci = tuple(sorted(set(m_e.active_loci) & set(m_l.active_loci)))
        if not shared_loci:
            shared_loci = m_e.active_loci
        spec_loci_gap = tuple(
            i for i in shared_loci if epochs[t_first].loci_rep[i].tier in ("rare_pair", "local_combination")
        )
        check_loci = spec_loci_gap if spec_loci_gap else shared_loci
        ratios: list[float] = []
        effs: list[float] = []
        for loc_i in check_loci:
            s_dom = int(np.argmax(m_e.w_state[loc_i]))
            base_f = float(sums[t_first].mean_beta_rep[loc_i][s_dom + 1])
            mid_fs = [float(sums[tm].mean_beta_rep[loc_i][s_dom + 1]) for tm in mid_epochs_inactive]
            mid_es = [float(sums[tm].eff_carriers_rep[loc_i][s_dom]) for tm in mid_epochs_inactive]
            ratios.append(float(np.mean(mid_fs)) / max(base_f, 1e-5))
            effs.append(float(np.mean(mid_es)))
        mid_pres = float(np.median(ratios)) if ratios else 0.0
        mid_eff = float(np.min(effs)) if effs else 0.0
        max_mid_dll = max(sums[tm].total_dll_adj_k1 for tm in mid_epochs_inactive)
        gen_gap = 60.0 * float(t_l - t_e)
        flank_llr = compute_cis_flank_continuity_llr(
            epochs[t_e].loci_rep,
            epochs[t_l].loci_rep,
            shared_loci,
            m_e.post_rep,
            m_l.post_rep,
            generations=gen_gap,
        )

    # E. Exact frozen Phase 1 decision tree selecting primary (label, subtype, scores, diagnostics)
    baseline_mode = "pc_adjusted" if use_covariates else "ancestry_inclusive"
    active_calibrator = calibrator if calibrator is not None else DEFAULT_EVIDENCE_CALIBRATOR

    def _finish(lab: str, sub: str, scs: dict[str, float], diag: dict[str, Any]) -> EvolutionCall:
        ev = _build_evolution_evidence(
            label=lab,
            subtype=sub,
            baseline_mode=baseline_mode,
            epochs=epochs,
            sums=sums,
            thresholds=thresholds,
            active_epochs=active_epochs,
            mid_epochs_inactive=mid_epochs_inactive,
            max_raw=max_raw,
            h1_score=h1_score,
            h1_subtype=h1_subtype,
            branch_score=branch_score,
            fuse_score=fuse_score,
            ep_js=ep_js,
            ep_jl=ep_jl,
            ep_iso=ep_iso,
            max_bridge_jl=max_bridge_jl,
            step_jl=step_jl,
            mid_pres=mid_pres,
            mid_eff=mid_eff,
            max_mid_dll=max_mid_dll,
            flank_llr=flank_llr,
            spec_loci_gap=spec_loci_gap,
            fuse_diag=fuse_diag,
            branch_diag=branch_diag,
            ce_cache=ce_cache,
            calibrator=active_calibrator,
        )
        return _make_call(
            lab, sub, scs, epoch_k, dll_raw, dll_adj,
            step_js, step_jl, ep_js, ep_jl, ep_iso, perm_p, flank_llr, mid_pres, mid_eff,
            diag, evidence=ev,
        )

    # 1. Zero active epochs -> N1 or ABSTAIN_LOW_POWER
    if len(active_epochs) == 0:
        if max_raw >= thresholds.theta_raw:
            return _finish("N1", "NULL_ANCESTRY", {"N1": 1.0}, {"max_raw_dll": round(max_raw, 4)})
        return _finish("ABSTAIN", "ABSTAIN_LOW_POWER", {"ABSTAIN": 1.0}, {"max_raw_dll": round(max_raw, 4)})

    if len(active_epochs) == 1:
        if pf_sc > 0.0 and pb_sc == 0.0:
            return _finish("H3", "H3", {"H3": pf_sc}, {"fuse": pf_d})
        if pb_sc > 0.0 and pf_sc == 0.0:
            return _finish("H2", "H2a", {"H2": pb_sc}, {"branch": pb_d})
        return _finish(
            "ABSTAIN", "ABSTAIN_LOW_POWER", {"ABSTAIN": 1.0},
            {"active_epochs": active_epochs, "fuse": pf_d, "branch": pb_d},
        )

    # 2. Unambiguous cross-epoch Fusion / Branching takes precedence over a single weak-epoch dip
    if fuse_score > 0.0 and branch_score == 0.0 and not (len(mid_epochs_inactive) >= 2 and set(mid_epochs_inactive) >= {1, 2}):
        return _finish("H3", "H3", {"H3": fuse_score, "H2": branch_score, "H1": h1_score}, {"fuse": fuse_diag, "branch": branch_diag})
    if branch_score > 0.0 and fuse_score == 0.0 and not (len(mid_epochs_inactive) >= 2 and set(mid_epochs_inactive) >= {1, 2}):
        return _finish("H2", "H2a", {"H2": branch_score, "H3": fuse_score, "H1": h1_score}, {"branch": branch_diag, "fuse": fuse_diag})

    # 3. Valley / Gap decisions
    if len(mid_epochs_inactive) >= 1 and sums[t_first].k_selected >= 1 and sums[t_last].k_selected >= 1:
        if max_bridge_jl <= thresholds.theta_disjoint_j and ep_jl <= thresholds.theta_disjoint_j:
            if anchored_core_only:
                return _finish("ABSTAIN", "ABSTAIN_ANCHORED_ONLY", {"ABSTAIN": 1.0}, {"note": "disjoint endpoints invisible to anchored-core baseline"})
            if ep_iso >= thresholds.theta_iso:
                return _finish("H5", "H5a", {"H5": ep_iso}, {"gap_epochs": mid_epochs_inactive})
            return _finish("ABSTAIN", "ABSTAIN_AMBIGUOUS", {"H5": ep_iso, "ABSTAIN": thresholds.theta_iso}, {"gap_epochs": mid_epochs_inactive})

        assert mid_pres is not None and mid_eff is not None and max_mid_dll is not None
        if flank_llr is not None and flank_llr <= thresholds.theta_flank_orth and mid_pres < thresholds.theta_mid_pres:
            return _finish("H5", "H5b", {"H5": abs(flank_llr)}, {"gap_epochs": mid_epochs_inactive, "max_mid_dll": round(max_mid_dll, 4)})
        if (
            mid_pres >= thresholds.theta_mid_pres
            and mid_eff >= thresholds.theta_eff_mid
            and max_mid_dll <= thresholds.theta_decouple
            and (flank_llr is None or flank_llr < thresholds.theta_flank_cont)
        ):
            if not spec_loci_gap and (flank_llr is None or flank_llr > thresholds.theta_flank_orth * 0.5):
                return _finish("ABSTAIN", "ABSTAIN_GAP", {"H4": 0.5, "ABSTAIN": 0.5}, {"note": "common-only gap without flank separation between H4 and N2"})
            return _finish("H4", "H4a", {"H4": mid_pres}, {"gap_epochs": mid_epochs_inactive, "max_mid_dll": round(max_mid_dll, 4)})
        if flank_llr is not None and flank_llr >= thresholds.theta_flank_cont:
            return _finish("H1", "H1_flank", {"H1": flank_llr}, {"gap_epochs": mid_epochs_inactive, "rescued_by_flanks": True})
        if flank_llr is not None and flank_llr <= thresholds.theta_flank_orth:
            return _finish("H5", "H5b", {"H5": abs(flank_llr)}, {"gap_epochs": mid_epochs_inactive})
        return _finish("ABSTAIN", "ABSTAIN_GAP", {"ABSTAIN": 1.0}, {"gap_epochs": mid_epochs_inactive, "max_mid_dll": round(max_mid_dll, 4)})

    # 4. Continuous trajectory arbitration: H1 vs H2a vs H3 (or H5a without gap)
    cand = {"H1": h1_score, "H2": branch_score, "H3": fuse_score}
    ranked = sorted(cand.items(), key=lambda kv: (-kv[1], kv[0]))
    top_lab, top_val = ranked[0]
    sec_val = ranked[1][1]
    if top_val <= 1e-6:
        if ep_jl <= thresholds.theta_disjoint_j and ep_iso >= thresholds.theta_iso and not anchored_core_only:
            return _finish("H5", "H5a", {"H5": ep_iso}, {"fuse": fuse_diag, "branch": branch_diag})
        return _finish("ABSTAIN", "ABSTAIN_AMBIGUOUS", cand, {"fuse": fuse_diag, "branch": branch_diag})
    if fuse_score > 0.0 and branch_score == 0.0:
        return _finish("H3", "H3", cand, {"fuse": fuse_diag, "branch": branch_diag})
    if branch_score > 0.0 and fuse_score == 0.0:
        return _finish("H2", "H2a", cand, {"branch": branch_diag, "fuse": fuse_diag})
    if (top_val - sec_val) < thresholds.delta_abstain and sec_val > 0.0:
        return _finish("ABSTAIN", "ABSTAIN_AMBIGUOUS", cand, {"fuse": fuse_diag, "branch": branch_diag})
    subtype = h1_subtype if top_lab == "H1" else ("H2a" if top_lab == "H2" else "H3")
    return _finish(top_lab, subtype, cand, {"fuse": fuse_diag, "branch": branch_diag})


def _classify_tier_s2(
    sums: list[EpochSummary],
    thresholds: TrackerThresholds,
) -> dict[str, Any] | None:
    """Classify Tier S2 conditional interaction trajectories when S2 pairs are supplied."""
    if not sums[0].s2_summaries:
        return None
    n_pairs = len(sums[0].s2_summaries)
    pair_diags: list[dict[str, Any]] = []
    any_powered = False

    best_flip: tuple[float, int] = (0.0, -1)
    best_reassem: tuple[float, int] = (0.0, -1)
    active_early_pairs: list[tuple[int, float]] = []
    active_late_pairs: list[tuple[int, float]] = []

    for p_idx in range(n_pairs):
        series = [s.s2_summaries[p_idx] for s in sums]
        powered = [not x.underpowered for x in series]
        if any(powered):
            any_powered = True
        # Pool early (H0, H1) and late (H3, H4) inverse-variance weighted contrasts
        def _pool(idxs: tuple[int, ...]) -> tuple[float, float, float, bool]:
            vals = [series[t] for t in idxs if not series[t].underpowered]
            if not vals:
                return 0.0, 1.0, 0.0, False
            # Require replication sign consistency with discovery in at least one epoch
            ws = [1.0 / max(v.se_rep ** 2, 1e-8) for v in vals]
            w_sum = sum(ws)
            mu = sum(w * v.contrast_rep for w, v in zip(ws, vals)) / w_sum
            se = math.sqrt(1.0 / w_sum)
            disc_mu = float(np.mean([v.contrast_disc for v in vals]))
            # Orient check: discovery and replication must agree in sign
            z = (mu / se) if (mu * disc_mu > 0) else 0.0
            return mu, se, z, True

        mu_e, se_e, z_e, ok_e = _pool((0, 1))
        mu_m, se_m, z_m, ok_m = _pool((1, 2))
        mu_l, se_l, z_l, ok_l = _pool((3, 4))
        # For H4b (intact H0, decoupled H1-H2, reassembled H3-H4), also check H0 alone
        s0 = series[0]
        ok_0 = not s0.underpowered
        z_0 = s0.z_rep if (s0.contrast_rep * s0.contrast_disc > 0) else 0.0

        pair_diags.append({
            "pair_id": series[0].pair_id,
            "z_early": round(z_e, 3),
            "z_h0": round(z_0, 3),
            "z_mid": round(z_m, 3),
            "z_late": round(z_l, 3),
        })

        if ok_e and abs(z_e) >= thresholds.theta_s2_z:
            active_early_pairs.append((p_idx, z_e))
        if ok_l and abs(z_l) >= thresholds.theta_s2_z:
            active_late_pairs.append((p_idx, z_l))

        # H2b: sign flip at same pair (early vs late opposite signs)
        if ok_e and ok_l and (mu_e * mu_l < 0):
            z_flip = abs(mu_e - mu_l) / math.sqrt(se_e ** 2 + se_l ** 2)
            if (
                abs(z_e) >= 0.75 * thresholds.theta_s2_z
                and abs(z_l) >= 0.75 * thresholds.theta_s2_z
                and z_flip >= thresholds.theta_s2_flip_z
                and z_flip > best_flip[0]
            ):
                best_flip = (z_flip, p_idx)

        # H4b: strong H0 + powered decoupled H1-H2 + strong H3-H4 (same or refreshed interaction)
        if ok_0 and ok_m and ok_l:
            if abs(z_0) >= thresholds.theta_s2_z and abs(z_m) < 1.5 and abs(z_l) >= thresholds.theta_s2_z:
                sc = min(abs(z_0), abs(z_l)) - abs(z_m)
                if sc > best_reassem[0]:
                    best_reassem = (sc, p_idx)

    if not any_powered:
        return {
            "label": "ABSTAIN",
            "subtype": "ABSTAIN_LOW_POWER",
            "scores": {"ABSTAIN": 1.0},
            "diagnostics": {"tier": "S2", "pairs": pair_diags},
        }
    if best_flip[1] >= 0:
        return {
            "label": "H2",
            "subtype": "H2b",
            "scores": {"H2": round(best_flip[0], 4)},
            "diagnostics": {"tier": "S2", "pairs": pair_diags, "flip_pair": best_flip[1]},
        }
    # H5a-S2: disjoint pair active early vs late (no pair active in both)
    early_set = {p for p, _ in active_early_pairs}
    late_set = {p for p, _ in active_late_pairs}
    if early_set and late_set and early_set.isdisjoint(late_set):
        return {
            "label": "H5",
            "subtype": "H5a_S2",
            "scores": {"H5": float(min(max(abs(z) for _, z in active_early_pairs), max(abs(z) for _, z in active_late_pairs)))},
            "diagnostics": {"tier": "S2", "pairs": pair_diags},
        }
    if best_reassem[1] >= 0:
        return {
            "label": "H4",
            "subtype": "H4b",
            "scores": {"H4": round(best_reassem[0], 4)},
            "diagnostics": {"tier": "S2", "pairs": pair_diags, "reassem_pair": best_reassem[1]},
        }
    if not early_set and not late_set:
        return {
            "label": "N1",
            "subtype": "NULL_ANCESTRY",
            "scores": {"N1": 1.0},
            "diagnostics": {"tier": "S2", "pairs": pair_diags},
        }
    return {
        "label": "ABSTAIN",
        "subtype": "ABSTAIN_AMBIGUOUS",
        "scores": {"ABSTAIN": 1.0},
        "diagnostics": {"tier": "S2", "pairs": pair_diags},
    }


# Frozen held-out L3 confusion tables from Phase 1 unseen evo-bench-v2 (`audits/evolution_benchmark_patch.json`)
# Rows = true regimes (separating N2a hard gaps from N2b flank-rescued H1); cols = tracker calls.
PHASE1_L3_CALIBRATION_TABLES: dict[str, dict[str, dict[str, int]]] = {
    "Mixed_L4": {
        "H1": {"H1": 16, "H2": 0, "H3": 0, "H4": 1, "H5": 2, "N1": 0, "ABSTAIN": 45},
        "H2": {"H1": 8, "H2": 6, "H3": 1, "H4": 0, "H5": 8, "N1": 0, "ABSTAIN": 41},
        "H3": {"H1": 16, "H2": 0, "H3": 29, "H4": 2, "H5": 0, "N1": 0, "ABSTAIN": 17},
        "H4": {"H1": 0, "H2": 0, "H3": 0, "H4": 44, "H5": 1, "N1": 0, "ABSTAIN": 19},
        "H5": {"H1": 0, "H2": 0, "H3": 0, "H4": 0, "H5": 32, "N1": 0, "ABSTAIN": 32},
        "N1": {"H1": 0, "H2": 0, "H3": 0, "H4": 0, "H5": 0, "N1": 55, "ABSTAIN": 9},
        "N2_gap": {"H1": 0, "H2": 0, "H3": 0, "H4": 1, "H5": 0, "N1": 0, "ABSTAIN": 31},
    },
    "Rare_L4": {
        "H1": {"H1": 20, "H2": 0, "H3": 0, "H4": 0, "H5": 1, "N1": 0, "ABSTAIN": 11},
        "H2": {"H1": 18, "H2": 9, "H3": 1, "H4": 2, "H5": 0, "N1": 0, "ABSTAIN": 2},
        "H3": {"H1": 2, "H2": 0, "H3": 29, "H4": 0, "H5": 0, "N1": 0, "ABSTAIN": 1},
        "H4": {"H1": 0, "H2": 0, "H3": 0, "H4": 31, "H5": 0, "N1": 0, "ABSTAIN": 1},
        "H5": {"H1": 0, "H2": 0, "H3": 0, "H4": 1, "H5": 14, "N1": 0, "ABSTAIN": 17},
        "N1": {"H1": 0, "H2": 0, "H3": 0, "H4": 0, "H5": 0, "N1": 29, "ABSTAIN": 3},
        "N2_gap": {"H1": 0, "H2": 0, "H3": 0, "H4": 0, "H5": 0, "N1": 0, "ABSTAIN": 16},
    },
    "Mixed_L6": {
        "H1": {"H1": 20, "H2": 1, "H3": 2, "H4": 1, "H5": 2, "N1": 0, "ABSTAIN": 6},
        "H2": {"H1": 1, "H2": 29, "H3": 0, "H4": 0, "H5": 0, "N1": 0, "ABSTAIN": 2},
        "H3": {"H1": 2, "H2": 0, "H3": 21, "H4": 1, "H5": 0, "N1": 0, "ABSTAIN": 8},
        "H4": {"H1": 0, "H2": 0, "H3": 0, "H4": 21, "H5": 1, "N1": 0, "ABSTAIN": 10},
        "H5": {"H1": 0, "H2": 0, "H3": 1, "H4": 1, "H5": 15, "N1": 0, "ABSTAIN": 15},
        "N1": {"H1": 0, "H2": 0, "H3": 0, "H4": 2, "H5": 0, "N1": 18, "ABSTAIN": 12},
        "N2_gap": {"H1": 0, "H2": 0, "H3": 0, "H4": 0, "H5": 0, "N1": 0, "ABSTAIN": 16},
    },
}


def calibrate_plausible_histories(
    call_label: str,
    *,
    breadth_l: int,
    tier_mix: str,
    calibration_tables: dict[str, dict[str, dict[str, int]]] | None = None,
    alpha_smooth: float = 0.5,
) -> tuple[str, dict[str, float]]:
    """Compute simulation-calibrated empirical Bayes posteriors over true regimes given `(call_label, envelope)`."""
    tables = calibration_tables if calibration_tables is not None else PHASE1_L3_CALIBRATION_TABLES
    if breadth_l >= 6 and "Mixed_L6" in tables:
        env_key = "Mixed_L6"
    elif tier_mix == "Rare" and "Rare_L4" in tables:
        env_key = "Rare_L4"
    else:
        env_key = "Mixed_L4"
    mat = tables[env_key]
    col_key = call_label if call_label in ("H1", "H2", "H3", "H4", "H5", "N1", "ABSTAIN") else "ABSTAIN"
    n_cols = 7
    liks: dict[str, float] = {}
    for true_reg, row in mat.items():
        row_tot = float(sum(row.values()))
        k_val = float(row.get(col_key, 0))
        liks[true_reg] = (k_val + alpha_smooth) / (row_tot + alpha_smooth * n_cols)
    tot = sum(liks.values())
    post = {r: round(v / max(tot, 1e-12), 4) for r, v in liks.items()}
    return env_key, post


EXISTENCE_FEATURE_NAMES: tuple[str, ...] = (
    "log1p_max_dll",
    "log1p_sum_pos_dll",
    "n_active_frac",
    "breadth_norm",
    "strong_epoch_frac",
)

HISTORY_CALIBRATION_CLASSES: tuple[str, ...] = ("H1", "H2", "H3", "H4", "H5", "N2_gap")

HISTORY_FEATURE_NAMES: tuple[str, ...] = (
    "call_h1",
    "call_h2",
    "call_h3",
    "call_h4",
    "call_h5",
    "call_h1a",
    "breadth_norm",
    "is_rare_tier",
    "log_min_act_dll",
    "log_sum_act_dll",
    "n_active_frac",
    "h1_score_clip",
    "ep_js",
    "ep_jl",
    "ep_iso",
    "min_step_jl",
    "fuse_score_clip",
    "early_cut_z_clip",
    "fuse_z_diff_clip",
    "branch_score_clip",
    "late_excl_neg_z_clip",
    "early_excl_neg_z_clip",
    "excl_shift_neg_z_clip",
    "has_gap",
    "mid_pres_clip",
    "mid_eff_clip",
    "flank_llr_clip",
)

# Frozen Phase 1 simulation-calibrated continuous evidence models (verified byte-identical
# across 16w/12w in audits/evolution_calibration.json, strictly fit on split_half=0 and
# validated out-of-sample on unseen split_half=1).
DEFAULT_EVIDENCE_CALIBRATOR: EvidenceCalibrator | None = EvidenceCalibrator(
    existence_feature_names=EXISTENCE_FEATURE_NAMES,
    existence_intercept=-8.515683,
    existence_weights=(1.77688, 1.10952, 2.948131, 0.0, 3.00384),
    existence_temp=1.0,
    history_classes=HISTORY_CALIBRATION_CLASSES,
    history_feature_names=HISTORY_FEATURE_NAMES,
    history_feature_means=(
        0.219839, 0.089812, 0.116622, 0.144772, 0.112601, 0.142091,
        0.567359, 0.252011, 0.680833, 0.866191, 0.775871, 0.230281,
        0.463129, 0.501273, 0.909997, 0.19344, 0.171069, 0.112788,
        0.722911, 0.127387, -0.166225, -0.095467, -0.011015, 0.536193,
        0.268973, 0.288937, -0.015077,
    ),
    history_feature_stds=(
        0.414138, 0.285913, 0.320969, 0.351871, 0.316104, 0.349144,
        0.230017, 0.434167, 0.200739, 0.146342, 0.192784, 0.325827,
        0.253322, 0.251715, 0.111397, 0.237422, 0.489946, 0.376926,
        0.871317, 0.424768, 0.666167, 0.339242, 0.381676, 0.498688,
        0.423401, 0.392529, 0.422953,
    ),
    history_intercept=(1.996819, 0.662037, -0.363065, -1.455444, 0.424682, -1.265028),
    history_weights=(
        (
            0.255793, -0.637666, -0.831839, -0.0725, 0.100453, -1.082754,
            -0.032254, 0.178159, 0.317227, -0.418827, 0.798596, 2.575909,
            -2.012718, 1.403607, 0.395315, 0.276062, -0.55332, 0.071315,
            -0.568597, -0.487444, 0.03317, -0.248553, -0.116303, 0.531799,
            -0.509573, 0.489866, 5.912974,
        ),
        (
            0.21149, 0.797427, 0.418707, -1.044706, -0.210762, 0.550795,
            -0.046547, -0.324105, 0.956606, -0.988588, 1.769899, -1.325549,
            0.291696, -0.625854, -0.332434, -0.514978, 0.125491, 0.26755,
            0.927774, 0.471185, 1.851574, -0.183799, 0.266371, -1.668668,
            0.568566, 0.133212, -0.166769,
        ),
        (
            -0.024704, -0.133814, 0.727692, 0.627335, -0.57385, 0.833227,
            -0.061575, -0.575354, -2.614957, 0.250552, 1.378016, -0.779978,
            0.982341, 0.326377, -0.215252, 0.691919, 0.603944, 0.240619,
            1.790832, 0.032169, -0.627681, -0.136861, -0.081284, -1.362739,
            0.911527, -0.148476, 0.394974,
        ),
        (
            -0.00883, 0.005121, -0.003426, 1.134206, 0.469612, -0.013081,
            0.349816, 0.241293, -0.276788, 0.698849, -2.101412, -0.004983,
            1.077838, 0.219139, 0.046103, -1.435317, -0.000872, -0.205948,
            -0.979262, 0.0877, 0.169543, -0.311103, -0.773792, -2.075831,
            1.327818, 0.068001, -3.476215,
        ),
        (
            -0.299072, -0.036071, -0.285829, -0.020724, 0.672628, -0.242317,
            -0.380788, 0.34172, 0.406009, 1.005883, -0.720711, -0.419479,
            -0.567577, -0.931339, 0.160009, 0.840796, -0.163793, 0.167341,
            -0.013294, -0.10876, -0.128056, 0.442356, 0.142228, 2.197315,
            -1.258852, 0.195127, -4.038491,
        ),
        (
            -0.134677, 0.005004, -0.025304, -0.623611, -0.45808, -0.04587,
            0.171347, 0.138287, 1.211903, -0.547869, -1.124388, -0.045919,
            0.22842, -0.39193, -0.05374, 0.141519, -0.01145, -0.540877,
            -1.157453, 0.00515, -1.298551, 0.43796, 0.56278, 2.378124,
            -1.039486, -0.73773, 1.373527,
        ),
    ),
    history_temp=1.185764,
    provenance={
        "existence_cv_nll": 0.08516,
        "existence_l2": 0.0001,
        "existence_temp": 1.0,
        "history_cv_nll_raw": 0.44997,
        "history_cv_nll_temp": 0.44312,
        "history_l2": 0.0005,
        "history_temp": 1.1858,
        "n_train_existence": 960,
        "n_train_existence_neg": 128,
        "n_train_existence_pos": 832,
        "n_train_history": 746,
        "train_history_class_counts": {"H1": 180, "H2": 128, "H3": 127, "H4": 123, "H5": 126, "N2_gap": 62},
        "calibration_artifact_sha256": "f6e76114634fe0d6c15eb56c3f3fff5d5678528b980aa07e0375dcfce243c2e4",
        "oos_existence_brier": 0.01639,
        "oos_n1a_strong_present": "0/128",
        "oos_n1b_strong_present": "0/64",
        "oos_history_ece": 0.0193,
        "oos_history_brier_balanced": 0.23613,
        "oos_history_strong_ge85_precision": "408/412",
        "oos_h1_strong_ge85_precision": "99/100",
    },
)


def _stratified_kfold_indices(y: np.ndarray, n_folds: int, seed_token: str) -> list[np.ndarray]:
    """Deterministic stratified K-fold validation index splits."""
    rng = np.random.default_rng(_seed_int(seed_token))
    folds: list[list[int]] = [[] for _ in range(n_folds)]
    for cls in sorted(set(int(v) for v in y.tolist())):
        idx = np.where(y == cls)[0]
        perm = rng.permutation(idx)
        for pos, row_i in enumerate(perm.tolist()):
            folds[pos % n_folds].append(row_i)
    return [np.array(sorted(f), dtype=np.int64) for f in folds]


def _fit_binary_monotone_logistic(
    x: np.ndarray,
    y: np.ndarray,
    sample_w: np.ndarray,
    *,
    l2_reg: float,
) -> tuple[float, np.ndarray]:
    """Fit weighted L2-regularized binary logistic regression with non-negative feature weights."""
    d = x.shape[1]
    w_sum = max(float(sample_w.sum()), 1.0)
    sw = sample_w / w_sum

    def _obj(params: np.ndarray) -> tuple[float, np.ndarray]:
        b0 = float(params[0])
        w = params[1:]
        z = np.clip(b0 + x @ w, -30.0, 30.0)
        p = 1.0 / (1.0 + np.exp(-z))
        # Stable binary cross-entropy: log(1 + exp(z)) - y*z
        nll = float((sw * (np.logaddexp(0.0, z) - y * z)).sum()) + 0.5 * l2_reg * float(w @ w)
        diff = sw * (p - y)
        g_b0 = float(diff.sum())
        g_w = x.T @ diff + l2_reg * w
        return nll, np.concatenate([[g_b0], g_w])

    bounds = [(None, None)] + [(0.0, None)] * d
    res = minimize(_obj, np.zeros(d + 1, dtype=np.float64), method="L-BFGS-B", jac=True, bounds=bounds)
    return float(res.x[0]), res.x[1:].astype(np.float64, copy=True)


def _fit_multinomial_logistic(
    x: np.ndarray,
    y: np.ndarray,
    sample_w: np.ndarray,
    n_classes: int,
    *,
    l2_reg: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Fit weighted L2-regularized multinomial logistic regression via L-BFGS-B."""
    n, d = x.shape
    sw = sample_w / max(float(sample_w.sum()), 1.0)
    y_oh = np.zeros((n, n_classes), dtype=np.float64)
    y_oh[np.arange(n), y] = 1.0

    def _obj(params: np.ndarray) -> tuple[float, np.ndarray]:
        mat = params.reshape(n_classes, d + 1)
        b = mat[:, 0]
        w = mat[:, 1:]
        logits = x @ w.T + b[None, :]
        mx = logits.max(axis=1, keepdims=True)
        ex = np.exp(np.clip(logits - mx, -40.0, 0.0))
        probs = ex / np.maximum(ex.sum(axis=1, keepdims=True), _LOG_EPS)
        log_p = (logits - mx) - np.log(np.maximum(ex.sum(axis=1, keepdims=True), _LOG_EPS))
        nll = -float((sw[:, None] * y_oh * log_p).sum()) + 0.5 * l2_reg * float((w * w).sum())
        diff = sw[:, None] * (probs - y_oh)
        g_b = diff.sum(axis=0)
        g_w = diff.T @ x + l2_reg * w
        grad = np.hstack([g_b[:, None], g_w])
        return nll, grad.ravel()

    res = minimize(
        _obj,
        np.zeros(n_classes * (d + 1), dtype=np.float64),
        method="L-BFGS-B",
        jac=True,
        options={"maxiter": 400, "ftol": 1e-10},
    )
    mat = res.x.reshape(n_classes, d + 1)
    return mat[:, 0].astype(np.float64, copy=True), mat[:, 1:].astype(np.float64, copy=True)


def _fit_temperature_binary(logits: np.ndarray, y: np.ndarray, sample_w: np.ndarray) -> float:
    """Fit out-of-fold temperature `T >= 1.0` minimizing weighted binary NLL."""
    sw = sample_w / max(float(sample_w.sum()), 1.0)

    def _obj(t_arr: np.ndarray) -> float:
        t = float(t_arr[0])
        z = np.clip(logits / t, -30.0, 30.0)
        return float((sw * (np.logaddexp(0.0, z) - y * z)).sum())

    res = minimize(_obj, np.array([1.0], dtype=np.float64), method="L-BFGS-B", bounds=[(1.0, 10.0)])
    return float(res.x[0])


def _fit_temperature_multinomial(logits: np.ndarray, y: np.ndarray, sample_w: np.ndarray) -> float:
    """Fit out-of-fold temperature `T >= 1.0` minimizing weighted multinomial NLL."""
    n, k = logits.shape
    sw = sample_w / max(float(sample_w.sum()), 1.0)
    y_oh = np.zeros((n, k), dtype=np.float64)
    y_oh[np.arange(n), y] = 1.0

    def _obj(t_arr: np.ndarray) -> float:
        t = float(t_arr[0])
        sc = logits / t
        mx = sc.max(axis=1, keepdims=True)
        ex = np.exp(np.clip(sc - mx, -40.0, 0.0))
        log_p = (sc - mx) - np.log(np.maximum(ex.sum(axis=1, keepdims=True), _LOG_EPS))
        return -float((sw[:, None] * y_oh * log_p).sum())

    res = minimize(_obj, np.array([1.0], dtype=np.float64), method="L-BFGS-B", bounds=[(1.0, 10.0)])
    return float(res.x[0])


def _true_history_target(regime: str, subtype: str) -> str | None:
    """Map Phase 1 simulation `(regime, subtype)` to the 6-class history target."""
    if regime in ("H1", "H2", "H3", "H4", "H5"):
        return regime
    if regime == "N2":
        return "H1" if subtype == "N2b" else "N2_gap"
    return None


def fit_evidence_calibrator(
    train_records: list[dict[str, Any]],
    *,
    seed_token: str = "evo-cal-v1",
) -> tuple[EvidenceCalibrator, dict[str, Any]]:
    """Fit monotone Existence + regularized multinomial History calibrators strictly on Phase 1 train split.

    Each record must contain `regime`, `subtype`, `existence_features`, `history_features`, and `history_evaluable`.
    Uses 5-fold stratified CV for L2 regularization and out-of-fold temperature scaling (`T >= 1.0`)
    with balanced class weights so unequal simulation replicate counts never bias Bayesian priors.
    """
    # 1. Axis 1: Binary monotone Existence calibrator (H1..H5, N2, H_pulse vs N1)
    ex_rows = [r for r in train_records if r["regime"] in ("H1", "H2", "H3", "H4", "H5", "N2", "H_pulse", "N1")]
    x_ex = np.array(
        [[float(r["existence_features"][k]) for k in EXISTENCE_FEATURE_NAMES] for r in ex_rows],
        dtype=np.float64,
    )
    y_ex = np.array([0.0 if r["regime"] == "N1" else 1.0 for r in ex_rows], dtype=np.float64)
    n_pos = max(float((y_ex == 1.0).sum()), 1.0)
    n_neg = max(float((y_ex == 0.0).sum()), 1.0)
    w_ex = np.where(y_ex == 1.0, 0.5 / n_pos, 0.5 / n_neg)

    folds_ex = _stratified_kfold_indices(y_ex.astype(np.int64), 5, f"{seed_token}|ex")
    best_ex_lam = 1e-2
    best_ex_nll = math.inf
    best_ex_oof = np.zeros(len(y_ex), dtype=np.float64)
    for lam in (1e-4, 1e-3, 1e-2, 5e-2, 2e-1):
        oof = np.zeros(len(y_ex), dtype=np.float64)
        for val_idx in folds_ex:
            tr_mask = np.ones(len(y_ex), dtype=bool)
            tr_mask[val_idx] = False
            b0, w = _fit_binary_monotone_logistic(x_ex[tr_mask], y_ex[tr_mask], w_ex[tr_mask], l2_reg=lam)
            oof[val_idx] = b0 + x_ex[val_idx] @ w
        z = np.clip(oof, -30.0, 30.0)
        cv_nll = float(((w_ex / w_ex.sum()) * (np.logaddexp(0.0, z) - y_ex * z)).sum())
        if cv_nll < best_ex_nll:
            best_ex_nll = cv_nll
            best_ex_lam = lam
            best_ex_oof = oof
    ex_temp = _fit_temperature_binary(best_ex_oof, y_ex, w_ex)
    ex_b0, ex_w = _fit_binary_monotone_logistic(x_ex, y_ex, w_ex, l2_reg=best_ex_lam)

    # 2. Axis 2: 6-class regularized multinomial History calibrator on evaluable records
    cls_to_i = {c: i for i, c in enumerate(HISTORY_CALIBRATION_CLASSES)}
    h_rows = []
    h_targets = []
    for r in train_records:
        if not r.get("history_evaluable", False):
            continue
        tgt = _true_history_target(str(r["regime"]), str(r.get("subtype", "")))
        if tgt is not None:
            h_rows.append(r)
            h_targets.append(cls_to_i[tgt])
    if len(h_rows) < 30:
        raise ValueError(f"Insufficient evaluable history training rows ({len(h_rows)})")

    x_h_raw = np.array(
        [[float(r["history_features"][k]) for k in HISTORY_FEATURE_NAMES] for r in h_rows],
        dtype=np.float64,
    )
    y_h = np.array(h_targets, dtype=np.int64)
    n_cls = len(HISTORY_CALIBRATION_CLASSES)
    # Equal class prior weights across all present classes
    cls_counts = np.bincount(y_h, minlength=n_cls).astype(np.float64)
    w_h = np.array([1.0 / max(cls_counts[c], 1.0) for c in y_h.tolist()], dtype=np.float64)
    w_h /= float(w_h.sum())

    mu_h = x_h_raw.mean(axis=0)
    sd_h = np.maximum(x_h_raw.std(axis=0), 1e-3)
    x_h = (x_h_raw - mu_h) / sd_h

    folds_h = _stratified_kfold_indices(y_h, 5, f"{seed_token}|hist")
    best_h_lam = 1e-2
    best_h_nll = math.inf
    best_h_oof = np.zeros((len(y_h), n_cls), dtype=np.float64)
    for lam in (1e-4, 5e-4, 2e-3, 1e-2, 5e-2, 2e-1):
        oof = np.zeros((len(y_h), n_cls), dtype=np.float64)
        for val_idx in folds_h:
            tr_mask = np.ones(len(y_h), dtype=bool)
            tr_mask[val_idx] = False
            b_f, w_f = _fit_multinomial_logistic(x_h[tr_mask], y_h[tr_mask], w_h[tr_mask], n_cls, l2_reg=lam)
            oof[val_idx] = x_h[val_idx] @ w_f.T + b_f[None, :]
        mx = oof.max(axis=1, keepdims=True)
        ex = np.exp(np.clip(oof - mx, -40.0, 0.0))
        log_p = (oof - mx) - np.log(np.maximum(ex.sum(axis=1, keepdims=True), _LOG_EPS))
        cv_nll = -float((w_h * log_p[np.arange(len(y_h)), y_h]).sum())
        if cv_nll < best_h_nll:
            best_h_nll = cv_nll
            best_h_lam = lam
            best_h_oof = oof
    h_temp = _fit_temperature_multinomial(best_h_oof, y_h, w_h)
    h_b, h_w = _fit_multinomial_logistic(x_h, y_h, w_h, n_cls, l2_reg=best_h_lam)

    # Compute out-of-fold calibrated NLL on train split for provenance
    sc_oof = best_h_oof / h_temp
    mx_o = sc_oof.max(axis=1, keepdims=True)
    ex_o = np.exp(np.clip(sc_oof - mx_o, -40.0, 0.0))
    log_po = (sc_oof - mx_o) - np.log(np.maximum(ex_o.sum(axis=1, keepdims=True), _LOG_EPS))
    cal_oof_nll = -float((w_h * log_po[np.arange(len(y_h)), y_h]).sum())

    diag = {
        "n_train_existence": len(ex_rows),
        "n_train_existence_pos": int(n_pos),
        "n_train_existence_neg": int(n_neg),
        "existence_l2": best_ex_lam,
        "existence_cv_nll": round(best_ex_nll, 5),
        "existence_temp": round(ex_temp, 4),
        "n_train_history": len(h_rows),
        "train_history_class_counts": {c: int(cls_counts[i]) for i, c in enumerate(HISTORY_CALIBRATION_CLASSES)},
        "history_l2": best_h_lam,
        "history_cv_nll_raw": round(best_h_nll, 5),
        "history_cv_nll_temp": round(cal_oof_nll, 5),
        "history_temp": round(h_temp, 4),
    }
    cal = EvidenceCalibrator(
        existence_feature_names=EXISTENCE_FEATURE_NAMES,
        existence_intercept=float(ex_b0),
        existence_weights=tuple(float(v) for v in ex_w.tolist()),
        existence_temp=float(ex_temp),
        history_classes=HISTORY_CALIBRATION_CLASSES,
        history_feature_names=HISTORY_FEATURE_NAMES,
        history_feature_means=tuple(float(v) for v in mu_h.tolist()),
        history_feature_stds=tuple(float(v) for v in sd_h.tolist()),
        history_intercept=tuple(float(v) for v in h_b.tolist()),
        history_weights=tuple(tuple(float(v) for v in row.tolist()) for row in h_w),
        history_temp=float(h_temp),
        provenance=diag,
    )
    return cal, diag


def evaluate_evidence_calibrator(
    calibrator: EvidenceCalibrator,
    eval_records: list[dict[str, Any]],
) -> dict[str, Any]:
    """Strict out-of-sample evaluation of Existence and History calibration vs. static lookup tables."""
    # 1. Axis 1 Existence evaluation
    ex_rows = [r for r in eval_records if r["regime"] in ("H1", "H2", "H3", "H4", "H5", "N2", "H_pulse", "N1")]
    ex_brier = 0.0
    ex_nll = 0.0
    n1_total = 0
    n1_strong_present = 0
    n1_weak_present = 0
    pulse_total = 0
    pulse_strong_present = 0
    pulse_hist_unresolved = 0
    pos_total = 0
    pos_strong_present = 0
    if ex_rows:
        y_ex = np.array([0.0 if r["regime"] == "N1" else 1.0 for r in ex_rows], dtype=np.float64)
        n_pos = max(float((y_ex == 1.0).sum()), 1.0)
        n_neg = max(float((y_ex == 0.0).sum()), 1.0)
        w_ex = np.where(y_ex == 1.0, 0.5 / n_pos, 0.5 / n_neg)
        p_ex = np.array([calibrator.predict_existence(r["existence_features"]) for r in ex_rows], dtype=np.float64)
        p_clip = np.clip(p_ex, 1e-6, 1.0 - 1e-6)
        ex_brier = float((w_ex * ((p_ex - y_ex) ** 2)).sum())
        ex_nll = -float((w_ex * (y_ex * np.log(p_clip) + (1.0 - y_ex) * np.log(1.0 - p_clip))).sum())
        for r, pr in zip(ex_rows, p_ex.tolist(), strict=True):
            n_act = int(round(5.0 * float(r["existence_features"]["n_active_frac"])))
            strong_ep = int(round(5.0 * float(r["existence_features"]["strong_epoch_frac"])))
            sum_pos = math.expm1(float(r["existence_features"]["log1p_sum_pos_dll"]))
            br = int(round(12.0 * float(r["existence_features"]["breadth_norm"])))
            is_strong = (n_act >= 1 and pr >= 0.85 and (strong_ep >= 1 or (sum_pos >= 20.0 and br >= 4)))
            if r["regime"] == "N1":
                n1_total += 1
                if is_strong:
                    n1_strong_present += 1
                elif n_act >= 1:
                    n1_weak_present += 1
            elif r["regime"] == "H_pulse":
                pulse_total += 1
                if is_strong:
                    pulse_strong_present += 1
                if not r.get("history_evaluable", False):
                    pulse_hist_unresolved += 1
            else:
                pos_total += 1
                if is_strong:
                    pos_strong_present += 1

    # 2. Axis 2 History evaluation (continuous calibrator vs. legacy static table on identical rows)
    cls_to_i = {c: i for i, c in enumerate(HISTORY_CALIBRATION_CLASSES)}
    n_cls = len(HISTORY_CALIBRATION_CLASSES)
    h_rows = []
    h_targets = []
    for r in eval_records:
        if not r.get("history_evaluable", False):
            continue
        tgt = _true_history_target(str(r["regime"]), str(r.get("subtype", "")))
        if tgt is not None:
            h_rows.append(r)
            h_targets.append(cls_to_i[tgt])

    def _score_probs(prob_dicts: list[dict[str, float]], rows: list[dict[str, Any]], tgts: list[int]) -> dict[str, Any]:
        if not rows:
            return {"n": 0}
        y_arr = np.array(tgts, dtype=np.int64)
        p_mat = np.array(
            [[float(pd.get(c, 0.0)) for c in HISTORY_CALIBRATION_CLASSES] for pd in prob_dicts],
            dtype=np.float64,
        )
        p_mat = p_mat / np.maximum(p_mat.sum(axis=1, keepdims=True), 1e-12)
        y_oh = np.zeros((len(rows), n_cls), dtype=np.float64)
        y_oh[np.arange(len(rows)), y_arr] = 1.0

        # Unweighted & class-balanced NLL and multi-class Brier
        p_clip = np.clip(p_mat, 1e-6, 1.0)
        nll_vec = -np.log(p_clip[np.arange(len(rows)), y_arr])
        brier_vec = ((p_mat - y_oh) ** 2).sum(axis=1)
        cls_cnt = np.bincount(y_arr, minlength=n_cls).astype(np.float64)
        w_bal = np.array([1.0 / max(cls_cnt[c], 1.0) for c in tgts], dtype=np.float64)
        w_bal /= float(w_bal.sum())

        # Reliability / ECE on called H1..H5 probability of primary call
        called_pairs: list[tuple[float, int, str, str]] = []
        for r, pd, yi in zip(rows, prob_dicts, tgts, strict=True):
            lab = str(r["call_label"])
            if lab in ("H1", "H2", "H3", "H4", "H5"):
                p_call = float(pd.get(lab, 0.0))
                ok = int(HISTORY_CALIBRATION_CLASSES[yi] == lab)
                called_pairs.append((p_call, ok, lab, str(r.get("subtype", ""))))

        ece = 0.0
        bins_out = []
        if called_pairs:
            edges = (0.0, 0.50, 0.70, 0.85, 0.93, 1.01)
            tot_c = len(called_pairs)
            for lo, hi in zip(edges[:-1], edges[1:]):
                sub = [(p, ok) for p, ok, _, _ in called_pairs if lo <= p < hi]
                if not sub:
                    continue
                mean_p = sum(p for p, _ in sub) / len(sub)
                acc = sum(ok for _, ok in sub) / len(sub)
                ece += (len(sub) / tot_c) * abs(acc - mean_p)
                bins_out.append({
                    "bin": f"[{lo:.2f},{min(hi, 1.0):.2f})",
                    "n": len(sub),
                    "correct": sum(ok for _, ok in sub),
                    "mean_conf": round(mean_p, 4),
                    "emp_acc": round(acc, 4),
                })

        # Strong (>= 0.85) vs Weak (< 0.85) precision overall and per called label
        by_lab: dict[str, dict[str, Any]] = {}
        for lab in ("H1", "H2", "H3", "H4", "H5"):
            sub_l = [(p, ok) for p, ok, cl, _ in called_pairs if cl == lab]
            st_l = [(p, ok) for p, ok in sub_l if p >= 0.85]
            wk_l = [(p, ok) for p, ok in sub_l if p < 0.85]
            by_lab[lab] = {
                "called_n": len(sub_l),
                "called_correct": sum(ok for _, ok in sub_l),
                "strong_ge85_n": len(st_l),
                "strong_ge85_correct": sum(ok for _, ok in st_l),
                "strong_ge85_precision": round(sum(ok for _, ok in st_l) / len(st_l), 4) if st_l else None,
                "weak_lt85_n": len(wk_l),
                "weak_lt85_correct": sum(ok for _, ok in wk_l),
                "weak_lt85_precision": round(sum(ok for _, ok in wk_l) / len(wk_l), 4) if wk_l else None,
                "max_conf": round(max((p for p, _ in sub_l), default=0.0), 4),
                "min_conf": round(min((p for p, _ in sub_l), default=0.0), 4),
            }
        st_all = [(p, ok) for p, ok, _, _ in called_pairs if p >= 0.85]
        wk_all = [(p, ok) for p, ok, _, _ in called_pairs if p < 0.85]
        return {
            "n_evaluable": len(rows),
            "n_called_h1_h5": len(called_pairs),
            "nll_unweighted": round(float(nll_vec.mean()), 5),
            "nll_balanced": round(float((w_bal * nll_vec).sum()), 5),
            "brier_unweighted": round(float(brier_vec.mean()), 5),
            "brier_balanced": round(float((w_bal * brier_vec).sum()), 5),
            "called_ece": round(float(ece), 4),
            "strong_ge85_total": len(st_all),
            "strong_ge85_correct": sum(ok for _, ok in st_all),
            "strong_ge85_precision": round(sum(ok for _, ok in st_all) / len(st_all), 4) if st_all else None,
            "weak_lt85_total": len(wk_all),
            "weak_lt85_correct": sum(ok for _, ok in wk_all),
            "weak_lt85_precision": round(sum(ok for _, ok in wk_all) / len(wk_all), 4) if wk_all else None,
            "reliability_bins": bins_out,
            "by_called_label": by_lab,
        }

    cal_probs = [calibrator.predict_history(r["history_features"]) for r in h_rows]
    # Legacy static table baseline (renormalized over the same 6 history classes for apples-to-apples comparison)
    tab_probs = []
    for r in h_rows:
        _, raw_p = calibrate_plausible_histories(
            str(r["call_label"]),
            breadth_l=int(r.get("breadth_l", 4)),
            tier_mix=str(r.get("tier_mix", "Mixed")),
        )
        sub_p = {c: float(raw_p.get(c, 0.0)) for c in HISTORY_CALIBRATION_CLASSES}
        s = sum(sub_p.values())
        tab_probs.append({c: v / max(s, 1e-12) for c, v in sub_p.items()})

    return {
        "existence": {
            "n_eval": len(ex_rows),
            "brier_balanced": round(ex_brier, 5),
            "nll_balanced": round(ex_nll, 5),
            "n1_total": n1_total,
            "n1_strong_present": n1_strong_present,
            "n1_weak_present": n1_weak_present,
            "pulse_total": pulse_total,
            "pulse_strong_present": pulse_strong_present,
            "pulse_history_unresolved": pulse_hist_unresolved,
            "multi_epoch_pos_total": pos_total,
            "multi_epoch_pos_strong_present": pos_strong_present,
        },
        "history_continuous": _score_probs(cal_probs, h_rows, h_targets),
        "history_legacy_table": _score_probs(tab_probs, h_rows, h_targets),
    }


def _build_evolution_evidence(
    *,
    label: str,
    subtype: str,
    baseline_mode: str,
    epochs: list[EpochData],
    sums: list[EpochSummary],
    thresholds: TrackerThresholds,
    active_epochs: list[int],
    mid_epochs_inactive: list[int],
    max_raw: float,
    h1_score: float,
    h1_subtype: str,
    branch_score: float,
    fuse_score: float,
    ep_js: float,
    ep_jl: float,
    ep_iso: float,
    max_bridge_jl: float,
    step_jl: list[float],
    mid_pres: float | None,
    mid_eff: float | None,
    max_mid_dll: float | None,
    flank_llr: float | None,
    spec_loci_gap: tuple[int, ...],
    fuse_diag: dict[str, Any],
    branch_diag: dict[str, Any],
    ce_cache: CrossEpochCache,
    calibrator: EvidenceCalibrator | None = None,
) -> EvolutionEvidence:
    """Assemble decoupled Pattern Existence (Axis 1) and Evolutionary History (Axis 2) evidence."""
    # 1. Characterize observation envelope from actual replicated active loci
    active_locus_sets = [s.modules[0].active_loci for s in sums if s.modules]
    breadth_l = max((len(a) for a in active_locus_sets), default=0)
    union_act = sorted({i for a in active_locus_sets for i in a})
    loci_ref = epochs[0].loci_rep
    if union_act:
        tiers = [loci_ref[i].tier for i in union_act]
    else:
        tiers = [loc.tier for loc in loci_ref]
    n_rare_lc = sum(t in ("rare_pair", "local_combination") for t in tiers)
    n_rare = sum(t == "rare_pair" for t in tiers)
    if not tiers:
        tier_mix = "None"
    elif n_rare == len(tiers) or (n_rare_lc == len(tiers) and n_rare >= max(1, len(tiers) // 2)):
        tier_mix = "Rare"
    elif n_rare_lc == 0:
        tier_mix = "Common"
    else:
        tier_mix = "Mixed"

    # Per-epoch existence records (Axis 1)
    strong_dll_floor = max(3.0 * thresholds.theta_adj, 15.0)
    per_epoch_recs: list[EpochExistenceRecord] = []
    strong_epochs: list[int] = []
    for t, s in enumerate(sums):
        act_t = s.modules[0].active_loci if s.modules else ()
        n_act_t = len(act_t)
        dll_eff = float(s.total_dll_adj_k1)
        # Expected carrier mass across active loci (or top observed loci)
        idx_for_eff = act_t if act_t else tuple(range(len(s.eff_carriers_rep)))
        eff_vals = [float(np.max(s.eff_carriers_rep[i])) for i in idx_for_eff if len(s.eff_carriers_rep[i]) > 0]
        med_eff_t = float(np.median(eff_vals)) if eff_vals else 0.0
        if s.k_selected >= 1 and dll_eff >= strong_dll_floor and n_act_t >= 4:
            st_t = "strong"
            strong_epochs.append(t)
        elif s.k_selected >= 1:
            st_t = "weak"
        elif (baseline_mode == "pc_adjusted" and s.total_dll_raw_k1 >= thresholds.theta_raw) or med_eff_t >= thresholds.theta_eff_mid:
            st_t = "absent"
        else:
            st_t = "unpowered"
        per_epoch_recs.append(EpochExistenceRecord(
            epoch=t,
            dll_raw=round(float(s.total_dll_raw_k1), 4),
            dll_adj=round(dll_eff, 4),
            k_selected=int(s.k_selected),
            active_loci=n_act_t,
            eff_carriers=round(med_eff_t, 2),
            state=st_t,
        ))

    dll_active_vals = [float(s.total_dll_adj_k1) for s in sums]
    max_dll_active = max(dll_active_vals) if dll_active_vals else 0.0
    sum_pos_dll_active = sum(max(0.0, v) for v in dll_active_vals)
    min_active_dll = min((float(sums[t].total_dll_adj_k1) for t in active_epochs), default=0.0)
    out_of_env = bool(max_dll_active > 250.0 or sum_pos_dll_active > 600.0 or breadth_l > 12)

    if len(active_epochs) == 0:
        temporal_span = "none"
    elif len(active_epochs) == 1:
        temporal_span = "single_epoch"
    elif len(active_epochs) == len(sums):
        temporal_span = "all_epochs"
    else:
        temporal_span = "multi_epoch"

    exist_feats: dict[str, float] = {
        "log1p_max_dll": round(min(math.log1p(max(0.0, max_dll_active)), math.log1p(250.0)), 6),
        "log1p_sum_pos_dll": round(min(math.log1p(max(0.0, sum_pos_dll_active)), math.log1p(600.0)), 6),
        "n_active_frac": round(len(active_epochs) / float(len(sums)), 6),
        "breadth_norm": round(min(float(breadth_l), 12.0) / 12.0, 6),
        "strong_epoch_frac": round(len(strong_epochs) / float(len(sums)), 6),
    }

    if calibrator is not None:
        p_present = calibrator.predict_existence(exist_feats)
    else:
        # Smooth monotone analytical fallback when no fitted calibrator is supplied
        z_fb = 0.45 * (max_dll_active - thresholds.theta_adj) + 0.12 * max(0.0, sum_pos_dll_active - thresholds.theta_adj)
        p_present = float(1.0 / (1.0 + math.exp(-float(np.clip(z_fb, -20.0, 20.0)))))

    ex_reasons: list[str] = []
    if len(active_epochs) >= 1:
        ex_call = "PRESENT"
        ex_conf = p_present
        if p_present >= 0.85 and (len(strong_epochs) >= 1 or (sum_pos_dll_active >= 20.0 and breadth_l >= 4)):
            ex_state = "STRONG_EVIDENCE"
        else:
            ex_state = "WEAK_EVIDENCE"
        ep_tag = ", ".join(f"H{t}" for t in active_epochs)
        ex_reasons.append(
            f"replicated multi-chromosome association in {ep_tag} "
            f"(max_dll={max_dll_active:.1f}, sum_pos_dll={sum_pos_dll_active:.1f}, L={breadth_l})"
        )
        if temporal_span == "single_epoch":
            ex_reasons.append(f"confined to single horizon H{active_epochs[0]}")
        if out_of_env:
            ex_reasons.append("signal strength exceeds Phase 1 simulation envelope (saturated calibration features)")
    elif baseline_mode == "pc_adjusted" and max_raw >= thresholds.theta_raw:
        ex_call = "NULL_ANCESTRY"
        ex_conf = 1.0 - p_present
        ex_state = "STRONG_EVIDENCE" if (ex_conf >= 0.85 and max_dll_active < 0.75 * thresholds.theta_adj) else "WEAK_EVIDENCE"
        ex_reasons.append(
            f"raw cohesion (max_raw={max_raw:.1f}) collapses under PC baseline (max_adj={max_dll_active:.1f} < {thresholds.theta_adj})"
        )
    else:
        ex_call = "UNRESOLVED"
        ex_conf = p_present
        ex_state = "INSUFFICIENT_EVIDENCE"
        ex_reasons.append(f"no epoch cleared module threshold (max_dll={max_dll_active:.1f}, max_raw={max_raw:.1f})")

    base_txt = "beyond PC baseline" if baseline_mode == "pc_adjusted" else "ancestry-inclusive"
    if ex_call == "PRESENT":
        ep_tag = ", ".join(f"H{t}" for t in active_epochs)
        ex_narr = (
            f"{'Strong' if ex_state == 'STRONG_EVIDENCE' else 'Weak'} evidence that a multi-chromosome pattern "
            f"exists ({base_txt}) in {ep_tag} (P={ex_conf:.2f}, max_dll={max_dll_active:.1f}, L={breadth_l})."
        )
    elif ex_call == "NULL_ANCESTRY":
        ex_narr = (
            f"{'Strong' if ex_state == 'STRONG_EVIDENCE' else 'Weak'} evidence that raw cohesion "
            f"(max_raw={max_raw:.1f}) is explained by smooth PC ancestry (P_null={ex_conf:.2f}, max_adj={max_dll_active:.1f})."
        )
    else:
        ex_narr = f"Insufficient evidence for a multi-chromosome association ({base_txt}; max_dll={max_dll_active:.1f})."

    existence_ev = PatternExistenceEvidence(
        baseline_mode=baseline_mode,
        call=ex_call,
        epistemic_state=ex_state,
        confidence=round(float(ex_conf), 4),
        p_present=round(float(p_present), 4),
        temporal_span=temporal_span,
        active_epochs=tuple(active_epochs),
        strong_epochs=tuple(strong_epochs),
        max_dll_active=round(float(max_dll_active), 4),
        min_active_dll=round(float(min_active_dll), 4),
        sum_pos_dll_active=round(float(sum_pos_dll_active), 4),
        max_dll_raw=round(float(max_raw), 4),
        max_active_breadth=breadth_l,
        out_of_envelope_high_snr=out_of_env,
        per_epoch=tuple(per_epoch_recs),
        reasons=tuple(ex_reasons),
        narrative=ex_narr,
    )

    # 2. Active competitor-refutation diagnostics (even when no fusion/branching candidate nominated)
    f_cand = ce_cache.fusion
    b_cand = ce_cache.branching
    f_probe = ce_cache.fusion_refute
    b_probe = ce_cache.branching_refute

    # Pick fusion stats from active fusion candidate when fusion was detected/nominated, else weakest early cut probe
    f_use = f_cand if (f_cand is not None and (fuse_score > 0.0 or f_probe is None)) else f_probe
    be_r = None if f_use is None else f_use.get("be_r")
    bl_r = None if f_use is None else f_use.get("bl_r")
    z_fuse_diff = None if f_use is None else f_use.get("z_diff_r")

    b_use = b_cand if (b_cand is not None and (branch_score > 0.0 or b_probe is None)) else b_probe
    ex_l_r = None if b_use is None else b_use.get("ex_l_r")
    ex_e_r = None if b_use is None else b_use.get("ex_e_r")
    z_excl_diff = None if b_use is None else b_use.get("z_dex_r")
    p12_l_r = None if b_use is None else b_use.get("p12_l_r")

    w_fuse_e = None if be_r is None else round(float(be_r.w), 1)
    w_fuse_l = None if bl_r is None else round(float(bl_r.w), 1)
    car_fuse_e = None if be_r is None else round(float(be_r.min_block_carriers), 2)
    car_fuse_l = None if bl_r is None else round(float(bl_r.min_block_carriers), 2)
    w_excl_l = None if ex_l_r is None else round(float(ex_l_r.w), 1)
    w_excl_e = None if ex_e_r is None else round(float(ex_e_r.w), 1)

    early_cut_powered = bool(
        be_r is not None
        and be_r.w >= thresholds.min_pair_w
        and be_r.min_block_carriers >= thresholds.min_cut_carriers
    )
    late_cut_powered = bool(
        bl_r is not None
        and bl_r.w >= thresholds.min_pair_w
        and bl_r.min_block_carriers >= thresholds.min_cut_carriers
    )
    late_excl_powered = bool(ex_l_r is not None and ex_l_r.w >= thresholds.min_excl_w)
    early_excl_powered = bool(ex_e_r is not None and ex_e_r.w >= thresholds.min_excl_w)

    h3_actively_refuted = bool(
        fuse_score == 0.0
        and early_cut_powered
        and be_r is not None
        and be_r.z >= 2.0
        and (z_fuse_diff is None or z_fuse_diff < thresholds.theta_pair_jump)
    )
    h2_static_early = bool(
        early_excl_powered
        and late_excl_powered
        and ex_e_r is not None
        and ex_l_r is not None
        and ex_e_r.z <= -1.5
        and (z_excl_diff is None or z_excl_diff > -1.2)
    )
    h2_non_exclusive = bool(
        branch_score == 0.0
        and late_excl_powered
        and ex_l_r is not None
        and ex_l_r.z > -1.2
        and (p12_l_r is None or p12_l_r.z > 0.5)
    )
    h2_actively_refuted = bool(branch_score == 0.0 and (h2_static_early or h2_non_exclusive))

    comp_refute: dict[str, Any] = {
        "early_cut_z": None if be_r is None else round(float(be_r.z), 3),
        "early_cut_w": w_fuse_e,
        "early_cut_carriers": car_fuse_e,
        "early_cut_powered": early_cut_powered,
        "early_cut_s1_chroms": None if f_use is None else f_use.get("s1_chroms"),
        "early_cut_s2_chroms": None if f_use is None else f_use.get("s2_chroms"),
        "late_cut_z": None if bl_r is None else round(float(bl_r.z), 3),
        "late_cut_w": w_fuse_l,
        "late_cut_carriers": car_fuse_l,
        "late_cut_powered": late_cut_powered,
        "fuse_z_diff": None if z_fuse_diff is None else round(float(z_fuse_diff), 3),
        "h3_actively_refuted": h3_actively_refuted,
        "late_excl_z": None if ex_l_r is None else round(float(ex_l_r.z), 3),
        "late_excl_w": w_excl_l,
        "early_excl_z": None if ex_e_r is None else round(float(ex_e_r.z), 3),
        "early_excl_w": w_excl_e,
        "excl_z_diff": None if z_excl_diff is None else round(float(z_excl_diff), 3),
        "late_p12_z": None if p12_l_r is None else round(float(p12_l_r.z), 3),
        "h2_actively_refuted": h2_actively_refuted,
    }

    flank_avail = any(loc.flank_post is not None for loc in loci_ref)
    env_key, table_post_all = calibrate_plausible_histories(label, breadth_l=breadth_l, tier_mix=tier_mix)
    obs_env: dict[str, Any] = {
        "baseline_mode": baseline_mode,
        "calibration_envelope": env_key,
        "breadth_l_active": breadth_l,
        "n_rare_or_lc_active": n_rare_lc if union_act else 0,
        "tier_mix": tier_mix,
        "active_epochs": list(active_epochs),
        "inactive_mid_epochs": list(mid_epochs_inactive),
        "w_early_fuse": w_fuse_e,
        "w_late_fuse": w_fuse_l,
        "early_cut_carriers": car_fuse_e,
        "late_cut_carriers": car_fuse_l,
        "w_excl_early": w_excl_e,
        "w_excl_late": w_excl_l,
        "mid_eff_carriers": None if mid_eff is None else round(float(mid_eff), 2),
        "flank_available": flank_avail,
        "out_of_envelope_high_snr": out_of_env,
    }

    # Continuous bounded History feature vector (27 features)
    if len(active_epochs) >= 2 and not mid_epochs_inactive:
        t_lo, t_hi = active_epochs[0], active_epochs[-1]
        min_step_jl_val = min(step_jl[t] for t in range(t_lo, t_hi))
    else:
        min_step_jl_val = 0.0

    hist_feats: dict[str, float] = {
        "call_h1": 1.0 if label == "H1" else 0.0,
        "call_h2": 1.0 if label == "H2" else 0.0,
        "call_h3": 1.0 if label == "H3" else 0.0,
        "call_h4": 1.0 if label == "H4" else 0.0,
        "call_h5": 1.0 if label == "H5" else 0.0,
        "call_h1a": 1.0 if (label == "H1" and subtype == "H1a") else 0.0,
        "breadth_norm": round(min(float(breadth_l), 12.0) / 12.0, 6),
        "is_rare_tier": 1.0 if tier_mix == "Rare" else 0.0,
        "log_min_act_dll": round(min(math.log1p(max(0.0, min_active_dll)) / math.log1p(100.0), 1.5), 6),
        "log_sum_act_dll": round(min(math.log1p(max(0.0, sum_pos_dll_active)) / math.log1p(400.0), 1.5), 6),
        "n_active_frac": round(len(active_epochs) / float(len(sums)), 6),
        "h1_score_clip": round(min(max(float(h1_score), 0.0), 1.5), 6),
        "ep_js": round(float(np.clip(ep_js, 0.0, 1.0)), 6),
        "ep_jl": round(float(np.clip(ep_jl, 0.0, 1.0)), 6),
        "ep_iso": round(float(np.clip(ep_iso, 0.0, 1.0)), 6),
        "min_step_jl": round(float(np.clip(min_step_jl_val, 0.0, 1.0)), 6),
        "fuse_score_clip": round(min(max(float(fuse_score), 0.0), 2.0), 6),
        "early_cut_z_clip": round(float(np.clip(be_r.z / 4.0, -1.0, 2.5)), 6) if (early_cut_powered and be_r is not None) else 0.0,
        "fuse_z_diff_clip": round(float(np.clip(z_fuse_diff / 4.0, -1.5, 2.5)), 6) if (early_cut_powered and late_cut_powered and z_fuse_diff is not None) else 0.0,
        "branch_score_clip": round(min(max(float(branch_score), 0.0), 2.0), 6),
        "late_excl_neg_z_clip": round(float(np.clip(-ex_l_r.z / 4.0, -1.5, 2.5)), 6) if (late_excl_powered and ex_l_r is not None) else 0.0,
        "early_excl_neg_z_clip": round(float(np.clip(-ex_e_r.z / 4.0, -1.5, 2.5)), 6) if (early_excl_powered and ex_e_r is not None) else 0.0,
        "excl_shift_neg_z_clip": round(float(np.clip(-z_excl_diff / 4.0, -1.5, 2.5)), 6) if (early_excl_powered and late_excl_powered and z_excl_diff is not None) else 0.0,
        "has_gap": 1.0 if len(mid_epochs_inactive) >= 1 else 0.0,
        "mid_pres_clip": round(float(np.clip(mid_pres or 0.0, 0.0, 1.5)), 6),
        "mid_eff_clip": round(min(math.log1p(max(0.0, mid_eff or 0.0)) / math.log1p(30.0), 1.5), 6),
        "flank_llr_clip": round(float(np.clip((flank_llr or 0.0) / 4.0, -2.0, 2.0)), 6),
    }

    missing: list[str] = []
    if len(active_epochs) == 0:
        missing.append("no epoch cleared module threshold")
    elif len(active_epochs) == 1 and label == "ABSTAIN":
        missing.append(f"single-epoch manifestation in H{active_epochs[0]}; pre-H{active_epochs[0]} origin and post-H{active_epochs[0]} fate unresolved")
    if breadth_l > 0 and breadth_l < 4:
        missing.append(f"active breadth L={breadth_l} is below Phase 1 L3 floor (L>=4)")
    if len(mid_epochs_inactive) >= 1 and (mid_eff is None or mid_eff < thresholds.theta_eff_mid):
        missing.append(f"sparse intermediate carrier power (min eff={0.0 if mid_eff is None else round(mid_eff, 1)} < {thresholds.theta_eff_mid})")
    if len(mid_epochs_inactive) >= 1 and flank_llr is None:
        missing.append("no informative cis-flank markers across intermediate valley")
    if len(active_epochs) >= 2 and not early_cut_powered:
        if be_r is not None and be_r.w >= thresholds.min_pair_w and be_r.min_block_carriers < thresholds.min_cut_carriers:
            missing.append(
                f"insufficient early carrier power for Fusion refutation "
                f"(min_block_carriers={car_fuse_e} < {thresholds.min_cut_carriers})"
            )
        else:
            missing.append(
                f"insufficient early joint power for Fusion refutation "
                f"(W_early={w_fuse_e} < {thresholds.min_pair_w}, carriers={car_fuse_e})"
            )
    if len(active_epochs) >= 2 and not late_excl_powered:
        missing.append(f"insufficient late carrier power for Branching refutation (W_excl={w_excl_l} < {thresholds.min_excl_w})")

    # 3. Per-history non-discarded support, contradiction, and observability (Axis 2: H1..H5)
    histories: dict[str, HistoryEvidence] = {}

    # H1 (Continuous descent)
    h1_sup = 0.0
    h1_con = 0.0
    h1_reas: list[str] = []
    if h1_score > 0.0:
        h1_sup = max(h1_sup, min(2.0, h1_score / 0.45))
        h1_reas.append(f"continuous {h1_subtype} chain (ep_js={ep_js:.2f}, ep_jl={ep_jl:.2f})")
    elif len(active_epochs) >= 3 and max(step_jl) >= thresholds.theta_step_j:
        h1_sup = max(h1_sup, 0.5)
        h1_reas.append(f"partial adjacent continuity (max step_jl={max(step_jl):.2f})")
    if flank_llr is not None and flank_llr >= thresholds.theta_flank_cont:
        h1_sup = max(h1_sup, min(2.0, flank_llr / thresholds.theta_flank_cont))
        h1_reas.append(f"cis-flank continuity LLR={flank_llr:.2f}")
    if fuse_score > 0.0:
        h1_con = max(h1_con, 1.0)
        h1_reas.append("early-to-late cross-block coupling jump argues against single continuous module")
    if branch_score > 0.0:
        h1_con = max(h1_con, 1.0)
        h1_reas.append("late branch mutual exclusivity argues against unbranched continuity")
    if len(mid_epochs_inactive) >= 1 and mid_pres is not None and mid_eff is not None and max_mid_dll is not None:
        if mid_pres >= thresholds.theta_mid_pres and mid_eff >= thresholds.theta_eff_mid and max_mid_dll <= thresholds.theta_decouple:
            h1_con = max(h1_con, 1.0)
            h1_reas.append("powered intermediate decoupling contradicts continuous transmission")
    if len(active_epochs) >= 2 and max_bridge_jl <= thresholds.theta_disjoint_j and ep_jl <= thresholds.theta_disjoint_j and h1_score == 0.0:
        h1_con = max(h1_con, 1.0)
        h1_reas.append("disjoint early and late locus sets without transitive bridge")
    h1_obs = "powered" if len(active_epochs) >= 4 else ("partial" if len(active_epochs) >= 2 else "insufficient")
    histories["H1"] = HistoryEvidence("H1", round(h1_sup, 3), round(h1_con, 3), h1_obs, tuple(h1_reas))

    # H2 (Branching)
    h2_sup = min(2.0, branch_score / 0.65) if branch_score > 0.0 else 0.0
    h2_con = 0.0
    h2_reas: list[str] = []
    if branch_score > 0.0:
        h2_reas.append(f"branching shift detected (score={branch_score:.2f})")
    if branch_diag.get("early_already_excl") or h2_static_early:
        h2_con = max(h2_con, 1.0)
        z_txt = "" if ex_e_r is None else f" (z_early={ex_e_r.z:.2f}, z_diff={0.0 if z_excl_diff is None else z_excl_diff:.2f})"
        h2_reas.append(f"pre-existing early exclusivity contradicts new late branching{z_txt}")
    elif h2_non_exclusive and ex_l_r is not None:
        h2_con = max(h2_con, 1.0)
        h2_reas.append(
            f"most-exclusive late tripartition shows non-exclusive co-occurrence (z_excl={ex_l_r.z:.2f}, W={ex_l_r.w:.0f})"
        )
    if fuse_score > 0.0:
        h2_con = max(h2_con, 0.8)
    h2_obs = (
        "powered" if (branch_score > 0.0 or late_excl_powered)
        else ("partial" if len(active_epochs) >= 2 else "insufficient")
    )
    histories["H2"] = HistoryEvidence("H2", round(h2_sup, 3), round(h2_con, 3), h2_obs, tuple(h2_reas))

    # H3 (Fusion)
    h3_sup = min(2.0, fuse_score / 0.65) if fuse_score > 0.0 else 0.0
    h3_con = 0.0
    h3_reas: list[str] = []
    if fuse_score > 0.0:
        z_df = fuse_diag.get("z_diff_r") or fuse_diag.get("z_em_fuse")
        h3_reas.append(f"early-to-late coupling jump detected (z_diff={z_df})")
    if h3_actively_refuted and be_r is not None:
        h3_con = max(h3_con, min(2.0, be_r.z / 2.0))
        h3_reas.append(
            f"weakest early bipartition already strongly coupled (z_early={be_r.z:.2f}, W={be_r.w:.0f}) contradicting fusion"
        )
    elif len(active_epochs) >= 4 and ep_js >= 0.60 and fuse_score == 0.0 and not mid_epochs_inactive:
        h3_con = max(h3_con, 0.6)
        h3_reas.append("stable intact composition from H0 through H4")
    h3_obs = (
        "powered" if (fuse_score > 0.0 or (early_cut_powered and late_cut_powered))
        else ("partial" if len(active_epochs) >= 2 else "insufficient")
    )
    histories["H3"] = HistoryEvidence("H3", round(h3_sup, 3), round(h3_con, 3), h3_obs, tuple(h3_reas))

    # H4 (Disintegration + Reassembly)
    h4_sup = 0.0
    h4_con = 0.0
    h4_reas: list[str] = []
    if len(mid_epochs_inactive) >= 1 and mid_pres is not None and mid_eff is not None and max_mid_dll is not None:
        if mid_pres >= thresholds.theta_mid_pres and mid_eff >= thresholds.theta_eff_mid and max_mid_dll <= thresholds.theta_decouple and spec_loci_gap:
            h4_sup = min(2.0, mid_pres / max(thresholds.theta_mid_pres, 1e-6))
            h4_reas.append(f"powered intermediate decoupling (pres={mid_pres:.2f}, eff={mid_eff:.1f}, max_mid_dll={max_mid_dll:.2f})")
        elif mid_eff < thresholds.theta_eff_mid:
            h4_reas.append(f"unpowered intermediate gap (eff={mid_eff:.1f} < {thresholds.theta_eff_mid}); cannot separate H4 from N2")
        if flank_llr is not None and flank_llr >= thresholds.theta_flank_cont:
            h4_con = max(h4_con, 1.0)
            h4_reas.append(f"preserved cis flanks (LLR={flank_llr:.2f}) contradict disassembly")
    elif len(active_epochs) >= 4 and not mid_epochs_inactive:
        h4_con = 1.0
        h4_reas.append("no intermediate decoupling valley observed")
    h4_obs = (
        "powered" if (len(mid_epochs_inactive) >= 1 and mid_eff is not None and mid_eff >= thresholds.theta_eff_mid)
        else ("powered" if len(active_epochs) >= 4 and not mid_epochs_inactive else "insufficient")
    )
    histories["H4"] = HistoryEvidence("H4", round(h4_sup, 3), round(h4_con, 3), h4_obs, tuple(h4_reas))

    # H5 (Independent emergence / convergence)
    h5_sup = 0.0
    h5_con = 0.0
    h5_reas: list[str] = []
    if len(active_epochs) >= 2 and max_bridge_jl <= thresholds.theta_disjoint_j and ep_jl <= thresholds.theta_disjoint_j:
        if ep_iso >= thresholds.theta_iso:
            h5_sup = min(2.0, ep_iso / thresholds.theta_iso)
            h5_reas.append(f"disjoint early/late loci with structural isomorphism Phi={ep_iso:.2f}")
    elif len(active_epochs) >= 2 and ep_jl > 0.30:
        h5_con = max(h5_con, 0.8)
        h5_reas.append(f"shared early/late loci (ep_jl={ep_jl:.2f}) weigh against disjoint convergence")
    if flank_llr is not None and flank_llr <= thresholds.theta_flank_orth:
        h5_sup = max(h5_sup, min(1.5, abs(flank_llr) / abs(thresholds.theta_flank_orth)))
        h5_reas.append(f"orthogonal cis flanks (LLR={flank_llr:.2f}; phase-limited on unphased 1240K)")
    h5_obs = "powered" if len(active_epochs) >= 2 else "insufficient"
    histories["H5"] = HistoryEvidence("H5", round(h5_sup, 3), round(h5_con, 3), h5_obs, tuple(h5_reas))

    # 4. Axis 2 Evolutionary History assessment (strictly separated from Axis 1 Existence)
    if ex_call == "NULL_ANCESTRY":
        hist_evaluable = False
        unres_reason: str | None = "explained_by_null_baseline"
        hist_call = "UNRESOLVED"
    elif ex_call == "UNRESOLVED":
        hist_evaluable = False
        unres_reason = "no_active_pattern"
        hist_call = "UNRESOLVED"
    elif len(active_epochs) == 1 and label == "ABSTAIN":
        hist_evaluable = False
        unres_reason = "single_epoch_manifestation"
        hist_call = "UNRESOLVED"
    else:
        hist_evaluable = True
        hist_call = label if label in ("H1", "H2", "H3", "H4", "H5") else "UNRESOLVED"
        if hist_call == "UNRESOLVED":
            unres_reason = "unpowered_gap" if subtype == "ABSTAIN_GAP" else "ambiguous_history"
        else:
            unres_reason = None

    if not hist_evaluable:
        cal_post: dict[str, float] = {}
        cal_src = "continuous_calibrator" if calibrator is not None else "phase1_table_fallback"
        plausible: tuple[str, ...] = ()
        principal_comp: str | None = None
        hist_state = "INSUFFICIENT_EVIDENCE"
        hist_conf: float | None = None
        if unres_reason == "single_epoch_manifestation":
            h_ep = active_epochs[0]
            hist_narr = (
                f"Evolutionary history unresolved: pattern manifests only in H{h_ep}; "
                f"origins before H{h_ep} and subsequent fate are unresolvable from a single period."
            )
        elif unres_reason == "explained_by_null_baseline":
            hist_narr = "Evolutionary history not applicable: raw multi-chromosome cohesion is explained by smooth PC ancestry."
        else:
            hist_narr = "Evolutionary history unresolved: no replicated multi-chromosome pattern detected."
    else:
        if calibrator is not None:
            cal_post = calibrator.predict_history(hist_feats)
            cal_src = "continuous_calibrator"
        else:
            sub_p = {c: float(table_post_all.get(c, 0.0)) for c in HISTORY_CALIBRATION_CLASSES}
            s_tot = max(sum(sub_p.values()), 1e-12)
            cal_post = {c: round(v / s_tot, 4) for c, v in sub_p.items()}
            cal_src = "phase1_table_fallback"

        valley_conflict = (
            h4_sup >= 1.0 and flank_llr is not None and flank_llr >= thresholds.theta_flank_cont
        )
        h2_h3_conflict = (branch_score > 0.0 and fuse_score > 0.0)
        borderline_h3_vs_h1 = (
            label == "H3"
            and h1_score >= 0.40
            and ep_js >= 0.50
            and (
                (fuse_diag.get("z_diff_r") is not None and float(fuse_diag["z_diff_r"]) < thresholds.theta_pair_jump + 0.8)
                or (fuse_diag.get("z_bet_early_r") is not None and float(fuse_diag["z_bet_early_r"]) > 0.6)
            )
        )
        borderline_h2_vs_h1 = (
            label == "H2"
            and h1_score >= 0.40
            and ep_js >= 0.50
            and branch_diag.get("z_excl_late_r") is not None
            and float(branch_diag["z_excl_late_r"]) > -(thresholds.theta_br_excl + 0.8)
        )
        ambig_conflict = (
            subtype == "ABSTAIN_AMBIGUOUS"
            and sum(1 for h in ("H1", "H2", "H3", "H4", "H5") if histories[h].support >= 0.5) >= 2
        )

        top_post = cal_post.get(hist_call, 0.0) if hist_call in cal_post else 0.0
        ranked_post = sorted(cal_post.items(), key=lambda kv: (-kv[1], kv[0]))
        plausible = tuple(r for r, p in ranked_post if p >= 0.10 or (r in histories and histories[r].support >= 0.85))
        competitors = [r for r, _ in ranked_post if r != hist_call and not (hist_call == "UNRESOLVED" and r == "N2_gap")]
        principal_comp = competitors[0] if competitors else None
        comp_post = cal_post.get(principal_comp, 0.0) if principal_comp is not None else 0.0
        posterior_outranks_call = bool(
            hist_call in ("H1", "H2", "H3", "H4", "H5")
            and principal_comp is not None
            and comp_post > top_post + 1e-6
        )
        posterior_conflict = bool(
            posterior_outranks_call and (comp_post >= 0.50 or (comp_post - top_post) >= 0.15)
        )
        direct_obs_conflict = bool(
            valley_conflict or h2_h3_conflict or borderline_h3_vs_h1 or borderline_h2_vs_h1 or ambig_conflict
        )

        if direct_obs_conflict or posterior_conflict:
            hist_state = "CONFLICTING_EVIDENCE"
        elif hist_call == "UNRESOLVED":
            hist_state = "INSUFFICIENT_EVIDENCE"
        elif top_post >= 0.85 and breadth_l >= 4 and ex_state == "STRONG_EVIDENCE" and not posterior_outranks_call:
            hist_state = "STRONG_EVIDENCE"
        else:
            hist_state = "WEAK_EVIDENCE"
        hist_conf = round(float(top_post), 4) if hist_call in ("H1", "H2", "H3", "H4", "H5") else None

        ep_names = [f"H{t}" for t in active_epochs]
        if hist_state == "INSUFFICIENT_EVIDENCE":
            miss_txt = "; ".join(missing[:2]) if missing else "discriminating transitions are unpowered"
            hist_narr = f"History unresolved ({subtype}); competing trajectories remain open ({miss_txt})."
        elif hist_state == "CONFLICTING_EVIDENCE":
            if posterior_conflict and not direct_obs_conflict:
                hist_narr = (
                    f"Conflicting history signals: rule-tree proposal {hist_call} ({subtype}, calibrated P={top_post:.2f}) "
                    f"is outweighed by calibrated posterior leader {principal_comp} (P={comp_post:.2f})."
                )
            else:
                act_h = [h for h in ("H1", "H2", "H3", "H4", "H5") if histories[h].support >= 0.5]
                hist_narr = (
                    f"Conflicting observables for {hist_call} ({subtype}), actively supporting "
                    f"{' vs. '.join(act_h) if act_h else f'{hist_call} vs. {principal_comp}'} "
                    f"(P({hist_call})={top_post:.2f}, principal competitor {principal_comp} at P={comp_post:.2f})."
                )
        elif hist_state == "STRONG_EVIDENCE":
            hist_narr = (
                f"Strong evidence for {hist_call} ({subtype}) across {', '.join(ep_names)} "
                f"(calibrated P({hist_call})={top_post:.2f}; principal competitor {principal_comp} "
                f"at P={comp_post:.2f})."
            )
        elif posterior_outranks_call:
            hist_narr = (
                f"Unresolved weak history: rule-tree proposal {hist_call} ({subtype}, calibrated P={top_post:.2f}) "
                f"trails calibrated competitor {principal_comp} (P={comp_post:.2f})"
                + (f" ({missing[0]})." if missing else ".")
            )
        else:
            hist_narr = (
                f"Weak evidence leaning toward {hist_call} ({subtype}) (calibrated P({hist_call})={top_post:.2f}; "
                f"principal competitor {principal_comp} at P={comp_post:.2f})"
                + (f" ({missing[0]})." if missing else ".")
            )

    history_ev = EvolutionHistoryEvidence(
        call=hist_call,
        subtype=subtype,
        epistemic_state=hist_state,
        evaluable=hist_evaluable,
        unresolved_reason=unres_reason,
        confidence=hist_conf,
        calibrated_posteriors=cal_post,
        plausible_histories=plausible,
        principal_competitor=principal_comp,
        histories=histories,
        competitor_refutation=comp_refute,
        missing_discriminators=tuple(missing),
        calibration_source=cal_src,
        out_of_envelope_high_snr=out_of_env,
        narrative=hist_narr,
    )

    return EvolutionEvidence(
        existence=existence_ev,
        history=history_ev,
        observation_envelope=obs_env,
        existence_features=exist_feats,
        history_features=hist_feats,
        narrative=f"Existence: {ex_narr} History: {hist_narr}",
    )


def apply_phase1_empirical_gate(
    call: EvolutionCall,
    *,
    min_breadth: int = 4,
) -> tuple[str, str, EvolutionEvidence | None]:
    """Apply Phase 1 abstain-only empirical gates while keeping Existence and History consistent.

    On unphased 1240K data, orthogonal-flank `H5b` calls are gated to `ABSTAIN_PHASE_LIMITED_H5B`:
    Axis 1 (`existence`) stays intact while Axis 2 (`history`) is updated cleanly to
    `INSUFFICIENT_EVIDENCE` (`phase_limited_h5b`) without discarding the underlying `H5` evidence record.
    """
    lab, sub = call.label, call.subtype
    ev = call.evidence
    if sub == "H5b":
        lab, sub = "ABSTAIN", "ABSTAIN_PHASE_LIMITED_H5B"
        if ev is not None:
            h_old = ev.history
            h_new = EvolutionHistoryEvidence(
                call="UNRESOLVED",
                subtype=sub,
                epistemic_state="INSUFFICIENT_EVIDENCE",
                evaluable=False,
                unresolved_reason="phase_limited_h5b",
                confidence=None,
                calibrated_posteriors={},
                plausible_histories=(),
                principal_competitor=h_old.principal_competitor,
                histories=h_old.histories,
                competitor_refutation=h_old.competitor_refutation,
                missing_discriminators=tuple(list(h_old.missing_discriminators) + ["phased diploid cis-flanks required for H5b"]),
                calibration_source=h_old.calibration_source,
                out_of_envelope_high_snr=h_old.out_of_envelope_high_snr,
                narrative="Evolutionary history gated as phase-limited (H5b requires phased diploid cis-flanks on 1240K data).",
            )
            ev = EvolutionEvidence(
                existence=ev.existence,
                history=h_new,
                observation_envelope=ev.observation_envelope,
                existence_features=ev.existence_features,
                history_features=ev.history_features,
                narrative=f"Existence: {ev.existence.narrative} History: {h_new.narrative}",
            )
        return lab, sub, ev

    if lab in ("H1", "H2", "H3", "H4", "H5") and ev is not None and ev.existence.max_active_breadth < min_breadth:
        sub = f"{sub}_LOW_BREADTH"
    return lab, sub, ev


def _make_call(
    label: str,
    subtype: str,
    scores: dict[str, float],
    epoch_k: tuple[int, ...],
    dll_raw: tuple[float, ...],
    dll_adj: tuple[float, ...],
    step_js: list[float],
    step_jl: list[float],
    ep_js: float,
    ep_jl: float,
    ep_iso: float,
    perm_p: float | None,
    flank_llr: float | None,
    mid_pres: float | None,
    mid_eff: float | None,
    diagnostics: dict[str, Any],
    *,
    evidence: EvolutionEvidence | None = None,
) -> EvolutionCall:
    return EvolutionCall(
        label=label,
        subtype=subtype,
        scores={k: round(float(v), 4) for k, v in scores.items()},
        epoch_k=epoch_k,
        epoch_dll_raw=dll_raw,
        epoch_dll_adj=dll_adj,
        step_j_state=tuple(round(float(x), 4) for x in step_js),
        step_j_locus=tuple(round(float(x), 4) for x in step_jl),
        endpoint_j_state=round(float(ep_js), 4),
        endpoint_j_locus=round(float(ep_jl), 4),
        endpoint_iso=round(float(ep_iso), 4),
        perm_p_chain=None if perm_p is None else round(float(perm_p), 4),
        flank_llr=None if flank_llr is None else round(float(flank_llr), 4),
        mid_presence_ratio=None if mid_pres is None else round(float(mid_pres), 4),
        mid_eff_carriers=None if mid_eff is None else round(float(mid_eff), 2),
        diagnostics=diagnostics,
        evidence=evidence,
    )
