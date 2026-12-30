"""Generate the three figures in paper.tex directly from SHA-256-verified archived results."""

import hashlib
import json
from pathlib import Path
import sys

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT))
from pattern_atlas.components import pattern_node_id
from pattern_atlas.models.modularity import bridge_control_groups, turnover_groups

DIGESTS = {
    "evolution": "f48dacb62dd0b590fa75457d12e8ea2466c52f02d48ca96eaa52bee23d267263",
    "modularity_fate": "34215e37f6ab94adb2db577d7ac34b397a5d29658ba500c9859cf095702ab3cd",
    "retrodiction": "963ab1a217b8df4d5d9f747810be6987e67443a4afebf2fbb562034252d18d1c",
    "internal_patterns": "01e898285059bc7cb0d9ba1952a99a35aed59e75a7046110843fab0084dc94dd",
    "identity_horizon": "da27db9d94a9e8c9f7a21ef58cbfad6541d05b1a41b3186081a87bac513946d8",
}

INK = "#182935"
TEAL = "#006a68"
RUST = "#9e4228"
SLATE = "#657887"
MUTED = "#9babb6"
PALE = "#e5e9eb"

mpl.rcParams.update({
    "pdf.fonttype": 42,
    "font.family": "DejaVu Sans",
    "font.size": 8.1,
    "text.color": INK,
    "axes.edgecolor": SLATE,
    "xtick.color": INK,
    "ytick.color": INK,
    "axes.linewidth": 0.55,
})


def load(name):
    data = (ROOT / "audits" / (name + ".json")).read_bytes()
    if hashlib.sha256(data).hexdigest() != DIGESTS[name]:
        raise ValueError(f"Unexpected evidence file for {name}")
    return json.loads(data)


def save(fig, name):
    path = HERE / "figures" / (name + ".pdf")
    path.parent.mkdir(exist_ok=True)
    fig.savefig(path, metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


def two_rhythms():
    """Panel A: local cis memory vs. map proximity. Panel B: cis vs. trans prospective coupling."""
    mf = load("modularity_fate")
    rt = load("retrodiction")

    fig = plt.figure(figsize=(6.85, 2.55))

    # Panel A: Local cis memory beats genetic-map proximity (forward & backward)
    ax1 = fig.add_axes([0.198, 0.21, 0.248, 0.61])
    rows_a = [
        ("Forward discordant\n(worldwide)",
         100 * mf["module_m1_cis"]["Global"]["m1b_fragment_alignment"]["early_differs_from_physical"]["learned_rate_held"],
         100 * mf["module_m1_cis"]["Global"]["m1b_fragment_alignment"]["early_differs_from_physical"]["phys_rate_held"]),
        ("Forward discordant\n(West Eurasia)",
         100 * mf["module_m1_cis"]["WestEurasia"]["m1b_fragment_alignment"]["early_differs_from_physical"]["learned_rate_held"],
         100 * mf["module_m1_cis"]["WestEurasia"]["m1b_fragment_alignment"]["early_differs_from_physical"]["phys_rate_held"]),
        ("Backward 1,000-yr gap\n(worldwide)",
         100 * rt["module_r1_cis"]["Global"]["pc10"]["r1b_core_age_retrodiction"]["late_ld_rate"],
         100 * rt["module_r1_cis"]["Global"]["pc10"]["r1b_core_age_retrodiction"]["short_gap_rate"]),
        ("Backward 1,000-yr gap\n(West Eurasia)",
         100 * rt["module_r1_cis"]["WestEurasia"]["pc10"]["r1b_core_age_retrodiction"]["late_ld_rate"],
         100 * rt["module_r1_cis"]["WestEurasia"]["pc10"]["r1b_core_age_retrodiction"]["short_gap_rate"]),
    ]

    y = np.arange(len(rows_a))
    for i, (_, assoc_val, map_val) in enumerate(rows_a):
        ax1.plot([map_val, assoc_val], [i, i], color=MUTED, lw=1.6, zorder=1)
        ax1.scatter(map_val, i, s=34, marker="o", facecolors="white",
                    edgecolors=SLATE, linewidths=1.1, zorder=3,
                    label="Genetic map" if i == 0 else None)
        ax1.scatter(assoc_val, i, s=40, marker="o", facecolors=TEAL,
                    edgecolors="white", linewidths=0.55, zorder=4,
                    label="Haplotype association" if i == 0 else None)
        ax1.text(map_val - 2.6, i, f"{map_val:.0f}%", ha="right", va="center",
                 fontsize=7.2, color=SLATE)
        ax1.text(assoc_val + 2.6, i, f"{assoc_val:.0f}%", ha="left", va="center",
                 fontsize=7.3, color=TEAL, fontweight="bold")

    ax1.set_yticks(y)
    ax1.set_yticklabels([r[0] for r in rows_a], fontsize=7.4)
    ax1.set_ylim(len(rows_a) - 0.45, -0.55)
    ax1.set_xlim(4, 76)
    ax1.set_xticks([10, 30, 50, 70])
    ax1.set_xticklabels(["10%", "30%", "50%", "70%"])
    ax1.grid(axis="x", color=PALE, lw=0.55, zorder=0)
    ax1.spines[["top", "right", "left"]].set_visible(False)
    ax1.tick_params(axis="y", length=0, pad=4)
    ax1.tick_params(axis="x", length=2.5, width=0.55, pad=2)
    ax1.set_xlabel("Correctly identified blocks", fontsize=7.8, labelpad=4)
    ax1.set_title("A. Local memory vs. map proximity (cis)", loc="left",
                  x=-0.76, pad=18, fontsize=8.3, fontweight="bold", color=INK)
    ax1.legend(loc="upper center", bbox_to_anchor=(0.45, 1.15), ncol=2,
               frameon=False, fontsize=7.0, handletextpad=0.25, columnspacing=0.8)

    # Panel B: Prospective coupling continuity across cis vs. trans scales and controls
    ax2 = fig.add_axes([0.715, 0.21, 0.265, 0.61])
    rows_b = [
        ("Within chromosomes\nlinked pairs (adj.)",
         mf["module_m1_cis"]["Global"]["m1a_lc_edges"]["predict_late_zeta_held"]["partial_spearman"],
         mf["module_m1_cis"]["WestEurasia"]["m1a_lc_edges"]["predict_late_zeta_held"]["partial_spearman"]),
        ("Within chromosomes\n4-window blocks (adj.)",
         mf["module_m1_cis"]["Global"]["m1a_cis4_blocks"]["zeta_early_to_late_zeta_held"]["partial_spearman"],
         mf["module_m1_cis"]["WestEurasia"]["m1a_cis4_blocks"]["zeta_early_to_late_zeta_held"]["partial_spearman"]),
        ("Across chromosomes\nfixed geography",
         mf["module_m2_trans"]["Global"]["m2a_unique_pairs"]["tier2_fixed_geo"]["predict_late_zeta_held"]["partial_spearman"],
         mf["module_m2_trans"]["WestEurasia"]["m2a_unique_pairs"]["tier2_fixed_geo"]["predict_late_zeta_held"]["partial_spearman"]),
        ("Across chromosomes\nancestry adjusted",
         mf["module_m2_trans"]["Global"]["m2a_unique_pairs"]["tier3_pc10"]["predict_late_zeta_held"]["partial_spearman"],
         mf["module_m2_trans"]["WestEurasia"]["m2a_unique_pairs"]["tier3_pc10"]["predict_late_zeta_held"]["partial_spearman"]),
    ]

    yb = np.arange(len(rows_b))
    h = 0.28
    ax2.axvline(0.0, color=SLATE, lw=0.7, zorder=1)
    ax2.axhline(1.5, color=MUTED, lw=0.6, linestyle=(0, (2.5, 2.0)), zorder=1)
    for i, (_, gl_val, we_val) in enumerate(rows_b):
        ax2.barh(i - h / 2, gl_val, height=h, color=TEAL, edgecolor="none",
                 zorder=3, label="Worldwide" if i == 0 else None)
        ax2.barh(i + h / 2, we_val, height=h, color=RUST, edgecolor="none",
                 zorder=3, label="West Eurasia" if i == 0 else None)
        for val, offset, col in [(gl_val, -h / 2, TEAL), (we_val, h / 2, RUST)]:
            dx = 0.025 if val >= 0 else -0.025
            ha = "left" if val >= 0 else "right"
            ax2.text(val + dx, i + offset, f"{val:+.2f}", ha=ha, va="center",
                     fontsize=6.9, color=col)

    ax2.set_yticks(yb)
    ax2.set_yticklabels([r[0] for r in rows_b], fontsize=7.4)
    ax2.set_ylim(len(rows_b) - 0.45, -0.55)
    ax2.set_xlim(-0.36, 0.85)
    ax2.set_xticks([-0.2, 0.0, 0.2, 0.4, 0.6])
    ax2.grid(axis="x", color=PALE, lw=0.55, zorder=0)
    ax2.spines[["top", "right", "left"]].set_visible(False)
    ax2.tick_params(axis="y", length=0, pad=5)
    ax2.tick_params(axis="x", length=2.5, width=0.55, pad=2)
    ax2.set_xlabel(r"Early-to-late partial Spearman $\rho$", fontsize=7.8, labelpad=4)
    ax2.set_title("B. Prospective coupling across scales", loc="left",
                  x=-0.68, pad=18, fontsize=8.3, fontweight="bold", color=INK)
    ax2.legend(loc="upper center", bbox_to_anchor=(0.48, 1.15), ncol=2,
               frameon=False, fontsize=7.1, handlelength=1.1, columnspacing=1.0)

    save(fig, "two_rhythms")


def prediction():
    """Four-chromosome sub-module embedded within a sixteen-chromosome constellation."""
    cases = load("internal_patterns")["cases"]
    groups = load("evolution")["module_e3_track_b_ancestry_inclusive"]
    full, = (row for row in groups["Global_PoolM"]["called_constellations"]
             if pattern_node_id(row["chroms"], row["pattern_ids"]) == cases["inside"]["pattern"])
    assert full["chroms"] == cases["inside"]["chromosomes"] == cases["outside"]["chromosomes"]
    members = cases["inside"]["predictor"] + cases["inside"]["targets"]
    assert members == cases["outside"]["predictor"] == [5, 6, 7, 12]
    active = [{full["chroms"][i] for i in indices} for indices in full["active_by_epoch"]]
    assert all(set(cases["outside"]["targets"]) <= a for a in active)

    fig = plt.figure(figsize=(6.85, 2.15))
    groups_ax = fig.add_axes([0.180, 0.225, 0.132, 0.57])
    groups_ax.set(xlim=(-0.5, 3.5), ylim=(4.5, -0.5))
    groups_ax.axis("off")

    periods = ["Before −3000", "−3000 to −1001", "−1000 to −1", "0 to 999", "1000 onward"]
    fig.text(0.006, 0.91, "Mean date", weight="bold")
    fig.text(0.246, 0.91, "In 16-chr group", weight="bold", ha="center")
    for col, member in enumerate(members):
        groups_ax.text(col, -0.89, str(member), ha="center", va="center", fontsize=8.0)
    for i, year in enumerate(periods):
        groups_ax.text(-5.68, i, year, ha="left", va="center")
        for col, member in enumerate(members):
            groups_ax.scatter(col, i, s=48, marker="s", linewidths=0.85,
                              facecolors=INK if member in active[i] else "white",
                              edgecolors=INK)

    for k, (name, title, color) in enumerate([
            ("inside", "Chromosomes 5 & 6 predict 7 & 12", TEAL),
            ("outside", "All four predict the other 12", RUST)]):
        left = 0.365 + 0.33 * k
        ax = fig.add_axes([left, 0.225, 0.29, 0.57])
        ax.set(xlim=(-2.75, 6.35), ylim=(4.5, -0.5), xticks=[-2, 0, 2, 4, 6], yticks=[])
        ax.spines[["left", "top", "right"]].set_visible(False)
        ax.tick_params(length=2.5, width=0.6, pad=2)
        ax.axvline(0, color=SLATE, lw=0.65, zorder=-1)
        ax.set_title(title, color=color, pad=14, fontsize=8.5, fontweight="bold")
        for i, row in enumerate(cases[name]["results"]["adjusted"]["periods"]):
            base, _, model = row["losses"]
            gain = 100 * (1 - model / base)
            assert abs(gain - row["gains"]["varying"]) < 1e-10
            control = row["controls"]["varying"]
            assert control["eligible"] == 99
            low, _, high = control["limits"]
            ax.axhline(i, lw=0.45, color=PALE, zorder=-2)
            ax.plot([low, high], [i, i], color=MUTED, lw=3.6, solid_capstyle="butt")
            ax.scatter(gain, i, marker=["o", "D"][k], s=38, c=color, zorder=3,
                       linewidths=0.65, edgecolors="white")

    fig.text(0.678, 0.018, "Adjusted reduction in squared prediction error (%)", ha="center")
    save(fig, "prediction")


def continuity():
    """Simulated gradual turnover versus independent half-overlap false bridge."""
    cases = load("identity_horizon")["module_i2_simulation"]["cases"]
    fig = plt.figure(figsize=(6.85, 1.98))

    for i, (name, schedule, title, color) in enumerate([
            ("turn_k2", turnover_groups(12, 6, 2), "Gradual replacement (2 of 6 per step)", TEAL),
            ("bridge_3", bridge_control_groups(12, 6, 3), "Independent group sharing 3 of 6", RUST)]):
        left = 0.073 + 0.495 * i
        ax = fig.add_axes([left, 0.24, 0.397, 0.52])
        ax.set(xlim=(-0.5, 11.5), ylim=(4.5, -0.5))
        ax.axis("off")
        ax.set_title(title, fontsize=8.7, weight="bold", pad=14, color=color)
        ax.text(-1.16, -0.92, "Period", ha="center", fontsize=7.3)
        for j, letter in enumerate("ABCDEFGHIJKL"):
            ax.text(j, -0.92, letter, ha="center", fontsize=7.6)
        for t, (group,) in enumerate(schedule):
            ax.text(-1.16, t, str(t + 1), ha="center", va="center")
            for j in range(12):
                ax.scatter(j, t, marker="s", s=68, linewidths=0,
                           c=(color if j in group else PALE))
        if name == "turn_k2":
            # Highlight period 4 over inactive A-F so active teal G-L stay completely unobstructed
            ax.plot([-0.48, 11.48], [2.5, 2.5], color=SLATE, lw=0.6, linestyle=":")
            ax.plot([-0.48, 11.48], [3.5, 3.5], color=SLATE, lw=0.6, linestyle=":")
            ax.text(2.5, 3.0, "0/6 orig. (r = 0.008)", ha="center", va="center",
                    fontsize=6.7, color=INK,
                    bbox=dict(boxstyle="round,pad=0.14", fc="white", ec=MUTED, lw=0.45, alpha=0.95))
        if name == "bridge_3":
            ax.axhline(1.5, color=INK, linewidth=0.85, linestyle=(0, (3, 1.8)))
        result = cases[name]["regimes"]["carriers"]["by_tau"]["0.50"]
        n, total = result["full_chain"].split("/")
        fig.text(left + 0.1985, 0.065, f"Half-overlap rule chains all 5 periods: {n} of {total} trials",
                 ha="center", fontsize=8.0)

    save(fig, "continuity")


if __name__ == "__main__":
    two_rhythms()
    prediction()
    continuity()
