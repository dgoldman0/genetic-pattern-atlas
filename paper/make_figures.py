"""Plot the two comparisons in paper.tex directly from the archived results."""

import hashlib
import json
from pathlib import Path
import sys

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT))
from pattern_atlas.components import pattern_node_id
from pattern_atlas.models.modularity import bridge_control_groups, turnover_groups

DIGESTS = {
    "evolution": "f48dacb62dd0b590fa75457d12e8ea2466c52f02d48ca96eaa52bee23d267263",
    "internal_patterns": "01e898285059bc7cb0d9ba1952a99a35aed59e75a7046110843fab0084dc94dd",
    "identity_horizon": "da27db9d94a9e8c9f7a21ef58cbfad6541d05b1a41b3186081a87bac513946d8",
}
INK, TEAL, RUST = "#182935", "#006a68", "#9e4228"
SLATE, PALE = "#657887", "#e5e9eb"
mpl.rcParams.update({"pdf.fonttype": 42, "font.family": "DejaVu Sans",
                     "font.size": 8.3, "text.color": INK, "axes.edgecolor": SLATE,
                     "xtick.color": INK, "ytick.color": INK, "axes.linewidth": .55})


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


def prediction():
    cases = load("internal_patterns")["cases"]
    groups = load("evolution")["module_e3_track_b_ancestry_inclusive"]
    full, = (row for row in groups["Global_PoolM"]["called_constellations"]
             if pattern_node_id(row["chroms"], row["pattern_ids"]) == cases["inside"]["pattern"])
    assert full["chroms"] == cases["inside"]["chromosomes"] == cases["outside"]["chromosomes"]
    members = cases["inside"]["predictor"] + cases["inside"]["targets"]
    assert members == cases["outside"]["predictor"] == [5, 6, 7, 12]
    active = [{full["chroms"][i] for i in indices} for indices in full["active_by_epoch"]]
    assert all(set(cases["outside"]["targets"]) <= a for a in active)
    fig = plt.figure(figsize=(6.85, 2.12))
    groups_ax = fig.add_axes([.178, .225, .134, .57])
    groups_ax.set(xlim=(-.5, 3.5), ylim=(4.5, -.5))
    groups_ax.axis("off")
    periods = ["Before −3000", "−3000 to −1001", "−1000 to −1", "0 to 999", "1000 onward"]
    fig.text(.005, .91, "Mean date", weight="bold")
    fig.text(.245, .91, "Membership", weight="bold", ha="center")
    for col, member in enumerate(members):
        groups_ax.text(col, -.89, str(member), ha="center", va="center", fontsize=8)
    for i, year in enumerate(periods):
        groups_ax.text(-5.62, i, year, ha="left", va="center")
        for col, member in enumerate(members):
            groups_ax.scatter(col, i, s=48, marker="s", linewidths=.85,
                              facecolors=INK if member in active[i] else "white", edgecolors=INK)
    for k, (name, title, color) in enumerate([
            ("inside", "5 and 6 predict 7 and 12", TEAL),
            ("outside", "Four predict the other 12", RUST)]):
        left = .365 + .33 * k
        ax = fig.add_axes([left, .225, .29, .57])
        ax.set(xlim=(-2.75, 6.35), ylim=(4.5, -.5), xticks=[-2, 0, 2, 4, 6], yticks=[])
        ax.spines[["left", "top", "right"]].set_visible(False)
        ax.tick_params(length=2.5, width=.6, pad=2)
        ax.axvline(0, color=SLATE, lw=.65, zorder=-1)
        ax.set_title(title, color=color, pad=14, fontsize=8.8, fontweight="bold")
        for i, row in enumerate(cases[name]["results"]["adjusted"]["periods"]):
            base, _, model = row["losses"]
            gain = 100 * (1 - model / base)
            assert abs(gain - row["gains"]["varying"]) < 1e-10
            control = row["controls"]["varying"]
            assert control["eligible"] == 99
            low, _, high = control["limits"]
            ax.axhline(i, lw=.45, color=PALE, zorder=-2)
            ax.plot([low, high], [i, i], color="#9babb6", lw=3.6, solid_capstyle="butt")
            ax.scatter(gain, i, marker=["o", "D"][k], s=38, c=color, zorder=3,
                       linewidths=.65, edgecolors="white")
    fig.text(.678, .018, "Reduction in squared prediction error (%)", ha="center")
    save(fig, "prediction")


def continuity():
    cases = load("identity_horizon")["module_i2_simulation"]["cases"]
    fig = plt.figure(figsize=(6.85, 1.83))
    for i, (name, schedule, title, color) in enumerate([
            ("turn_k2", turnover_groups(12, 6, 2), "Two members change at each step", TEAL),
            ("bridge_3", bridge_control_groups(12, 6, 3), "An independent group shares three", RUST)]):
        left = .073 + .495 * i
        ax = fig.add_axes([left, .222, .397, .557])
        ax.set(xlim=(-.5, 11.5), ylim=(4.5, -.5))
        ax.axis("off")
        ax.set_title(title, fontsize=9.0, weight="bold", pad=14, color=color)
        ax.text(-1.16, -.92, "Period", ha="center", fontsize=7.3)
        for j, letter in enumerate("ABCDEFGHIJKL"):
            ax.text(j, -.92, letter, ha="center", fontsize=7.6)
        for t, (group,) in enumerate(schedule):
            ax.text(-1.16, t, str(t+1), ha="center", va="center")
            for j in range(12):
                ax.scatter(j, t, marker="s", s=71, linewidths=0,
                           c=(color if j in group else PALE))
        if name == "bridge_3":
            ax.axhline(1.5, color=INK, linewidth=.85, linestyle=(0, (3, 1.8)))
        result = cases[name]["regimes"]["carriers"]["by_tau"]["0.50"]
        n, total = result["full_chain"].split("/")
        fig.text(left + .1985, .055, f"All five periods linked in {n} of {total} trials",
                 ha="center", fontsize=8.4)
    save(fig, "continuity")


if __name__ == "__main__":
    prediction()
    continuity()

