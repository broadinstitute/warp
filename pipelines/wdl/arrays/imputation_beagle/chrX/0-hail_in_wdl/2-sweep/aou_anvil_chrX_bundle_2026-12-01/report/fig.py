import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, pandas as pd
t = pd.read_csv("/mnt/user-data/attachments/389ae0a2-1cd0-5f86-8e14-dc9eb3c633e6/e61d57cd-filter_sweep_3.tsv", sep="\t")
t = t[t.sex == "all"]
sets = [("(no filters)", "Unfiltered"), ("pre_handoff_run", "Original filters"),
        ("post_report_run_xyref_as_homref", "Interim filters\n(previous report)"), ("candidate", "Final filters")]
BLUE, ORANGE, INK, MUTED = "#257de0", "#f47230", "#191919", "#666666"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9})
fig, axes = plt.subplots(1, 2, figsize=(9.6, 3.5), sharey=True)
for ax, stratum in zip(axes, ["nonPAR", "PAR1"]):
    d = t[t.stratum == stratum].set_index("config")
    for i, (key, label) in enumerate(sets):
        y = len(sets) - 1 - i
        for off, col, colour in ((0.19, "RECALL", BLUE), (-0.19, "PREC", ORANGE)):
            v = d.loc[key, col]
            ax.barh(y + off, v, height=0.32, color=colour, edgecolor="white", linewidth=1.5)
            ax.text(v + 0.012, y + off, "%.3f" % (v + 1e-9), va="center", ha="left", color=INK, fontsize=8.5)
    ax.set_yticks(range(len(sets))); ax.set_yticklabels([s[1] for s in sets][::-1], color=INK)
    ax.set_xlim(0, 1.12); ax.set_xticks([0, .25, .5, .75, 1.0])
    ax.set_title(stratum, loc="left", fontsize=10.5, fontweight="bold", color=INK)
    ax.grid(axis="x", color="#e5e5e5", linewidth=0.8); ax.set_axisbelow(True)
    for s in ("top", "right", "left"): ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_color("#cccccc"); ax.tick_params(length=0, colors=MUTED)
    for lab in ax.get_yticklabels(): lab.set_color(INK)
handles = [plt.Rectangle((0, 0), 1, 1, color=BLUE), plt.Rectangle((0, 0), 1, 1, color=ORANGE)]
fig.legend(handles, ["SNP recall", "SNP precision"], loc="lower center", ncol=2, frameon=False, bbox_to_anchor=(0.5, -0.02))
fig.tight_layout(rect=(0, 0.06, 1, 1))
fig.savefig("fig_filter_sets.png", dpi=200, facecolor="white")
