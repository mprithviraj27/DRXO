"""Win/tie/loss of DRXO against each algorithm on CEC 2014 (former Table 9, totals over 30 functions)."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

plt.rcParams.update({"font.family": ["Times New Roman", "Liberation Serif", "DejaVu Serif"], "mathtext.fontset": "stix", "font.size": 8.5})
W = {  # (better, tie, worse) at D = 10, 30, 50
    "DRX-off": [(9, 13, 8), (19, 6, 5), (21, 4, 5)],
    "SR-skel": [(10, 18, 2), (18, 9, 3), (20, 9, 1)],
    "L-SHADE": [(8, 11, 11), (15, 8, 7), (19, 4, 7)],
    "jSO":     [(9, 11, 10), (14, 11, 5), (17, 9, 4)],
    "RDE":     [(7, 11, 12), (10, 9, 11), (13, 5, 12)],
    "L-SRTDE": [(5, 20, 5), (8, 15, 7), (12, 8, 10)]}
C = ("#1f4e79", "#d9d9d9", "#c55a11")
names = list(W)
fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.9), sharey=True)
for j, (ax, D) in enumerate(zip(axs, (10, 30, 50))):
    for i, n in enumerate(names):
        b, t, w = W[n][j]; y = len(names) - 1 - i; left = 0
        for v, c, tc in zip((b, t, w), C, ("white", "#333333", "white")):
            ax.barh(y, v, left=left, color=c, height=0.68, edgecolor="white", lw=0.6)
            if v >= 1:
                ax.text(left + v / 2, y, str(v), ha="center", va="center", fontsize=7.6, color=tc)
            left += v
    ax.set_xlim(0, 30); ax.set_xticks([0, 10, 20, 30]); ax.axvline(15, color="#555555", lw=0.6, ls=":", zorder=0)
    ax.set_title(f"D = {D}", fontsize=9.5); ax.set_xlabel("Number of functions")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
axs[0].set_yticks(range(len(names))); axs[0].set_yticklabels(["DRXO vs " + n for n in names[::-1]])
fig.legend(handles=[Patch(color=C[0], label="DRXO significantly better"), Patch(color=C[1], label="Tie"),
                    Patch(color=C[2], label="DRXO significantly worse")],
           loc="lower center", ncol=3, frameon=False, fontsize=8, bbox_to_anchor=(0.55, -0.01))
fig.tight_layout(rect=(0, 0.07, 1, 1))
fig.savefig("Figure4_win_tie_loss.tif", dpi=600, pil_kwargs={"compression": "tiff_lzw"})
fig.savefig("Figure4_win_tie_loss.pdf"); fig.savefig("Figure4_win_tie_loss.png", dpi=150)
