"""Contribution of the DRX mechanisms: ablation (former Table 15), factorial additions to SR-skel (Table 16, upper part)
and replacement diagnostics, age-based consumption vs cyclic pointer (CEC 2017, D = 30; Supplementary Table S9)."""
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Patch

plt.rcParams.update({"font.family": ["Times New Roman", "Liberation Serif", "DejaVu Serif"], "mathtext.fontset": "stix", "font.size": 8.2})
fig = plt.figure(figsize=(7.2, 7.9))
gs = fig.add_gridspec(2, 2, height_ratios=(1.0, 1.15), hspace=0.62, left=0.3, right=0.97, top=0.975, bottom=0.42)
gs2 = fig.add_gridspec(1, 2, wspace=0.32, left=0.09, right=0.97, top=0.3, bottom=0.06)

# (a) ablation ----------------------------------------------------------------------------------------------
ax = fig.add_subplot(gs[0, :])
A = [("Thermal state and Arrhenius mobility", [(11, 1), (2, 1), (14, 0), (24, 0)]),
     ("Grain consumption", [(2, 6), (1, 3), (15, 0), (17, 3)]),
     ("Stored-energy driving force", [(2, 2), (2, 0), (10, 0), (16, 0)]),
     ("Strain-triggered nucleation", [(0, 0), (0, 0), (1, 0), (3, 2)]),
     ("Zener–Hollomon coupling", [(1, 1), (0, 0), (3, 0), (3, 4)]),
     ("All DRX mechanisms (DRX-off)", [(11, 8), (2, 2), (21, 0), (23, 2)])]
SU = ("CEC 2017 D10", "CEC 2022 D10", "CEC 2017 D30", "CEC 2017 D50")
SC = ("#bdd7ee", "#9dc3e6", "#2e75b6", "#1f4e79")
for i, (n, v) in enumerate(A):
    y = len(A) - 1 - i; r = l = 0
    for (w, b), c in zip(v, SC):
        ax.barh(y, w, left=r, color=c, height=0.66, edgecolor="white", lw=0.5); r += w
        ax.barh(y, -b, left=-l, color=c, height=0.66, edgecolor="white", lw=0.5, hatch="////", alpha=0.9); l += b
    ax.text(r + 0.8, y, str(r), va="center", fontsize=7.8, weight="bold")
    ax.text(-l - 0.8, y, str(l), va="center", ha="right", fontsize=7.8)
ax.axvline(0, color="k", lw=0.8)
ax.set_yticks(range(len(A))); ax.set_yticklabels([a[0] for a in A[::-1]])
ax.set_xlim(-22, 66); ax.set_xticks([-20, -10, 0, 10, 20, 30, 40, 50, 60])
ax.set_xticklabels(["20", "10", "0", "10", "20", "30", "40", "50", "60"])
ax.set_xlabel("Functions on which removal makes DRXO better (left) / worse (right)", labelpad=2)
ax.set_title("(a) Ablation: mechanism removed from DRXO", loc="left", fontsize=8.8, weight="bold")
ax.legend(handles=[Patch(color=c, label=s) for c, s in zip(SC, SU)], loc="lower right", frameon=False,
          fontsize=7.2, ncol=4, bbox_to_anchor=(1.0, -0.42), handlelength=1.2, columnspacing=1.0)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)

# (b) factorial additions -----------------------------------------------------------------------------------
ax = fig.add_subplot(gs[1, :])
Fa = [("Oldest-grain consumption", (13, 16, 0), (17, 12, 0)),
      ("Stored-energy driving force", (4, 25, 0), (13, 16, 0)),
      ("Nucleation with Z–H coupling", (6, 20, 3), (10, 15, 4)),
      ("JMAK growth-front schedule", (4, 25, 0), (3, 26, 0)),
      ("Arrhenius mobility", (1, 27, 1), (0, 29, 0)),
      ("Uniform selection of xᵣ₁", (0, 22, 7), (0, 15, 14)),
      ("All DRXO components (DRXO)", (16, 13, 0), (20, 8, 1))]
CD = {30: "#2e75b6", 50: "#1f4e79"}
for i, (n, d30, d50) in enumerate(Fa):
    y = len(Fa) - 1 - i
    for off, (D, (b, t, w)) in zip((0.19, -0.19), ((30, d30), (50, d50))):
        ax.barh(y + off, b, color=CD[D], height=0.36)
        ax.barh(y + off, -w, color="#c55a11", height=0.36, alpha=0.55 if D == 30 else 0.95)
        if b:
            ax.text(b + 0.4, y + off, str(b), va="center", fontsize=7.2)
        if w:
            ax.text(-w - 0.4, y + off, str(w), va="center", ha="right", fontsize=7.2)
ax.axvline(0, color="k", lw=0.8)
ax.set_yticks(range(len(Fa))); ax.set_yticklabels([f[0] for f in Fa[::-1]])
ax.set_xlim(-17, 23); ax.set_xticks([-15, -10, -5, 0, 5, 10, 15, 20])
ax.set_xticklabels(["15", "10", "5", "0", "5", "10", "15", "20"])
ax.set_xlabel("Functions on which the change makes SR-skel worse (left) / better (right)")
ax.set_title("(b) Factorial decomposition: component added to SR-skel (CEC 2017, 10 paired runs)",
             loc="left", fontsize=8.8, weight="bold")
ax.legend(handles=[Patch(color=CD[30], label="D = 30, better"), Patch(color=CD[50], label="D = 50, better"),
                   Patch(color="#c55a11", alpha=0.55, label="D = 30, worse"),
                   Patch(color="#c55a11", alpha=0.95, label="D = 50, worse")],
          loc="lower right", frameon=False, fontsize=7.2, ncol=4, bbox_to_anchor=(1.0, -0.36),
          handlelength=1.2, columnspacing=1.0)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)

# (c), (d) replacement diagnostics ------------------------------------------------------------------------
R = json.load(open(__import__("os").path.join(__import__("os").path.dirname(__file__), "..", "results", "cons.json")))
cyc = {(r["fid"], r["s"]): r for r in R if r["var"] == "srskel"}
age = {(r["fid"], r["s"]): r for r in R if r["var"] == "F_sr_age"}
keys = sorted(set(cyc) & set(age))
for k, (key, lab, log, ttl) in enumerate((("age_pop", "Mean age of the population (passes)", False,
                                            "(c) Mean population age"),
                                           ("div25", "Diversity at 25 % of the budget", True,
                                            "(d) Diversity at 25 % of budget"))):
    ax = fig.add_subplot(gs2[0, k])
    x = np.array([cyc[q][key] for q in keys]); y = np.array([age[q][key] for q in keys])
    if log:
        x = np.maximum(x, 1e-12); y = np.maximum(y, 1e-12)
        ax.set_xscale("log"); ax.set_yscale("log"); lo, hi = 10 ** np.floor(np.log10(min(x.min(), y.min()))), 1
    else:
        lo, hi = 0, max(x.max(), y.max()) * 1.05
    ax.plot([lo, hi], [lo, hi], color="#555555", lw=0.8, ls="--")
    ax.scatter(x, y, s=13, color="#1f4e79", alpha=0.75, edgecolor="white", lw=0.4)
    ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
    ax.set_xlabel("Cyclic pointer (SR-skel)"); ax.set_ylabel("Age-based consumption")
    med = f"medians {np.median(x):.3f} / {np.median(y):.3f}" if log else f"means {x.mean():.1f} / {y.mean():.1f}"
    below = int(np.sum(y < x))
    ax.text(0.04, 0.96, f"{below} of {len(keys)} runs below the diagonal\n{med}", transform=ax.transAxes,
            va="top", fontsize=7.2)
    ax.set_title(ttl, loc="left", fontsize=8.8, weight="bold")
    ax.grid(alpha=0.3, lw=0.5)
    print(key, below, len(keys), np.median(x), np.median(y), x.mean(), y.mean())
fig.savefig("Figure6_mechanisms.tif", dpi=600, pil_kwargs={"compression": "tiff_lzw"})
fig.savefig("Figure6_mechanisms.pdf"); fig.savefig("Figure6_mechanisms.png", dpi=150)
