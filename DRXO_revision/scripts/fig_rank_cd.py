"""Critical-difference diagrams (Friedman mean ranks, Nemenyi CD) for CEC 2014, D = 10, 30, 50."""
import itertools
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

plt.rcParams.update({"font.family": ["Times New Roman", "Liberation Serif", "DejaVu Serif"], "mathtext.fontset": "stix", "font.size": 8.5})
R = {  # mean Friedman ranks, manuscript (former Table 8)
    "DRXO":    (3.90, 2.98, 2.68), "DRX-off": (4.15, 4.73, 4.78), "L-SHADE": (3.28, 3.72, 4.05),
    "jSO":     (3.20, 3.60, 3.72), "RDE":     (2.73, 2.67, 2.85), "L-SRTDE": (3.73, 3.30, 2.92)}
P = ("p = 1.9 × 10⁻²", "p = 9.7 × 10⁻⁵", "p = 6.6 × 10⁻⁶")
k, N = 6, 30
q = 2.850                                  # Studentised range / sqrt(2), alpha = 0.05, k = 6
CD = q * np.sqrt(k * (k + 1) / (6 * N))    # = 1.38
print("CD", round(CD, 3))
fig, axs = plt.subplots(3, 1, figsize=(7.2, 6.3))
for j, (ax, D) in enumerate(zip(axs, (10, 30, 50))):
    names = sorted(R, key=lambda n: R[n][j]); r = np.array([R[n][j] for n in names])
    ax.set_xlim(0.7, 6.3); ax.set_ylim(-2.6, 2.6); ax.axis("off")
    # axis (rank 1 on the left = best)
    ax.plot([2, 5], [1, 1], color="k", lw=0.9)
    for t in np.arange(2, 5.01, 0.25):
        ax.plot([t, t], [1, 1 + (0.18 if t % 1 == 0 else 0.09)], color="k", lw=0.8)
        if t % 1 == 0:
            ax.text(t, 1.35, f"{int(t)}", ha="center", va="bottom", fontsize=8)
    # CD bar
    ax.plot([2, 2 + CD], [1.95, 1.95], color="k", lw=1.4)
    for x in (2, 2 + CD):
        ax.plot([x, x], [1.85, 2.05], color="k", lw=1.0)
    ax.text(2 + CD / 2, 2.12, f"CD = {CD:.2f}", ha="center", va="bottom", fontsize=7.8)
    ax.text(5.0, 1.95, f"D = {D}   (Friedman {P[j]})", ha="right", va="center", fontsize=8.6, weight="bold")
    # labels: best half on the left, worst half on the right
    for i, (n, ri) in enumerate(zip(names, r)):
        left = i < 3
        yy = -0.55 - 0.85 * (i if left else 5 - i)
        xe = 1.65 if left else 5.35
        col = "#c55a11" if n == "DRXO" else "#222222"
        ax.plot([ri, ri, xe], [1, yy, yy], color=col, lw=1.0 if n != "DRXO" else 1.6)
        ax.text(xe + (-0.05 if left else 0.05), yy, f"{n} ({ri:.2f})", ha="right" if left else "left",
                va="center", fontsize=8.2, color=col, weight="bold" if n == "DRXO" else "normal")
    # cliques: maximal sets of consecutive algorithms whose rank range < CD
    cl = []
    for a in range(k):
        b = a
        while b + 1 < k and r[b + 1] - r[a] < CD:
            b += 1
        if b > a and not any(a >= c0 and b <= c1 for c0, c1 in cl):
            cl.append((a, b))
    for m, (a, b) in enumerate(cl):
        yb = 0.62 - 0.22 * m
        ax.plot([r[a] - 0.04, r[b] + 0.04], [yb, yb], color="#1f4e79", lw=3.0, solid_capstyle="round")
fig.subplots_adjust(0.01, 0.01, 0.99, 0.99, hspace=0.05)
fig.savefig("Figure3_rank_CD.tif", dpi=600, pil_kwargs={"compression": "tiff_lzw"})
fig.savefig("Figure3_rank_CD.pdf"); fig.savefig("Figure3_rank_CD.png", dpi=150)
