import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Polygon, Patch

plt.rcParams.update({"font.family": ["Times New Roman", "Liberation Serif", "DejaVu Serif"], "font.size": 8.5,
                     "mathtext.fontset": "custom", "mathtext.rm": "Liberation Serif",
                     "mathtext.it": "Liberation Serif:italic", "mathtext.bf": "Liberation Serif:bold"})
DRX, DRXE = "#fbe5d6", "#c55a11"     # DRX mechanisms
SH, SHE = "#e7eef6", "#1f4e79"       # shared DE skeleton
IO, IOE = "#f2f2f2", "#595959"
LH = 2.55                             # line height (data units)

items = [
    ("term", "Start", None, IO, IOE),
    ("box", "Initialisation",
     [r"$N_0$ = 18$D$ grains sampled uniformly in $[l,\,u]^D$",
      r"strain $\varepsilon_i$ = 0, age $a_i$ = 0, thermal state $s$ = 0.5"], SH, SHE),
    ("box", "Step 1 – Stored energy and thermal state",
     [r"stored energy $E_i$ by min–max normalisation, Eq. (6)",
      r"thermal state $s$ = SR of the previous pass",
      r"$\theta$, Eq. (16); Zener–Hollomon factor $z$, Eq. (19); JMAK front $X(\tau)$, Eq. (8)"], DRX, DRXE),
    ("box", "Step 2 – Boundary migration (trial generation)",
     [r"Arrhenius mobility $M_i$ (scale factor), Eqs. (17)–(18)",
      r"driving force $\delta_i$ = 0.5[1 + max($E_i - E_g$, 0)], Eq. (10)",
      r"growth front $g$ from the best $n_\varphi$ grains; bulge $B_i$, Eq. (13)",
      r"$\mathbf{v}_i$ by Eqs. (9)–(11); binomial crossover → trial $\mathbf{u}_i$, Eq. (12)"], DRX, DRXE),
    ("box", "Step 3 – Selection with grain consumption",
     [r"evaluate all trials; accept $\mathbf{u}_i$ if $f(\mathbf{u}_i) \leq f(\mathbf{x}_i)$, Eq. (20)",
      r"accepted trials consume the oldest grains, Eq. (21)",
      r"strain update (work hardening and recovery), Eq. (22)",
      r"update ages, bulge memory, Eq. (14), and SR, Eq. (15)"], DRX, DRXE),
    ("dia", r"$\varepsilon_i \geq \varepsilon_c$ for any grain?" + "\nEq. (23)", None, None, None),
    ("box", "Step 4 – Strain-triggered nucleation",
     [r"nucleate with probability $p_{\mathrm{nuc}}$, Eq. (24); nucleus by Eqs. (25)–(26)",
      r"dissolve nuclei that fail to grow; update $\rho$, Eq. (27)"], DRX, DRXE),
    ("box", "Step 5 – Coarsening",
     [r"linear population size reduction to $N$ = 4, Eq. (28)",
      r"remove the highest-energy grains; record the best solution"], SH, SHE),
    ("dia", "Budget of evaluations\nexhausted?", None, None, None),
    ("term", "Return the best grain", None, IO, IOE),
]
GAP = 4.2
heights = []
for kind, t, body, *_ in items:
    heights.append(4.6 if kind == "term" else 9.6 if kind == "dia" else 4.4 + LH * (len(body) + 0.6))
total = sum(heights) + GAP * (len(items) - 1)
fig, ax = plt.subplots(figsize=(7.2, 0.074 * total + 0.6))
ax.set_xlim(0, 100); ax.set_ylim(-1, total + 1); ax.axis("off")
W = 60; X0 = 20; CX = X0 + W / 2
pos = []
y = total
for (kind, t, body, fc, ec), h in zip(items, heights):
    yb = y - h
    if kind == "term":
        w = 30
        ax.add_patch(FancyBboxPatch((CX - w / 2, yb), w, h, boxstyle="round,pad=0,rounding_size=2.3",
                                    fc=fc, ec=ec, lw=1.1))
        ax.text(CX, yb + h / 2, t, ha="center", va="center", fontsize=8.8, weight="bold", color=ec)
    elif kind == "dia":
        hw, hh = 17, h / 2
        cy = yb + hh
        ax.add_patch(Polygon([(CX, cy + hh), (CX + hw, cy), (CX, cy - hh), (CX - hw, cy)], closed=True,
                             fc="white", ec="#333333", lw=1.0))
        ax.text(CX, cy, t, ha="center", va="center", fontsize=8.0, linespacing=1.3)
    else:
        ax.add_patch(FancyBboxPatch((X0, yb), W, h, boxstyle="round,pad=0,rounding_size=1.6",
                                    fc=fc, ec=ec, lw=1.1))
        ax.text(CX, y - 1.4, t, ha="center", va="top", fontsize=8.9, weight="bold", color=ec)
        for k, line in enumerate(body):
            ax.text(CX, y - 4.9 - LH * k, line, ha="center", va="top", fontsize=7.7)
    pos.append((yb, y))
    y = yb - GAP


def arrow(x1, y1, x2, y2):
    ax.annotate("", xy=(x2, y2), xytext=(x1, y1),
                arrowprops=dict(arrowstyle="-|>", color="#333333", lw=1.0, shrinkA=0, shrinkB=0))


for i in range(len(items) - 1):
    arrow(CX, pos[i][0], CX, pos[i + 1][1])
# labels on the 'yes' branches
for i in (5, 8):
    ax.text(CX + 1.2, pos[i][0] - GAP / 2, "yes", fontsize=7.6, va="center")
# 'no' bypass of nucleation -> Step 5
d1 = pos[5]; cy1 = (d1[0] + d1[1]) / 2; s5 = pos[7]; ys5 = (s5[0] + s5[1]) / 2
xr = X0 + W + 6
ax.plot([CX + 17, xr, xr], [cy1, cy1, ys5], color="#333333", lw=1.0)
arrow(xr, ys5, X0 + W, ys5)
ax.text(CX + 18, cy1 + 1.0, "no", fontsize=7.6)
# loop back -> Step 1
d2 = pos[8]; cy2 = (d2[0] + d2[1]) / 2; s1 = pos[2]; ys1 = (s1[0] + s1[1]) / 2
xl = X0 - 6
ax.plot([CX - 17, xl, xl], [cy2, cy2, ys1], color="#333333", lw=1.0)
arrow(xl, ys1, X0, ys1)
ax.text(CX - 18, cy2 + 1.0, "no", fontsize=7.6, ha="right")
ax.text(xl - 1.0, (cy2 + ys1) / 2, "next pass", rotation=90, fontsize=7.6, ha="right", va="center")

ax.legend(handles=[Patch(fc=DRX, ec=DRXE, label="DRX mechanism"),
                   Patch(fc=SH, ec=SHE, label="Shared DE / L-SHADE skeleton")],
          loc="upper left", bbox_to_anchor=(0.0, 1.0), frameon=False, fontsize=7.8)
fig.subplots_adjust(0.01, 0.01, 0.99, 0.99)
fig.savefig("Figure1_flowchart.tif", dpi=600, pil_kwargs={"compression": "tiff_lzw"})
fig.savefig("Figure1_flowchart.pdf"); fig.savefig("Figure1_flowchart.png", dpi=150)
