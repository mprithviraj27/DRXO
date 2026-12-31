import json, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": ["Times New Roman", "Liberation Serif", "DejaVu Serif"], "mathtext.fontset": "stix", "font.size": 8.5})
D = 30; mx = 10000 * D; b = 2900
runs = {"Failed run (seed 6)": json.load(open("runs/D30_s6.json")), "Successful run (seed 0)": json.load(open("runs/D30_s0.json"))}
sty = {"Failed run (seed 6)": ("#c55a11", "-"), "Successful run (seed 0)": ("#1f4e79", "-")}
fig, axs = plt.subplots(2, 2, figsize=(8.6, 5.6))
def sm(y, k=25):
    y = np.asarray(y, float); c = np.convolve(y, np.ones(k) / k, mode="same"); return c
for lab, r in runs.items():
    L = r["log"]; x = np.array([e["fe"] for e in L]) / mx; c, ls = sty[lab]
    axs[0, 0].plot(x, np.maximum([e["best"] - b for e in L], 1e-8), ls, color=c, lw=1.4, label=lab)
    axs[0, 1].plot(x, sm([e["SR"] for e in L]), ls, color=c, lw=1.2)
    axs[1, 0].plot(x, np.maximum([e["div"] for e in L], 1e-12), ls, color=c, lw=1.4)
    axs[1, 1].plot(x, [e["strain_max"] for e in L], ls, color=c, lw=0.8, alpha=0.9)
axs[0, 0].set_yscale("log"); axs[0, 0].set_ylabel("Best error"); axs[0, 0].legend(frameon=False, loc="upper right")
axs[0, 1].set_ylabel(r"Success rate $SR$ (25-pass mean)"); axs[0, 1].set_ylim(0, 0.8)
axs[0, 1].axvspan(0.1, 0.4, color="#999999", alpha=0.12, lw=0)
axs[1, 0].set_yscale("log"); axs[1, 0].set_ylabel(r"Diversity $div$, Eq. (32)")
axs[1, 1].axhline(6, color="#444444", ls="--", lw=0.9); axs[1, 1].text(0.62, 6.3, r"$\varepsilon_{\mathrm{c}0}$ = 6 (lowest critical strain)", fontsize=7.5)
axs[1, 1].set_ylabel("Largest strain in the population")
for a, t in zip(axs.flat, "abcd"):
    a.set_xlabel("Fraction of the budget"); a.grid(alpha=0.3, lw=0.5); a.set_title(f"({t})", loc="left", fontsize=9)
fig.tight_layout(); fig.savefig("Figure5_F29_traces.tif", dpi=600, pil_kwargs={"compression": "tiff_lzw"}); fig.savefig("Figure5_F29_traces.pdf")
