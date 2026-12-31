import json, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": ["Times New Roman", "Liberation Serif", "DejaVu Serif"], "mathtext.fontset": "stix", "font.size": 8.5})
D = 50; CP = np.array([0.01, 0.02, 0.03, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]) * 10000 * D
T = {}
for f, a, s, h, e in json.load(open("/home/claude/w/repo/DRXO/results/cec14/traces_d50.json")): T.setdefault((f, a), []).append(h)
for f in (4, 10, 17, 21, 24, 30):
    rows = np.loadtxt(f"/home/claude/w/ext/res/L-SHADE/L-SHADE_{f}_{D}.txt"); rows[rows <= 1e-8] = 0
    T[(f, "L-SHADE")] = rows.T.tolist()
ST = [("DRXO-U", "DRXO", "#1f4e79", "-"), ("DRX-off", "DRX-off", "#8c8c8c", "--"), ("L-SHADE", "L-SHADE", "#c55a11", ":")]
fig, axs = plt.subplots(2, 3, figsize=(10, 6.2))
for ax, f in zip(axs.flat, (4, 10, 17, 21, 24, 30)):
    for key, lab, c, ls in ST:
        H = np.array(T[(f, key)]); H = np.maximum(H, 1e-8)
        q1, med, q3 = np.percentile(H, [25, 50, 75], axis=0)
        ax.fill_between(CP, q1, q3, color=c, alpha=0.15, lw=0)
        ax.plot(CP, med, ls, color=c, lw=1.6, label=lab)
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_title(f"F{f}", fontsize=10)
    ax.set_xlabel("Function evaluations"); ax.set_ylabel("Error (median, IQR)"); ax.grid(alpha=0.3, lw=0.5)
axs[0, 0].legend(frameon=False)
fig.tight_layout(); fig.savefig("Figure7_convergence.tif", dpi=600, pil_kwargs={"compression": "tiff_lzw"}); fig.savefig("Figure7_convergence.pdf")
