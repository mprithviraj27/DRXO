"""2^3 factorial of eps_c0 {3, 9} x mu_max {0.55, 0.75} x c_heat {0.3, 1.0} on CEC 2017, D = 30 (10 paired runs).
(1) each corner against the default DRXO (signed-rank, paired by seed); (2) rank-transformed three-way ANOVA per function."""
import json, itertools, numpy as np
from scipy.stats import f as fdist, rankdata
from rules import p_signed, verdict, holm
fl = lambda e: 0.0 if e <= 1e-8 else float(e)
R = {}
for f, v, s, e, *_ in json.load(open("/home/claude/w/run/fac_cec17_d30.json")):
    R.setdefault(v, {}).setdefault(f, {})[s] = fl(e)
for f, v, s, e, *_ in json.load(open("/home/claude/w/repo/DRXO/results/design/res_cec17_d30.json")):
    if v == "C1sm" and s < 10: R.setdefault("C1sm", {}).setdefault(f, {})[s] = fl(e)
FIDS = sorted(R["C1sm"]); RUNS = range(10)
levels = {"e": (3, 9), "m": (55, 75), "h": (3, 10)}
name = lambda e, m, h: f"fac_e{e}_m{m}_h{h}"
corners = list(itertools.product(*levels.values()))
out = {"corner_vs_default": {}, "anova": {}}
for c in corners:
    v = name(*c); cnt = [0, 0, 0]
    for f in FIDS:
        a = np.array([R[v][f][s] for s in RUNS]); b = np.array([R["C1sm"][f][s] for s in RUNS])
        cnt[verdict(a, b, p_signed(a, b))] += 1
    out["corner_vs_default"][v] = cnt
    print(v, cnt)
terms = ["e", "m", "h", "e:m", "e:h", "m:h", "e:m:h"]
P = {t: [] for t in terms}; ETA = {t: [] for t in terms}
for f in FIDS:
    y = []; X = []
    for c in corners:
        for s in RUNS:
            y.append(R[name(*c)][f][s]); X.append([1 if c[i] == levels[k][1] else -1 for i, k in enumerate("emh")])
    y = rankdata(np.array(y)); X = np.array(X); n = len(y)
    cols = {"e": X[:, 0], "m": X[:, 1], "h": X[:, 2], "e:m": X[:, 0] * X[:, 1], "e:h": X[:, 0] * X[:, 2], "m:h": X[:, 1] * X[:, 2], "e:m:h": X[:, 0] * X[:, 1] * X[:, 2]}
    sst = ((y - y.mean()) ** 2).sum(); ss = {t: (cols[t] @ y) ** 2 / n for t in terms}
    seeds = np.array([s for c in corners for s in RUNS])   # seed as a blocking factor (10 levels)
    ssb = sum(((y[seeds == s].mean() - y.mean()) ** 2) * (seeds == s).sum() for s in RUNS)
    sse = sst - sum(ss.values()) - ssb; dfe = n - 8 - (len(RUNS) - 1)
    for t in terms:
        F = ss[t] / (sse / dfe) if sse > 0 else 0.0
        P[t].append(1 - fdist.cdf(F, 1, dfe) if sse > 0 else 1.0); ETA[t].append(ss[t] / sst if sst > 0 else 0.0)
for t in terms:
    p = np.array(P[t]); h = holm(p)
    out["anova"][t] = dict(sig=int((p < 0.05).sum()), sig_holm=int((h < 0.05).sum()), median_eta=float(np.median(ETA[t])), max_eta=float(np.max(ETA[t])))
    print(t, out["anova"][t])
json.dump(out, open("fac_results.json", "w"), indent=1)
print("residual df", 80 - 8 - 9)
