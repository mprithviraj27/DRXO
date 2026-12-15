from load import heldout; from rules import *
import numpy as np, json, csv
RIV = ["DRX-off", "L-SHADE", "jSO", "RDE", "L-SRTDE", "SR-skel"]; PAIRED = {"DRX-off", "SR-skel"}
rows = []; summ = {}; allp = []
for D in (10, 30, 50):
    R = heldout(D)
    for riv in RIV:
        ps_r, ps_s, As, cis = [], [], [], []
        for f in range(1, 31):
            a, b = R["DRXO"][f], R[riv][f]
            pr = p_rank(a, b); ps_r.append(pr)
            ps = p_signed(a, b) if riv in PAIRED else np.nan; ps_s.append(ps)
            A = A12(a, b); lo, hi = (A12_ci_paired if riv in PAIRED else A12_ci)(a, b, rng=np.random.default_rng(1000 * D + f)); As.append(A); cis.append((lo, hi))
            rows.append(dict(D=D, rival=riv, F=f, mean_DRXO=a.mean(), median_DRXO=float(np.median(a)), mean_rival=b.mean(), median_rival=float(np.median(b)),
                             n_DRXO=a.size, n_rival=b.size, p_ranksum=pr, p_signedrank=ps, A=A, A_lo=lo, A_hi=hi))
            allp.append((D, riv, f, pr if riv not in PAIRED else ps))
        hr = holm(ps_r)
        c_r = [0, 0, 0]; c_h = [0, 0, 0]; c_s = [0, 0, 0]; c_sh = [0, 0, 0]
        for i, f in enumerate(range(1, 31)):
            a, b = R["DRXO"][f], R[riv][f]
            c_r[verdict(a, b, ps_r[i])] += 1; c_h[verdict(a, b, hr[i])] += 1
        if riv in PAIRED:
            hs = holm(ps_s)
            for i, f in enumerate(range(1, 31)):
                a, b = R["DRXO"][f], R[riv][f]; c_s[verdict(a, b, ps_s[i])] += 1; c_sh[verdict(a, b, hs[i])] += 1
        lo = np.array([c[0] for c in cis]); hi = np.array([c[1] for c in cis]); A = np.array(As)
        ci_fav = int(((lo > 0.5) & (A - 0.5 >= 0.214)).sum()); ci_riv = int(((hi < 0.5) & (0.5 - A >= 0.214)).sum())
        ci_any_fav = int((lo > 0.5).sum()); ci_any_riv = int((hi < 0.5).sum())
        summ[f"{riv}|{D}"] = dict(rank=c_r, rank_holm=c_h, signed=c_s if riv in PAIRED else None, signed_holm=c_sh if riv in PAIRED else None,
                                  large_fav=int((A - 0.5 >= 0.214).sum()), large_riv=int((0.5 - A >= 0.214).sum()), medianA=float(np.median(A)),
                                  ci_excl_fav=ci_any_fav, ci_excl_riv=ci_any_riv, large_ci_fav=ci_fav, large_ci_riv=ci_riv)
        print(D, riv, summ[f"{riv}|{D}"])
# global Holm over all 540 tests (18 comparisons x 30 functions)
P = np.array([p for *_, p in allp]); H = holm(P); glob = {}
for (D, riv, f, p), h in zip(allp, H):
    R = heldout(D) if False else None
for D in (10, 30, 50):
    Rd = heldout(D)
    for riv in RIV:
        c = [0, 0, 0]
        for (DD, rr, f, p), h in zip(allp, H):
            if DD == D and rr == riv: c[verdict(Rd["DRXO"][f], Rd[riv][f], h)] += 1
        glob[f"{riv}|{D}"] = c
print("global Holm (540 tests):", glob)
json.dump(dict(summary=summ, global_holm=glob), open("heldout_tests.json", "w"), indent=1)
with open("S_heldout_per_function.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
