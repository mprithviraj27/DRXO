from load import design; from rules import *
import numpy as np, json
sets = {"c17d10": ("res_cec17_d10.json", range(25)), "c22d10": ("res_cec22_d10.json", range(30)),
        "c17d30": ("res_cec17_d30.json", range(10)), "c17d50": ("res_cec17_d50.json", range(10))}
cache = {k: design(v[0]) for k, v in sets.items()}
def cmp(setk, va, vb, test):
    R = cache[setk]; runs = list(sets[setk][1]); c = [0, 0, 0]
    if va not in R or vb not in R: return None
    for f in sorted(R[vb]):
        if f not in R[va]: continue
        rr = [s for s in runs if s in R[va][f] and s in R[vb][f]]
        a = np.array([R[va][f][s] for s in rr]); b = np.array([R[vb][f][s] for s in rr])
        p = p_rank(a, b) if test == "rank" else p_signed(a, b)
        c[verdict(a, b, p)] += 1
    return c
out = {}
abl = ["abl_notemp", "abl_parent", "abl_nodrive", "abl_nonuc", "abl_noZ", "skel2"]
print("Table 14: reduced variant worse/better than DRXO (C1sm)  [rank-sum | signed-rank]")
for v in abl:
    row = []
    for k in sets:
        r1 = cmp(k, v, "C1sm", "rank"); r2 = cmp(k, v, "C1sm", "signed")
        row.append((k, r1 and (r1[2], r1[0]), r2 and (r2[2], r2[0])))
    print(v, row); out[f"T14_{v}"] = row
print("Table 15")
for k in ("c17d30", "c17d50"):
    for v in ["F_sr_age", "F_sr_drive", "F_sr_nuc", "F_sr_front", "F_sr_map", "F_sr_r1", "C1sm"]:
        r1 = cmp(k, v, "srskel", "rank"); r2 = cmp(k, v, "srskel", "signed"); print(k, v, "vs srskel", r1, r2); out[f"T15_{k}_{v}"] = (r1, r2)
    for v in ["F_dx_age", "F_dx_front", "F_dx_map", "F_dx_r1", "srskel"]:
        r1 = cmp(k, v, "C1sm", "rank"); r2 = cmp(k, v, "C1sm", "signed"); print(k, v, "vs C1sm", r1, r2); out[f"T15_{k}_{v}"] = (r1, r2)
print("Table 17")
for v in ["sens_eps3", "sens_eps9", "sens_mu055", "sens_mu075", "sens_heat03"]:
    for k in ("c17d10", "c17d30"):
        r1 = cmp(k, v, "C1sm", "rank"); r2 = cmp(k, v, "C1sm", "signed"); print(k, v, r1, r2); out[f"T17_{k}_{v}"] = (r1, r2)
json.dump(out, open("design_tests.json", "w"))
