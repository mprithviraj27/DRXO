"""Engineering design case studies (manuscript Section 5.3, Table 11, Supplementary Table S13).

Repeats, with the frozen DRXO code, the best of the 25 stored CEC 2020 runs on five mechanical design
problems and saves the design vector actually used by the official problem code (discrete variables rounded)
together with every inequality-constraint value. Each repeated run reproduces the stored objective value.

Run from the repository root:
    CEC_LIB_DIR=<folder with the compiled CEC 2020 library> python DRXO_revision/scripts/case_studies.py
Output: DRXO_revision/results/case_study_designs.json
"""
import json
import os
import sys

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "benchmarks"))
sys.path.insert(0, os.path.join(ROOT, "drxo"))
import rwc                                   # noqa: E402  CEC 2020 real-world constrained suite wrapper
from drxo import drxo_u_final                # noqa: E402  frozen DRXO (SHA-256 bb924c68...aa36bb1)

PROBLEMS = {15: "speed reducer", 18: "pressure vessel", 19: "welded beam", 24: "robot gripper",
            26: "four-stage gear box"}
RES = os.path.join(ROOT, "results", "cec2020", "res_rw20.json")     # rows: [problem, algorithm, seed, f, v, fe]
OUT = os.path.join(ROOT, "DRXO_revision", "results", "case_study_designs.json")


def details(k, x):
    """Objective and constraint values from the official C code; it rounds discrete variables in place."""
    ng, nh = rwc.GN[k - 1], rwc.HN[k - 1]
    xx = np.array(x, dtype=np.float64, copy=True)
    fv, gv, hv = np.zeros(1), np.zeros(max(ng, 1)), np.zeros(max(nh, 1))
    rwc._lib.cec20_func(xx, k, fv, gv, hv)
    return xx, float(fv[0]), gv[:ng].copy(), hv[:nh].copy()


def main():
    stored = json.load(open(RES))
    out = {}
    for k, name in PROBLEMS.items():
        rows = [r for r in stored if r[0] == k and r[1] == "DRXO" and r[3] is not None]
        best = min(rows, key=lambda r: r[3])
        s = best[2]
        key, raw, lb, ub, D = rwc.make(k)
        xb, fb, info = drxo_u_final(key, lb, ub, D, max_fe=rwc.maxfes(D), seed=20000 + 100 * k + s)
        x_used, f, g, h = details(k, xb)
        assert abs(f - best[3]) <= 1e-9 * max(1.0, abs(f)), (k, f, best[3])   # reproduces the stored run
        out[k] = dict(name=name, seed=s, D=int(D), f=f, fstar=rwc.FSTAR[k], x_used=x_used.tolist(),
                      g=g.tolist(), lb=lb.tolist(), ub=ub.tolist(), stored_best=best[3], fe=info["fe"])
        print(f"RC{k} {name}: f = {f:.10g} (best-known {rwc.FSTAR[k]:.10g}), max g = {g.max():.3g}")
    json.dump(out, open(OUT, "w"), indent=1)


if __name__ == "__main__":
    main()
