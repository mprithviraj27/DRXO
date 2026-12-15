import json, numpy as np
R0 = "/home/claude/w/repo/DRXO/results"
fl = lambda e: 0.0 if e <= 1e-8 else float(e)
NAME = {"DRXO-U": "DRXO", "DRX-off": "DRX-off", "SR-skel": "SR-skel"}
def heldout(D):
    """dict alg -> fid -> np.array (runs in seed order for our algorithms)"""
    R = {}
    rows = sorted(json.load(open(f"{R0}/cec14/py_d{D}.json")), key=lambda r: (r[1], r[0], r[2]))
    for f, a, s, e in rows: R.setdefault(NAME[a], {}).setdefault(f, []).append(fl(e))
    for name, fn in (("L-SRTDE", "l-srtde"), ("RDE", "rde"), ("jSO", "jso")):
        for f, s, e in sorted(json.load(open(f"{R0}/cec14/{fn}_d{D}.json"))): R.setdefault(name, {}).setdefault(f, []).append(fl(e))
    for f in range(1, 31):
        rows = [l.split() for l in open(f"/home/claude/w/ext/res/L-SHADE/L-SHADE_{f}_{D}.txt") if l.strip()]
        R.setdefault("L-SHADE", {})[f] = [fl(float(v)) for v in rows[-1]]
    return {a: {f: np.array(v) for f, v in d.items()} for a, d in R.items()}
def design(path):
    R = {}
    for r in sorted(json.load(open(f"{R0}/design/{path}")), key=lambda r: (r[1], r[0], r[2])):
        R.setdefault(r[1], {}).setdefault(r[0], {})[r[2]] = fl(r[3])
    return R
