"""F29 diagnostic: all 25 held-out seeds at D = 10, 30, 50, frozen configuration, with per-pass logging.
Logging only (irel = summed improvement of successful trials / (N * population objective range)); search identical."""
import sys, json, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from multiprocessing import Pool
import numpy as np
def job(a):
    from cec14off import make; from drx_so_log import drx_so; from variants import V
    D, s = a; f, b = make(29, D); st = {}
    r = drx_so(f, -100, 100, D, max_fe=10000 * D, seed=14000 + 100 * 29 + s, stats=st, **V["C1sm"])
    e = r[1] - b
    return dict(D=D, s=s, err=(0.0 if e <= 1e-8 else float(e)), nuc=st.get("nuc_events", 0),
                log=[{k: v for k, v in L.items()} for L in st["log"]])
if __name__ == "__main__":
    os.makedirs("runs", exist_ok=True)
    jobs = [(D, s) for D in (30, 10, 50) for s in range(25) if not os.path.exists(f"runs/D{D}_s{s}.json")]
    with Pool(2) as p:
        for r in p.imap_unordered(job, jobs):
            tmp = f"runs/D{r['D']}_s{r['s']}.json.tmp"; json.dump(r, open(tmp, "w")); os.replace(tmp, tmp[:-4]); print(r["D"], r["s"], r["err"], flush=True)
    print("FINISHED")
