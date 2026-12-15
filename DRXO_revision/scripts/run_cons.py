"""Consumption diagnostics on the design suite CEC 2017, D = 30: which grains are overwritten under
age-based consumption (F_sr_age, and DRXO) and under the cyclic pointer (SR-skel, F_dx_age). Logging only."""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from multiprocessing import Pool
import numpy as np
def job(a):
    from cec17off import make; from drx_cons import drx_so; from variants import V
    fid, var, s = a; D = 30; f, b = make(fid, D); st = {}
    r = drx_so(f, -100, 100, D, max_fe=10000 * D, seed=5000 + 100 * fid + s, stats=st, **V[var])
    c = np.array(st.get('cons', [])); L = st['log']; n = len(L)
    w = c[:, 4] if len(c) else np.ones(1)
    return dict(fid=fid, var=var, s=s, err=max(r[1] - b, 0.0),
                rank_mean=float(np.average(c[:, 0], weights=w)) if len(c) else None,
                age_consumed=float(np.average(c[:, 1], weights=w)) if len(c) else None,
                age_pop=float(np.mean(c[:, 2])) if len(c) else None,
                top20=float(np.average(c[:, 3], weights=w)) if len(c) else None,
                div25=L[int(0.25 * n)]['div'], div50=L[int(0.5 * n)]['div'], SR=float(np.mean([e['SR'] for e in L])))
if __name__ == "__main__":
    OUT = "cons.json"; out = json.load(open(OUT)) if os.path.exists(OUT) else []
    done = {(r['fid'], r['var'], r['s']) for r in out}
    fids = [1] + list(range(3, 31))
    jobs = [(f, v, s) for s in (0, 1) for f in fids for v in ("srskel", "F_sr_age", "C1sm", "F_dx_age") if (f, v, s) not in done]
    with Pool(1) as p:
        for r in p.imap_unordered(job, jobs):
            out.append(r); json.dump(out, open(OUT + ".tmp", "w")); os.replace(OUT + ".tmp", OUT)
    print("FINISHED")
