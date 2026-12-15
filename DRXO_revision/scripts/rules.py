import numpy as np
from scipy.stats import ranksums, wilcoxon
def tie_eq(a, b):
    return np.allclose(np.median(a), np.median(b), atol=1e-8) and np.allclose(a.mean(), b.mean(), rtol=1e-3, atol=1e-8)
def p_rank(a, b): return ranksums(a, b).pvalue
def p_signed(a, b):
    d = a - b
    if np.all(np.abs(d) <= 0): return 1.0
    return wilcoxon(a, b, zero_method="zsplit").pvalue
def verdict(a, b, p, alpha=0.05):
    """0 = a better, 1 = tie, 2 = a worse (paper rule)"""
    if tie_eq(a, b): return 1
    if p < alpha and np.median(a) <= np.median(b) and a.mean() < b.mean(): return 0
    if p < alpha and np.median(a) >= np.median(b) and a.mean() > b.mean(): return 2
    return 1
def holm(ps):
    ps = np.asarray(ps, float); m = len(ps); o = np.argsort(ps); adj = np.empty(m); run = 0.0
    for k, i in enumerate(o):
        run = max(run, min(1.0, (m - k) * ps[i])); adj[i] = run
    return adj
def A12(a, b):
    a = np.asarray(a)[:, None]; b = np.asarray(b)[None, :]
    return float(((a < b).sum() + 0.5 * (a == b).sum()) / (a.size * b.size))
def A12_ci(a, b, B=2000, rng=None):
    rng = rng or np.random.default_rng(0); vals = np.empty(B)
    for k in range(B):
        vals[k] = A12(rng.choice(a, a.size), rng.choice(b, b.size))
    return np.percentile(vals, [2.5, 97.5])

def A12_ci_paired(a, b, B=2000, rng=None):
    """bootstrap over matched seeds: resample seed indices and take both runs of each pair"""
    rng = rng or np.random.default_rng(0); n = len(a); vals = np.empty(B)
    for k in range(B):
        idx = rng.integers(0, n, n); vals[k] = A12(a[idx], b[idx])
    return np.percentile(vals, [2.5, 97.5])
