"""Follow-up tests that remove the obvious mechanical trap: if an error bar grows
in proportion to the measured value, low results look precise and drag averages
down. In log(value) with fractional errors that trap vanishes (error ~ value) or
pushes the OTHER way (error ~ square root of value, or constant)."""
from pdg_tests import *
def loggroups(g, minsig=0., types=None):
    out = {}
    for k, v in g.items():
        if types and not types(v[0]["type"] or ""): continue
        x = np.array([r["x"] for r in v]); 
        if not (np.all(x > 0) or np.all(x < 0)): continue
        x = np.abs(x); s = np.array([(r["ep"] + abs(r["en"])) / 2 for r in v]) / x
        # keep whole quantities only, chosen on the pooled significance per
        # measurement (a cut on each measurement would itself favour high ones)
        m, _ = wmean(np.log(x), s)
        if np.min(1 / (s * x / np.exp(m))) < minsig: continue
        out[k] = (np.log(x), s, v)
    return out
def egger(L, clip=4):
    """For each quantity: pair-averaged [pull of the less precise minus the more
    precise]. Returns one number per quantity (sigma units), + = sloppier is bigger."""
    r = {}
    for k, (y, s, v) in L.items():
        a = []
        for i in range(len(y)):
            for j in range(i):
                if v[i]["doc"] == v[j]["doc"] or abs(np.log(s[i] / s[j])) < .1: continue
                a.append(np.clip((y[i] - y[j]) / np.hypot(s[i], s[j]) * np.sign(s[i] - s[j]), -clip, clip))
        if a: r[k] = np.mean(a)
    return r
def eggerstat(L, rng, n=4000):
    """mean over quantities; p from sign flips by particle family (shared papers)"""
    r = egger(L); 
    if len(r) < 10: return len(r), np.nan, np.nan, np.nan
    u, pi = np.unique([particle(k) for k in r], return_inverse=True); v = np.array(list(r.values())); s = np.bincount(pi, v)
    T = np.array([(rng.choice([-1, 1], len(u)) * s).sum() for _ in range(n)])
    return len(v), v.mean(), (T / len(v)).std(), (np.sum(np.abs(T) >= abs(s.sum())) + 1) / (n + 1)
def pairs(g, minpairs=20, types=None, sign=True, clip=3):
    """Head-to-head record of every two experiments that measured the same things."""
    acc = collections.defaultdict(lambda: collections.defaultdict(list))
    for k, v in g.items():
        if types and not types(v[0]["type"] or ""): continue
        P = np.array([r["x"] for r in v]); s = np.array([(r["ep"] + abs(r["en"])) / 2 for r in v]); m, _ = wmean(P, s); mg = 1 if m > 0 or not sign else -1
        for i in range(len(v)):
            for j in range(i):
                a, b = v[i]["tech"], v[j]["tech"]
                if not a or not b or a == b: continue
                d = np.clip((P[i] - P[j]) / np.hypot(s[i], s[j]) * mg, -clip, clip)
                if a > b: a, b, d = b, a, -d
                acc[(a, b)][k].append(d)
    return {p: np.array([np.mean(x) for x in q.values()]) for p, q in acc.items() if len(q) >= minpairs}
