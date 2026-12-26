"""Tests on PDG measurements. Each returns (n, statistic text, effect, p, null)."""
from common import *
from scipy import stats
import collections

def load(half, rows=None, minn=2):
    rows = rows or pdg_rows(); sp = pdg_split(rows)
    g = {k: v for k, v in groups(rows, minn).items() if sp[particle(k)] == half}
    for v in g.values(): v.sort(key=lambda r: (r["year"] or 0, r["mid"]))
    return g

def sim(v, rng, truth=None):
    """Same measurements, same errors, honest Gaussian scatter about one true value."""
    m = truth
    out = []
    for r in v:
        a = rng.standard_normal(); out.append(dict(r, x=m + (a * r["ep"] if a > 0 else a * abs(r["en"]))))
    return out

class Pulls:
    def __init__(s, g):
        s.g = g; s.k = list(g); s.z = []; s.gi = []; s.rows = []; s.m = []
        for i, k in enumerate(s.k):
            z, x, e, m = loo_pulls(g[k]); s.z += list(z); s.gi += [i] * len(z); s.rows += g[k]; s.m += [m] * len(z)
        s.z = np.array(s.z); s.gi = np.array(s.gi); s.m = np.array(s.m)
        s.year = np.array([r["year"] or 0 for r in s.rows], float)
        s.rel = np.array([(r["ep"] + abs(r["en"])) / 2 for r in s.rows])
        s.idx = [np.where(s.gi == i)[0] for i in range(len(s.k))]
        s.x = np.array([r["x"] for r in s.rows])

def perm_p(stat, obs, draw, n=1000, two=True):
    t = np.array([stat(draw()) for _ in range(n)]); mu = t.mean(); sd = t.std()
    p = ((np.abs(t - mu) >= abs(obs - mu)).sum() + 1) / (n + 1) if two else ((t >= obs).sum() + 1) / (n + 1)
    return p, mu, sd

def within_shuffle(P, rng):
    def f():
        o = np.arange(len(P.z))
        for ix in P.idx: o[ix] = rng.permutation(ix)
        return o
    return f

def rank_in(P, v):
    """Within-quantity ranks, centred, unit variance per quantity of n>=2."""
    r = np.zeros(len(v))
    for ix in P.idx:
        q = stats.rankdata(v[ix]); q -= q.mean(); s = q.std(); r[ix] = q / s if s > 0 else 0
    return r

def cz(P, clip=4):
    """Clipped pulls, centred in each quantity."""
    z = np.clip(P.z, -clip, clip).copy()
    for ix in P.idx: z[ix] -= z[ix].mean()
    return z
