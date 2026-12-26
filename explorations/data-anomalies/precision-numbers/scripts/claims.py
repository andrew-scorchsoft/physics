"""The statistics that get locked. Same code runs on either half."""
from followup import *
from nuclear import *
import editions
PWA = {"DPWA", "IPWA"}          # partial-wave analyses, as PDG labels them
SKIP = PWA | {"RVUE", "FIT", "THEO", "LATT", "L+P"}  # reviews, fits and theory
MASS = {1995: "mass_exp.mas95", 2003: "mass03.txt", 2012: "mass12.txt", 2016: "mass16.txt", 2020: "mass20.txt"}
rsig = lambda z: np.median(np.abs(z)) / .6745

def newcomers(g):
    """Each result against the weighted average of at least two EARLIER ones."""
    R = []
    for k, v in g.items():
        for i in range(2, len(v)):
            old = [r for r in v[:i] if r["year"] < v[i]["year"]]
            if len(old) < 2: continue
            m, s = wmean(np.array([r["x"] for r in old]), np.array([(r["ep"] + abs(r["en"])) / 2 for r in old]))
            e = abs(v[i]["en"]) if v[i]["x"] > m else v[i]["ep"]
            R.append((particle(k), v[i]["year"], (v[i]["x"] - m) / np.hypot(e, s), v[i]["tech"], v[i]["doc"], k))
    return R

def boot(R, stat, rng, n=2000):
    """resample whole particles"""
    by = collections.defaultdict(list)
    for r in R: by[r[0]].append(r)
    ks = list(by); T = []
    for _ in range(n):
        s = sum((by[ks[i]] for i in rng.integers(0, len(ks), len(ks))), [])
        try: T.append(stat(s))
        except ValueError: pass
    T = np.array(T); return T[np.isfinite(T)]

def drift(R):
    """rank correlation of year with |pull|, 1990 on, leaving out PWA/reviews/fits"""
    a = [(r[1], abs(r[2])) for r in R if r[1] >= 1990 and r[3] not in SKIP]
    return stats.spearmanr(*zip(*a)).statistic if len(a) > 10 else np.nan

def pwa_gap(R):
    """log ratio of scatter: partial-wave results to all others, since 2010"""
    a = [r[2] for r in R if r[1] >= 2010 and r[3] in PWA]; b = [r[2] for r in R if r[1] >= 2010 and r[3] not in SKIP]
    return np.log(rsig(a) / rsig(b)) if min(len(a), len(b)) > 5 else np.nan

def bfac_lhcb(g):
    """(BaBar or Belle) minus LHCb, branching quantities, sigma, one number per quantity"""
    out = {}
    for k, v in g.items():
        if not (v[0]["type"] or "").startswith("B"): continue
        d = []
        for a in v:
            for b in v:
                if a["tech"] in ("BABR", "BELL") and b["tech"] == "LHCB":
                    d.append(np.clip((a["x"] - b["x"]) / np.hypot((a["ep"] + abs(a["en"])) / 2, (b["ep"] + abs(b["en"])) / 2), -3, 3))
        if d: out[k] = np.mean(d)
    return out

def extrap(half):
    """AME '#' estimates against the first later table with a measurement"""
    A = {y: ame(f) for y, f in MASS.items()}; ks, q = [], []
    for a, b in ((1995, 2003), (2003, 2012), (2012, 2020)):
        for k in A[a]:
            if tile_half(*k) == half and A[a][k][2] and k in A[b] and not A[b][k][2] and k[0] > 7: ks.append(k); q.append((A[b][k][0] - A[a][k][0]) / np.hypot(A[a][k][1], A[b][k][1]))
    return ks, np.array(q)
def revise(half, a, b, f=.5):
    """measured masses whose error at least halved, in units of hypot(old,new)"""
    A, B = ame(MASS[a]), ame(MASS[b])
    ks = [k for k in A if tile_half(*k) == half and k in B and not A[k][2] and not B[k][2] and B[k][1] < f * A[k][1] and k[0] > 1]
    return ks, np.array([(B[k][0] - A[k][0]) / np.hypot(A[k][1], B[k][1]) for k in ks])
def tileboot(ks, q, st, rng, n=2000):
    t = np.unique([f"{z//6},{m//6}" for z, m in ks], return_inverse=True)[1]; by = [q[t == i] for i in range(t.max() + 1)]
    return np.array([st(np.concatenate([by[i] for i in rng.integers(0, len(by), len(by))])) for _ in range(n)])
def low(T, o, null):
    """one-sided p that the true value is on the other side of null"""
    return (np.sum(T <= null) + 1) / (len(T) + 1) if o > null else (np.sum(T >= null) + 1) / (len(T) + 1)

def run(half):
    rng = np.random.default_rng(SEED + 9); g = load(half); R = newcomers(g); out = []
    o = drift(R); out.append(("C1", "tension of new results with earlier averages rises after 1990 (no partial-wave)", sum(r[1] >= 1990 and r[3] not in SKIP for r in R), o, low(boot(R, drift, rng), o, 0)))
    o = pwa_gap(R); out.append(("C2", "partial-wave results scatter more than others: log ratio of robust sigma", sum(r[1] >= 2010 and r[3] in PWA for r in R), o, low(boot(R, pwa_gap, rng), o, 0)))
    ks, q = extrap(half); o = rsig(q); out.append(("C3", "extrapolated masses miss by LESS than stated: robust sigma", len(q), o, low(tileboot(ks, q, rsig, rng), o, 1)))
    ks, q = revise(half, 2012, 2020); o = rsig(q); out.append(("C4", "measured masses 2012-2020 move MORE than the generous limit: robust sigma", len(q), o, low(tileboot(ks, q, rsig, rng), o, 1)))
    d = bfac_lhcb(g); v = np.array(list(d.values())); T = np.array([(rng.choice([-1, 1], len(v)) * v).mean() for _ in range(20000)]); o = v.mean(); out.append(("C5", "BaBar/Belle rates above LHCb rates: mean difference in sigma", len(v), o, (np.sum(T >= o) + 1) / 20001))
    return out
if __name__ == "__main__":
    import sys
    if len(sys.argv) < 2: sys.exit("usage: claims.py open|hidden")
    if sys.argv[1] == "hidden" and not os.path.exists(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "LOCKED.md")): sys.exit("write LOCKED.md first")
    for r in run(sys.argv[1]): print(r[0], r[1], "| n", r[2], "| value %.3f | one-sided p %.2g" % r[3:])
