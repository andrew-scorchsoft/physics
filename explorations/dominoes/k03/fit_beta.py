"""K03: growth exponent of the longest chain's spread, 3+1 and 2+1, from runs/flat*.txt (columns: t, n, mean, variance, skewness, ...).
Prints local slopes, then fits var = A t^(2b) + B. Errors come from the spread between seeds."""
import glob, sys
import numpy as np
from scipy.optimize import curve_fit
def load(pat):
    out = []
    for f in sorted(glob.glob(pat)):
        d = np.array([[float(x) for x in l.split()] for l in open(f) if l.strip() and l[0] not in '#']); out.append({int(r[0]): r for r in d})
    return out
for name, pat, kpz in (('3+1', 'runs/flat3-*.txt', .1845), ('2+1', 'runs/flat2-*.txt', .2414)):
    S = load(pat); T = sorted(set().union(*S)); print(f'\n{name}: {len(S)} seeds. Modern KPZ value {kpz}')
    print('   t seeds  variance  +-seed    skew    slope from t/2 to t (each seed)')
    V, E = {}, {}
    for t in T:
        v = np.array([s[t][3] for s in S if t in s]); V[t] = v.mean(); E[t] = v.std(ddof=1)/len(v)**.5 if len(v) > 1 else np.nan
        sl = [np.log(s[t][3]/s[t//2][3])/np.log(t/(t//2))/2 for s in S if t in s and t//2 in s]
        print(f"{t:4d} {len(v):4d}  {V[t]:9.4f} {E[t]:8.4f}  {np.mean([s[t][4] for s in S if t in s]):6.3f}    " + ' '.join('%.3f' % x for x in sl))
    for t0 in (8, 16, 23, 32):
        r1, r2, rf = [], [], []
        for s in S:
            tt = np.array([t for t in sorted(s) if t >= t0], float); vv = np.array([s[int(t)][3] for t in tt])
            if len(tt) < 5 or tt[-1] < 90: continue
            w = tt**.6                                              # noise grows with the correlation volume; rough weights
            r1.append(np.polyfit(np.log(tt), np.log(vv), 1, w=1/w)[0]/2)
            try: r2.append(curve_fit(lambda t, A, b, B: A*t**(2*b) + B, tt, vv, p0=(.15, kpz, .05), sigma=vv*w, maxfev=20000)[0][1])
            except RuntimeError: pass
            M = np.vstack([tt**(2*kpz), np.ones_like(tt)]).T/(vv*w)[:, None]; c = np.linalg.lstsq(M, 1/w, rcond=None)[0]; rf.append(c)
        f = lambda r: f"{np.mean(r):.4f} +- {np.std(r, ddof=1)/len(r)**.5 if len(r) > 1 else np.nan:.4f}"
        if r1: print(f"  t >= {t0:2d}: power law b = {f(r1)};  with a constant b = {f(r2)};  b fixed at KPZ: A = {f(np.array(rf)[:,0])}, B = {f(np.array(rf)[:,1])}")
