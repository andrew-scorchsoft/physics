"""Reads output of web.c (folder given as argument) and prints means, scatters and fitted powers of R."""
import sys, glob, re, os
import numpy as np
from math import pi, gamma
B = lambda d: pi**(d/2)/gamma(d/2+1)
f = sys.argv[1]
def sd(x): return x.std(ddof=1), x.std(ddof=1)*np.sqrt(((x-x.mean())**4).mean()/x.var()**2-1)/2/np.sqrt(len(x))
def fit(R, y, e):
    R, y, e = map(np.array, (R, y, e)); w = y/e; X = np.stack([np.log(R), np.ones(len(R))], 1)
    C = np.linalg.inv((X*w[:, None]**2).T@X); b = C@((X*w[:, None]**2).T@np.log(y)); return "%.2f+-%.2f" % (b[0], C[0, 0]**.5)
for D in (2, 3, 4):
    rows = []
    for p in glob.glob(f"{f}/c{D}_*.txt"):
        a = np.genfromtxt(p, invalid_raise=False)
        if a.ndim == 2 and len(a) > 50: rows.append((float(re.findall(r"_(.*)\.txt", p)[0]), a))
    rows.sort(key=lambda z: z[0]); T = {}
    for R, a in rows:
        A = (D-1)*B(D-1)*R**(D-2); V = 2*B(D-1)*R**D/D
        sL, eL = sd(a[:, 1]); mL = a[:, 1].mean(); sM, eM = sd(a[:, 2].astype(float)); mM = a[:, 2].mean()
        out = f"D={D} R={R:g} V={V:.0f} A={A:.4g} runs={len(a)} | chain mean {mL:.2f} sd {sL:.3f}({eL:.3f})  sd(A)={(D-2)*A*sL/mL:.3f} | maximal mean {mM:.2f} mean/A {mM/A:.3f} sd {sM:.3f}({eM:.3f}) sd/sqrt(mean) {sM/mM**.5:.3f} sd(A)={A*sM/mM:.3f} | gap mean*D*V/R {a[:,3].mean()*D*V/R:.3f}"
        T.setdefault('chain sd', []).append((R, sL, eL)); T.setdefault('maximal mean', []).append((R, mM, sM/len(a)**.5)); T.setdefault('maximal sd', []).append((R, sM, eM))
        S = a[:, 4]
        if not np.isnan(S).any():
            sS, eS = sd(S); T.setdefault('action sd', []).append((R, sS, eS)); out += f" | action mean {S.mean():.2f}({sS/len(a)**.5:.2f}) mean/A {S.mean()/A:.3f} sd {sS:.1f}({eS:.1f})"
        print(out)
    for k, t in T.items(): print(f"   D={D} {k}: power of R, all sizes {fit(*zip(*t))}; largest three {fit(*zip(*t[-3:]))}")
rows = []
for p in glob.glob(f"{f}/m3_*.txt"):
    a = np.loadtxt(p, ndmin=1)
    if len(a) > 50: rows.append((float(re.findall(r"_(.*)\.txt", p)[0]), a))
rows.sort(key=lambda z: z[0]); t = []
for R, a in rows:
    s, e = sd(a); A = 2*pi*R; t.append((R, s, e)); print(f"molecules D=3 R={R:g} runs={len(a)} mean/A {a.mean()/A:.3f} sd {s:.2f}({e:.2f}) var/mean {s*s/a.mean():.2f} sd(A)={A*s/a.mean():.3f}")
if len(t) > 2: print("   molecules sd: power of R", fit(*zip(*t)))
