"""Is the inner spread typical or carried by rare sprinklings? Columns of s_d_T: 7 = inner variance, 8 = mean |deviation| (per level, middle third)."""
import sys, os, numpy as np
R = sys.argv[1]; rng = np.random.default_rng(2)
for d in (1, 2, 3):
    prev = None
    for T in (8, 16, 32, 64, 128, 256, 512, 4096):
        p = f"{R}/s_{d}_{T}"
        if not os.path.exists(p): continue
        a = np.array([l.split() for l in open(p) if len(l.split()) == 10], float)
        if len(a) < 100: continue
        v = np.sort(a[:, 7])[::-1]; n = len(v)
        q = lambda a: np.array([a[:, 7].mean()**.5, np.sqrt(a[:, 7]).mean(), a[:, 8].mean(), np.median(np.sqrt(a[:, 7]))])
        x = q(a); e = np.std([q(a[rng.integers(0, n, n)]) for _ in range(300)], axis=0)
        s = f"{d}+1 T={T:4d} n={n}: rms {x[0]:.3f}({e[0]:.3f})  mean of per-sprinkling rms {x[1]:.3f}  mean|dev| {x[2]:.3f}({e[2]:.3f})  median {x[3]:.3f}({e[3]:.3f}) | share of the variance from the widest 5%: {v[:n//20].sum()/v.sum():.2f}"
        if prev: s += "  local exponents " + " ".join(f"{np.log(x[i]/prev[1][i])/np.log(T/prev[0]):.2f}({np.hypot(e[i]/x[i], prev[2][i]/prev[1][i])/np.log(T/prev[0]):.2f})" for i in (0, 2, 3))
        print(s); prev = (T, x, e)
