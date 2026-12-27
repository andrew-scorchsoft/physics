"""Referee analysis. Usage: analyse.py DIR. Reads s_d_T (per-sprinkling) and p_d_T (binned profile)."""
import sys, os, numpy as np
rng = np.random.default_rng(1); R = sys.argv[1]
def boot(f, a, n=400):
    v = [f(a[rng.integers(0, len(a), len(a))]) for _ in range(n)]
    return np.std(v, axis=0)
def skew(x): x = x - x.mean(); return (x**3).mean() / (x**2).mean()**1.5
def kurt(x): x = x - x.mean(); return (x**4).mean() / (x**2).mean()**2 - 3
XI = {1: 2/3, 2: .6206, 3: .5923}; BE = {1: 1/3, 2: .2408, 3: .1845}
for d in (1, 2, 3):
    S = {}
    for T in (8, 16, 32, 48, 64, 128, 256, 512, 4096):
        p = f"{R}/s_{d}_{T}"
        if os.path.exists(p):
            a = np.array([l.split() for l in open(p) if len(l.split()) == 10], float)
            if len(a) > 20: S[T] = a
    print(f"\n==== {d}+1:  T n | L/T err | sd(L) err | skew err | kurt err")
    for T, a in S.items():
        L = a[:, 0]
        print(f"{T:4d} {len(L):5d} | {L.mean()/T:.5f} {L.std()/len(L)**.5/T:.5f} | {L.std():.4f} {boot(np.std, L):.4f} | {skew(L):+.3f} {boot(skew, L):.3f} | {kurt(L):+.3f} {boot(kurt, L):.3f}")
    names = ["mean r mid", "mean r all", "rms total (levels)", "rms centre", "rms inner", "mean|dev| inner", "pts/level"]
    def q(a): return np.array([a[:, 2].mean(), a[:, 3].mean(), a[:, 5].mean()**.5, a[:, 6].mean()**.5, a[:, 7].mean()**.5, a[:, 8].mean(), a[:, 9].mean()])
    V = {T: (q(a), boot(q, a)) for T, a in S.items()}
    print("widths:", *names, sep=" | ")
    for T in S: print(f"{T:4d} " + " | ".join(f"{x:.4f}({e:.4f})" for x, e in zip(*V[T])))
    Ts = list(S); print("local exponents")
    for A, B in zip(Ts, Ts[1:]):
        l = np.log(B/A); (x, e), (y, f) = V[A], V[B]
        print(f"{A:3d}-{B:3d} " + " | ".join(f"{np.log(v/u)/l:.3f}({np.hypot(g/u, h/v)/l:.3f})" for u, g, v, h in zip(x, e, y, f)), end="")
        La, Lb = S[A][:, 0], S[B][:, 0]
        print(f" || beta {np.log(Lb.std()/La.std())/l:.3f}({np.hypot(boot(np.std, La)/La.std(), boot(np.std, Lb)/Lb.std())/l:.3f})")
    if len(Ts) > 3:
        for T0 in Ts[:-2]:
            t = np.array([T for T in Ts if T >= T0], float); m = np.array([S[int(T)][:, 0].mean()/T for T in t]); e = np.array([S[int(T)][:, 0].std()/len(S[int(T)])**.5/T for T in t])
            out = []
            for extra in (0, 1):   # L/T = v + c T^(beta-1) [+ b/T]
                X = np.vstack([np.ones_like(t), t**(BE[d]-1)] + ([1/t] if extra else [])).T
                if len(t) <= X.shape[1]: continue
                C = np.linalg.inv((X/e[:, None]).T @ (X/e[:, None])); c = C @ (X.T @ (m/e**2)); out.append(f"v={c[0]:.4f}({C[0,0]**.5:.4f}) chi2={(((m-X@c)/e)**2).sum():.1f}/{len(t)-X.shape[1]}")
            print(f"limit fit T>={T0}:", *out, sep="  ")
    print("profile p from <r^2> ~ [s(1-s)]^(2p), and centre only; bins with .05<s<.95 / .1<s<.9 ; edge exponent from s<.15")
    for T in Ts:
        P = np.loadtxt(f"{R}/p_{d}_{T}") if os.path.exists(f"{R}/p_{d}_{T}") else None
        if P is None: continue
        P = (P + np.column_stack([P[::-1, 0]*0, P[::-1, 1:]])); s = P[:30, 0]; P = P[:30]; r = []
        for lo in (.05, .1):
            for c in (1, 2):
                k = (s > lo) & (s*T > 3); r.append(np.polyfit(np.log(s[k]*(1-s[k])), np.log(P[k, c]/P[k, 4]), 1)[0]/2)
        k = (s < .15) & (s*T > 5); ed = np.polyfit(np.log(s[k]), np.log(P[k, 1]/P[k, 4]), 1)[0]/2 if k.sum() > 2 else np.nan
        print(f"{T:4d}  total {r[0]:.3f} centre {r[1]:.3f} | total {r[2]:.3f} centre {r[3]:.3f} | edge {ed:.3f}")
