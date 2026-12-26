"""Own counterexample to the 'large-scale distance' reading of Claim B.
Network H: one frame-grid F (tick link = proper time 2), plus for each frame j of M_n's tree a bundle of parallel
straight worldlines in direction u_j, ticking every proper time 2.  Bundle j has spacing l_j = 5 sqrt(j+1), so the
total density sum_j l_j^-3 / (2 gamma_j) stays finite however many frames are used.  Each tick has one extra link from an F
vertex in its past and one to an F vertex in its future.  Mean valence and event density are finite.
Here we build explicit forward paths Q -> U and count time-like links.  Reverse triangle inequality: no path can beat
(proper time)/2, so ratio = count/(T/2) is a lower bound on (longest path)/(proper time) and can't pass 1.
"""
import numpy as np, itertools, sys
from scipy.optimize import linprog
from grids import *
rng = np.random.default_rng(2)
Bf = {d: np.array([[float(x) for x in r] for r in boost(d)]) for d in DIRS}
def frames(n):
    lay = [(None, np.eye(4))]; out = [lay[0][1][:, 3]]
    for k in range(n):
        lay = [(d, M @ Bf[d]) for d0, M in lay for d in DIRS if d0 is None or d != inv(d0)]
        out += [M[:, 3] for _, M in lay]
    return np.array(out)
E4 = np.array([0, 0, 0, 1.])
def future_vertex(p):
    x = np.rint(p[:3]); t = np.ceil(p[3] + np.linalg.norm(x - p[:3]) + 1e-6)
    t += (x.sum() + t) % 2; return np.append(x, t)
def past_vertex(p):
    x = np.rint(p[:3]); t = np.floor(p[3] - np.linalg.norm(x - p[:3]) - 1e-6)
    t -= (x.sum() + t) % 2; return np.append(x, t)
def causal(a, b):
    d = b - a; assert d[3] > 0 and d[3] ** 2 - d[:3] @ d[:3] > -1e-3, (a, b)
def F_reach(f, g):  # F vertex g reachable from F vertex f by forward light-like links (time to spare is spent zig-zagging)
    return g[3] - f[3] >= np.abs(g[:3] - f[:3]).sum()
def board(f, u, l, off):
    """earliest-ish tick of the bundle (direction u, spacing l) reachable from F vertex f"""
    v = u[:3] / u[3]; g = u[3]
    k0 = np.rint((f[:3] - v * f[3] - off) / l)
    best = None
    for K in itertools.product(range(-4, 5), repeat=3):
        o = off + l * (k0 + np.array(K))
        d = o + v * f[3] - f[:3]                       # line at time f_t, relative to f
        m = np.arange(0, 60 * l / g + 40); s = 2 * g * m
        ok = s - 6 >= np.abs(d + np.outer(s, v)).sum(1)
        if ok.any():
            i = int(np.argmax(ok)); t = f[3] + s[i]
            if best is None or t < best[0]: best = (t, o)
    n = np.ceil(best[0] / (2 * g)); p = np.append(best[1], 0) + 2 * n * u
    while not F_reach(f, past_vertex(p)): p = p + 2 * u
    causal(past_vertex(p), p); return p
def path(U, fr, ls, offs):
    """U: target F vertex; returns number of time-like links on a valid forward path from O to U"""
    T = np.sqrt(U[3] ** 2 - U[:3] @ U[:3])
    for buf in 50. * 1.5 ** np.arange(40):
        pos = np.zeros(4); cnt = 0; ok = True
        tgt = U - buf * E4
        sol = linprog(-np.ones(len(fr)), A_eq=fr.T, b_eq=tgt / T, bounds=(0, None), method="highs")
        if sol.status: continue
        use = [j for j in np.argsort(-sol.x) if sol.x[j] > 1e-9]
        for q, j in enumerate(use):
            p = board(pos, fr[j], ls[j], offs[j])
            A = np.array([fr[i] for i in use[q:]]).T
            a = np.linalg.lstsq(A, tgt - p, rcond=None)[0][0]
            if a <= 0: ok = False; break
            m = int(a // 2); p2 = p + 2 * m * fr[j]; pos = future_vertex(p2); causal(p2, pos); cnt += m
        if not ok: continue
        d = U - pos; spare = d[3] - np.abs(d[:3]).sum()
        if spare < 0: continue
        return cnt + int(spare // 2), T
    return None
print("n frames  T     mean ratio  worst ratio  best possible with these frames (T->inf), worst (0 = no path found)   [12 random velocities, rapidity<=1.5]")
targets = []
for _ in range(12):
    w = rng.normal(size=3); w /= np.linalg.norm(w); h = 1.5 * rng.random() ** (1 / 3)
    targets.append(np.append(np.sinh(h) * w, np.cosh(h)))
for n in (0, 2, 3, 4, 5):
    fr = frames(n); ls = 5 * np.sqrt(np.arange(len(fr)) + 1); offs = rng.random((len(fr), 3)) * ls[:, None]
    lp = [linprog(-np.ones(len(fr)), A_eq=fr.T, b_eq=u, bounds=(0, None)) for u in targets]
    lim = [max(0, u[3] - np.abs(u[:3]).sum()) if n == 0 else (0 if q.status else -q.fun) for u, q in zip(targets, lp)]
    for T in (1e3, 1e4, 1e5, 1e6):
        res = []
        for u in targets:
            U = future_vertex(T * u)
            if n == 0:
                TT = np.sqrt(U[3] ** 2 - U[:3] @ U[:3]); res.append(max(0, U[3] - np.abs(U[:3]).sum()) // 2 / (TT / 2)); continue
            r = path(U, fr, ls, offs); res.append(r[0] / (r[1] / 2) if r else 0)
        print(n, len(fr), f"{T:.0e}", round(np.mean(res), 5), round(min(res), 5), round(min(lim), 5), flush=True)
