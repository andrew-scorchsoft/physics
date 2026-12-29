"""Referee's own checks for REFERENCE.md. See REVIEW6.md. Imports nothing from reference.py.
Run: OPENBLAS_NUM_THREADS=1 python review6.py   (about a minute)"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import itertools, warnings
import numpy as np, cvxpy as cp
from scipy.optimize import minimize, brentq
warnings.filterwarnings("ignore")
rng = np.random.default_rng(6)

def phi(r, d):
    if r == 1: return 0.0                      # the note's formula would give d here
    return 1.0 if d >= 1/r else 1 - (np.sqrt(1-d) - np.sqrt((r-1)*d))**2
def price(r, G): return brentq(lambda d: phi(r, d) - G, 0, 1/r)
def solve(pr):
    pr.solve(solver="CLARABEL"); return pr.value if pr.status.startswith("optimal") else np.nan

print("1. Theorem A against exact optima: any charge-conserving joint measurement, by SDP")
# In sector t, value i carries two S states sigma_i^0, sigma_i^1 with overlap u_i, and reference weight p[t-i].
# Those 2r vectors span everything that matters, so this is the optimum over all E_gk commuting with A's charge.
def best_gap(c0, c1, u, p, delta, audit=(0, 1)):
    M, R = len(c0), len(p); G = 0; cons = []; err = [0, 0]
    for t in range(M + R - 1):
        W = [i for i in range(M) if 0 <= t-i < R]; n = 2*len(W)
        v = np.zeros((2, len(W), n), complex)
        for a, i in enumerate(W):
            s = np.sqrt(p[t-i])
            v[0, a, 2*a] = c0[i]*s
            v[1, a, 2*a] = c1[i]*s*u[i]; v[1, a, 2*a+1] = c1[i]*s*np.sqrt(max(0, 1-abs(u[i])**2))
        E = [[cp.Variable((n, n), hermitian=True) for _ in W] for g in (0, 1)]
        cons += [X >> 0 for row in E for X in row] + [sum(X for row in E for X in row) == np.eye(n)]
        tot = [sum(E[1]), sum(E[1])]
        for x, sgn in ((0, -1), (1, 1)):
            V = v[x].sum(0); G = G + sgn*cp.real(cp.trace(tot[x] @ np.outer(V, V.conj())))
            for a in range(len(W)):
                P = np.outer(v[x, a], v[x, a].conj())
                err[x] = err[x] + sum(cp.real(cp.trace(E[g][k] @ P)) for g in (0, 1) for k in range(len(W)) if k != a)
    return solve(cp.Problem(cp.Maximize(G), cons + [err[x] <= delta for x in audit if not isinstance(err[x], int)]))
def drec(c0, c1, u):
    s = 0
    for a, b, w in zip(abs(c0)**2, abs(c1)**2, u):
        A = np.diag([a, 0]).astype(complex); q = np.array([w, np.sqrt(max(0, 1-abs(w)**2))]); s += abs(np.linalg.eigvalsh(A - b*np.outer(q, q.conj()))).sum()
    return s/2
worst = {"phase": 9, "general": 9, "one-sided audit": 9}; near = []
for n in range(48):
    M, R = rng.integers(2, 5), rng.integers(1 if n < 6 else 2, 4); d = rng.choice([.01, .05, .12, .25]); r = min(M, R)
    c0 = np.sqrt(rng.dirichlet(np.ones(M))); p = rng.dirichlet(np.ones(R)*3)
    if n % 2 == 0:
        u = np.exp(2j*np.pi*rng.random(M)) if n % 4 else rng.choice([-1., 1.], M)
        g = best_gap(c0, c0, u, p, d); worst["phase"] = min(worst["phase"], phi(r, d) - g)
        if r > 1: near.append(g/phi(r, d))
    else:
        c1 = np.sqrt(np.clip(c0**2*np.exp(.3*rng.normal(size=M)), 0, 1)); c1 /= np.linalg.norm(c1)
        u = np.exp(2j*np.pi*rng.random(M))*np.cos(rng.choice([0, .2, .5])*rng.random(M)); D = drec(c0, c1, u)
        bound = D + (1-D)*phi(r, 2*d/(1-D))
        worst["general"] = min(worst["general"], bound - best_gap(c0, c1, u, p, d))
        worst["one-sided audit"] = min(worst["one-sided audit"], bound - best_gap(c0, c1, u, p, d, (0,)))
print("   least margin bound - optimum:", {k: round(float(v), 6) for k, v in worst.items()}, f"; largest optimum/bound for phases, r>1: {max(near):.3f}")
assert worst["phase"] > -1e-6 and worst["general"] > -1e-6

print("2. Late phase standard. Two-level reference, G=1 test, then the audit is given a phase standard")
def late(M):
    """Keeper space |value, reference level>, reference (|0>+|1>)/sqrt2 of known phase. S and B already read in Fourier."""
    ix = lambda i, r: 2*i+r; K = np.zeros((2, 2*M, 2*M)); q = np.array([i+r for i in range(M) for r in (0, 1)])
    for g, sg in ((0, 1), (1, -1)):
        for t in range(M+1):                   # total charge t is untouched: |t> goes to one fixed state of charge t
            out = ix(t, 0) if t < M else ix(M-1, 1)
            if t < M: K[g, out, ix(t, 0)] = 2**-.5
            if t > 0: K[g, out, ix(t-1, 1)] = sg*2**-.5
    assert np.allclose(sum(k.T @ k for k in K), np.eye(2*M)) and all(np.allclose(k*(q[:, None]-q[None, :]), 0) for k in K)
    lab = np.zeros((M, 2*M))
    for i in range(M): lab[i, [ix(i, 0), ix(i, 1)]] = 2**-.5
    # x flips the sign of odd values; the gap is over total-charge sectors since every K conserves charge
    x0 = lab.sum(0)/M**.5; x1 = (lab*(-1.)**np.arange(M)[:, None]).sum(0)/M**.5
    G = (np.linalg.norm(K[0] @ x0)**2-np.linalg.norm(K[0] @ x1)**2)
    cons = free = np.zeros(M)
    for k in K:
        post = lab @ k.T; w = post**2             # audit A: read total charge, then return t or t-1
        cons = cons + np.array([w[i, q == i].sum() for i in range(M)])
        u, sv, vt = np.linalg.svd(post, full_matrices=False); free = free + np.einsum('ij,ij->i', post, u @ vt)**2
    return G, 1-cons.min(), 1-free.min()
for M in (8, 32, 128):
    G, c, f = late(M); print(f"   M={M}: G={G:.4f}; worst error, charge-conserving audit {c:.4f}, audit with a phase standard {f:.4f}")
    assert abs(c-.5) < 1e-9 and f < .2
print("3. The two message protocols of Theorem B, from amplitudes")
def star(R, d):                                # rebuilt from the text of the note
    N = R-1; X = np.sqrt(d/N); Y = np.sqrt(1-d); c2 = np.r_[2*Y/X-(N-2), np.ones(N)]
    a2 = 2*(c2*Y**2 + X**2*(c2.sum()-c2)); c2 = c2/a2.sum(); a2 = a2/a2.sum(); psi = np.zeros((2, R, R))
    for g in (0, 1):
        s = np.r_[1, -np.ones(N)] if g == 0 else np.ones(R)
        for k in range(R): psi[g, k] = -np.sqrt(c2[k])*X*s*s[k]/np.sqrt(a2); psi[g, k, k] = np.sqrt(c2[k])*Y/np.sqrt(a2[k])
    assert np.allclose(np.einsum('gki,gkj->ij', psi, psi), np.eye(R)); return np.sqrt(a2), psi
def run(M, R, d, levelsA, levelsB, ref, thetas):
    """ref(theta)[r-index, l-index] is the reference amplitude. Returns gap and the two holders' error tables."""
    a, psi = star(R, d); D = list(levelsA); iB = {l: n for n, l in enumerate(levelsB)}; z = (-1.)**np.arange(M)
    FB = np.exp(2j*np.pi*np.outer(np.arange(R), np.arange(R))/R)/np.sqrt(R)
    FS = np.exp(2j*np.pi*np.outer(np.arange(M), np.arange(M))/M)/np.sqrt(M)
    refs = [ref(th) for th in thetas]; P = np.zeros((2, 2)); live = {}
    for tA in range(M + max(D)):
        W = np.array([tA-r for r in D])
        if W.min() < 0 or W.max() >= M: continue
        for tB in range(min(levelsB), M + max(levelsB)):
            L = [iB.get(tB-i) for i in W]
            if None in L: continue
            live[tA, tB] = True
            ph = FS[:, None, W]*FB[None, :, :]             # S outcome, B outcome, position
            for Rf in refs:
                q = Rf[np.arange(R), L]/np.sqrt(M)
                for x in (0, 1):
                    v = q*(z[W] if x else 1)
                    amp = np.einsum('gki,sbi->gksb', psi, ph*v*np.conj(ph)/abs(ph))
                    P[x] += (abs(amp)**2).sum((1, 2, 3))/len(refs)
    errA = np.zeros((M, M)); errB = np.zeros((M, M)); w = abs(refs[0])**2; pk = (psi**2).sum(0)   # pk[k, position]
    for i, j in itertools.product(range(M), repeat=2):
        for n, r in enumerate(D):
            tA = i+r
            if tA-j not in D: continue                     # B's check
            m = D.index(tA-j)
            for l in levelsB:
                if w[n, iB[l]] and (tA, j+l) in live:
                    errA[i, j] += w[n, iB[l]]*(1-pk[n, n]); errB[i, j] += w[n, iB[l]]*(1-pk[m, n])
    return P[0, 0]-P[1, 0], errA, errB
for M, R, d in ((8, 2, .2), (12, 3, .1), (14, 4, .25)):
    a, _ = star(R, d); D = [0]+[2*j+1 for j in range(R-1)]
    G, eA, eB = run(M, R, d, D, D, lambda th: np.diag(a).astype(complex), [0])
    print(f"   (i) M={M} R={R}: G={G:.4f}, formula {(1-(2*R-3)/M)*phi(R,d):.4f}; worst errors {eA.max():.4f} {eB.max():.4f}, target {d}")
    assert abs(G-(1-(2*R-3)/M)*phi(R, d)) < 1e-9 and max(eA.max(), eB.max()) < d+1e-9
def separable(M, R, d, K, Lam, thetas, sense=-1):
    a, _ = star(R, d); draws = list(itertools.combinations(range(1, 2*K, 2), R-1)); G = 0; eA = eB = 0
    for light in draws:
        D = [0]+list(light); lv = np.arange(Lam)
        g, x, y = run(M, R, d, D, list(lv), lambda th: np.outer(a*np.exp(1j*th*np.array(D)), np.exp(sense*1j*th*lv))/np.sqrt(Lam), thetas)
        G += g/len(draws); eA = eA+x/len(draws); eB = eB+y/len(draws)
    eq = max(np.diag(eA).max(), np.diag(eB).max()); off = 1-np.eye(M)
    return G, eq, (eA*off).max(), (eB*off).max()
for M, R, d, K, Lam in ((24, 2, .5, 4, 24), (40, 2, .2, 6, 40), (30, 3, .3, 5, 30), (48, 3, .1, 6, 40)):
    G, eq, uA, uB = separable(M, R, d, K, Lam, rng.random(2)*6.28)
    lo = (1-2*K/M-2*K/Lam)*phi(R, d); cap = (R-1)/(K-1)
    print(f"   (ii) M={M} R={R} K={K} L={Lam}: G={G:.4f} (promised >= {lo:.4f}, limit {phi(R,d):.4f}); equal {eq:.4f} (target {d}); unequal A {uA:.4f} B {uB:.4f} (promised <= {cap:.4f})")
    assert lo-1e-9 <= G <= phi(R, d) and eq <= d+1e-9 and max(uA, uB) <= cap+1e-9
print("   (ii) with both phases turning the same way, M=16 R=2 K=2: G =",
      f"{separable(16, 2, .5, 2, 16, 2*np.pi*np.arange(16)/16, +1)[0]:.4f}, opposite ways {separable(16, 2, .5, 2, 16, 2*np.pi*np.arange(16)/16)[0]:.4f}")

print("4. M=2 closed forms: independent maximisation over weights and misread probabilities")
def m2(R, d):                                  # sector gap sqrt(a(p'-b)) + sqrt(b(p-a)), all concave
    p = cp.Variable(R, nonneg=True); a = cp.Variable(R-1, nonneg=True); b = cp.Variable(R-1, nonneg=True)
    G = sum(cp.geo_mean(cp.hstack([a[t], p[t]-b[t]])) + cp.geo_mean(cp.hstack([b[t], p[t+1]-a[t]])) for t in range(R-1))
    return solve(cp.Problem(cp.Maximize(G), [cp.sum(p) == 1, cp.sum(a) <= d, cp.sum(b) <= d]))
for R, f in ((2, lambda d: np.sqrt(2*d*(1-2*d)) if d < .25 else .5), (3, lambda d: 2*np.sqrt(d*(1-2*d)) if d < .25 else .5**.5)):
    dev = max(abs(m2(R, d)-f(d)) for d in (.01, .05, .1, .2, .24, .3, .5)); print(f"   entangled R={R}: largest difference {dev:.1e}"); assert dev < 1e-5
print("   entangled R=4:", " ".join(f"{m2(4,d):.4f}" for d in (.01, .05, .1, .2, .3, .5)))
best = 0                                       # separable R=2: random product measurements respect 1/4 * 4d(1-d), d = 4 delta
for _ in range(20000):
    p, q = rng.random(2); d = rng.random()*.5; dA = rng.random(6)*.5*rng.random(); dB = rng.random(6)*.5*rng.random(); w = rng.dirichlet(np.ones(6))/4
    g = (w*4*np.sqrt(dA*(1-dA)*dB*(1-dB))).sum(); e = max((w*dA).sum(), (w*dB).sum()); best = max(best, g-4*e*(1-4*e))
print(f"   separable R=2, branch inequality: largest excess over 4 delta (1-4 delta) {best:.1e}"); assert best < 1e-12

print("5. Both references small and separable, long packet")
def test_only(p, q, A, B):
    s = {}
    for (r, x), (l, y) in itertools.product(zip(A, p), zip(B, q)): s.setdefault(l-r, [0, 0])[r % 2] += x*y
    return sum(2*np.sqrt(u*v) for u, v in s.values())
sm = lambda v: np.exp(v-v.max())/np.exp(v-v.max()).sum()
def opt(A, B, starts=2):
    n = len(A); f = lambda v: -test_only(sm(v[:n]), sm(v[n:]), A, B)
    return max(-minimize(f, .5*rng.normal(size=2*n), method="BFGS", options=dict(maxiter=60)).fun for _ in range(starts))
top = []
pats = [(0, a, b) for a, b in itertools.combinations(range(1, 6), 2)]
for A in pats:
    for B in pats: top.append((opt(A, B, 1), A, B))
top.sort(reverse=True); print("   R=3, every pattern with spread up to 5: best G", f"{top[0][0]:.4f}", top[0][1:], "| consecutive", f"{opt((0,1,2),(0,1,2)):.4f}")
def half(q, G0):
    """Given B's weights q (consecutive levels), best A weights and joint measurement: one SDP."""
    R = len(q); p = cp.Variable(R, nonneg=True); cons = [cp.sum(p) == 1]; G = 0; e = 0
    for s in range(-R+1, R):
        r = [i for i in range(R) if 0 <= i+s < R]; n = len(r)
        if n < 2: continue
        z = (-1.)**np.array(r); Z = np.outer(z, z); E = [cp.Variable((n, n), PSD=True) for _ in r]; S = sum(E)
        cons.append(S+cp.multiply(Z, S) == cp.diag(cp.multiply(p[r], q[[i+s for i in r]])))
        G = G+cp.sum(S)-cp.sum(cp.multiply(Z, S)); e = e+2*sum(cp.trace(E[k])-E[k][k, k] for k in range(n))
    v = solve(cp.Problem(cp.Minimize(e), cons+[G >= G0])); return v, (None if p.value is None else np.clip(p.value, 0, 1)/np.clip(p.value, 0, 1).sum())
for R in (4, 6, 8):
    x = np.arange(R)-(R-1)/2; q = sm(-x**2/(R/2.6)**2) if R > 4 else np.array([.1464, .3536, .3536, .1464]); hist = []
    for _ in range(12 if R < 8 else 8):
        v, p = half(q, .9)
        if p is None: break
        hist.append(v); q = p
    print(f"   R={R}: mean error at G=0.9 after alternating optimisation {hist[-1]:.4f} (first {hist[0]:.4f}); bound {price(R,.9):.4f}; ratio {hist[-1]/price(R,.9):.2f}; weights", np.round(q, 3))

print("6. One earlier packet, M=8, setting known, phases unknown but the same")
def blockdist(M, s):
    i, j = np.indices((M, M)).reshape(2, -1); v0 = np.ones(M*M)/M; v1 = v0*s[i]
    mask = (i[:, None]+j[:, None] == i+j); return abs(np.linalg.eigvalsh((np.outer(v0, v0)-np.outer(v1, v1))*mask)).sum()/2
print("   gap", {M: round(blockdist(M, (-1.)**np.arange(M)), 4) for M in (2, 4, 8)})
def pair_price(M, G0):
    G = 0; e = [0]*M; cons = []; z = (-1.)**np.arange(M)
    for T in range(2*M-1):
        W = [i for i in range(M) if 0 <= T-i < M]; n = len(W); Z = np.outer(z[W], z[W])
        if n < 2: continue
        E = [cp.Variable((n, n), PSD=True) for _ in W]; S = sum(E); cons.append(S+cp.multiply(Z, S) == np.eye(n)/M)
        G = G+(cp.sum(S)-cp.sum(cp.multiply(Z, S)))/M
        for a, i in enumerate(W): e[i] = e[i]+2*(sum(X[a, a] for X in E)-E[a][a, a])
    w = cp.Variable(); return solve(cp.Problem(cp.Minimize(w), cons+[G >= G0]+[x <= w for x in e]))
for g in (.5, .9, .95): print(f"   M=8, G={g}: least worst-case error {pair_price(8,g):.4f}; bound {price(8,g):.4f}. The earlier value is T-k, so it is wrong exactly when the new one is")

print("7. Variance form at G=1: least delta*sqrt(V) allowed by the cut at 8 sqrt(V)")
def vd(V):
    N = np.floor(16*np.sqrt(V)); s = (-np.sqrt(N)+np.sqrt(N+3*(N+1)))/(2*(N+1)); return s*s*(1-1/64)*np.sqrt(V)
vals = [vd(V) for V in np.geomspace(1, 1e8, 4000)]; print(f"   between 1/{1/min(vals):.1f} and 1/{1/max(vals):.1f}; the note claims 1/122")
print("done")
