"""Blind numerics for TRADEOFF-BLIND.md. Needs numpy, scipy, cvxpy. Under a minute.
Every check either solves the optimisation independently (SDP) or tries to beat the stated bound."""
import itertools, time
import numpy as np, cvxpy as cp
from scipy.optimize import minimize, minimize_scalar
rng = np.random.default_rng(7)
T0 = time.time()
bad = 0
def ok(name, cond, info=""):
    global bad
    bad += (not cond)
    print(("PASS " if cond else "FAIL ") + name, info, flush=True)

u = lambda G: np.sqrt(1+G)+np.sqrt(1-G)
dcoh = lambda G, M: 1-((M-2+u(G))/M)**2
F = lambda d, n: (4*d*(1-d))**(n/2)

# ---------- Q1: SDP over every joint POVM {E_gk} (instrument followed by best address reading)
def sdp(chi, score, val, labels=None):
    """min audit error subject to sum_{x,g} score[x,g] p(g|x) >= val."""
    d, M = chi.shape; labels = np.arange(M) if labels is None else labels
    J = labels.max()+1; ng = score.shape[1]
    E = [[cp.Variable((M, M), hermitian=True) for _ in range(J)] for _ in range(ng)]
    cons = [e >> 0 for r in E for e in r] + [sum(e for r in E for e in r) == np.eye(M)]
    ret = sum(cp.real(E[g][labels[i]][i, i]) for g in range(ng) for i in range(M))/M
    A = [sum(r) for r in E]
    perf = sum(score[x, g]*cp.real(cp.trace(np.outer(chi[x], chi[x].conj()) @ A[g]))
               for x in range(d) for g in range(ng))
    p = cp.Problem(cp.Maximize(ret), cons+[perf >= val]); p.solve(solver=cp.CLARABEL)
    return 1-p.value
gap = np.array([[-1., 0], [1, 0]])[:, ::-1]          # G = p(1|1)-p(1|0)
def pair(z): z = np.asarray(z, complex); return np.array([np.ones(len(z)), z])/np.sqrt(len(z))
for M in (2, 4, 6):
    z = [1]*(M//2)+[-1]*(M//2)
    for G in (.4, 1.):
        v = sdp(pair(z), gap, G); ok(f"Q1 balanced M={M} G={G}", abs(v-dcoh(G, M)) < 1e-4, f"{v:.5f} {dcoh(G,M):.5f}")
for M in (3, 5):
    z = np.exp(2j*np.pi*np.arange(M)/M)
    v = sdp(pair(z), gap, .8); ok(f"Q1 M={M} root-of-unity phases", abs(v-dcoh(.8, M)) < 1e-4, f"{v:.5f} {dcoh(.8,M):.5f}")
def dnon(G, a, b):                                    # a plus-slots, b minus-slots
    M = a+b; t = np.arcsin(min(1, G/(2*np.sqrt(a*b)/M)))
    f = lambda x: -((np.cos(x)+a-1)**2/a+(np.cos(t-x)+b-1)**2/b)/M
    return 1+minimize_scalar(f, bounds=(0, t), method="bounded", options=dict(xatol=1e-10)).fun
for a, b, G in ((3, 1, .5), (3, 1, .86), (3, 2, .7), (4, 1, .6)):
    v = sdp(pair([1]*a+[-1]*b), gap, G); ok(f"Q1 non-orthogonal {a}+,{b}-  G={G}", abs(v-dnon(G, a, b)) < 1e-4, f"{v:.5f} {dnon(G,a,b):.5f}")
for M, d, S in ((4, 4, .7), (6, 3, .8), (6, 3, .99), (6, 3, 1.)):  # d orthogonal phases, success probability S
    chi = np.array([np.exp(2j*np.pi*x*np.arange(M)/d) for x in range(d)])/np.sqrt(M)
    v = sdp(chi, np.eye(d)/d, S); w = 1-((M-d+np.sqrt(d)*(np.sqrt(S)+np.sqrt((d-1)*(1-S))))/M)**2
    S1 = S-1e-6       # the law has infinite slope at S=1, so allow the solver's 1e-6 feasibility tolerance in S
    lo = 1-((M-d+np.sqrt(d)*(np.sqrt(S1)+np.sqrt((d-1)*(1-S1))))/M)**2
    ok(f"Q1 {d} phases M={M} S={S}", lo-1e-4 < v < w+1e-4, f"{v:.5f} {w:.5f}")
lab = np.array([0, 0, 1, 1, 2, 2, 3, 3])[:8]           # blocks of two, sign constant in block
z = np.array([1, 1, 1, 1, -1, -1, -1, -1]); v = sdp(pair(z), gap, .9, lab)
ok("Q1 coarse audit, sign constant in block", abs(v-dcoh(.9, 4)/2) < 1e-4, f"{v:.5f} {dcoh(.9,4)/2:.5f}")
v = sdp(pair([1, -1, 1, -1]), gap, 1., np.array([0, 0, 1, 1])); ok("Q1 coarse audit, sign balanced in block", v < 1e-4, f"{v:.1e}")

# ---------- Q2, address-blind transcript: attack the per-branch bound 1-X <= envelope
def attack(M, n, lam, trials=6):
    dims = [1]+[M]*n
    def unpack(x):
        out = []; p = 0
        for d in dims:
            k = d*M; out.append((x[p:p+k]+1j*x[p+k:p+2*k]).reshape(d, M)); p += 2*k
        return out
    I = np.eye(M)
    def f(x):
        A = unpack(x); nr = [np.sqrt((abs(a)**2).sum(0)) for a in A]; U = [a/r for a, r in zip(A, nr)]
        Gm = [w.conj().T@w for w in U]; X = np.prod(Gm, axis=0).sum().real/M
        e = np.mean([1-(abs(w)**2*I).sum()/M for w in U[1:]]); gr = []
        for j, w in enumerate(U):
            Q = np.prod([g for k, g in enumerate(Gm) if k != j], axis=0); g = 2*(w@Q.T)/M
            if j: g = g-2*lam*w*I/(n*M)
            g = (g-w*np.real((w.conj()*g).sum(0)))/nr[j]; gr += [g.real.ravel(), g.imag.ravel()]
        return X+lam*e, np.concatenate(gr)
    best = 9
    for _ in range(trials):
        A = unpack(rng.normal(size=2*sum(d*M for d in dims))*rng.choice([.1, .3, 1]))
        if rng.random() < .7: A = [a+I if j else a for j, a in enumerate(A)]
        x = np.concatenate([q for a in A for q in (a.real.ravel(), a.imag.ravel())])
        best = min(best, minimize(f, x, jac=True, method="L-BFGS-B", options=dict(maxiter=600)).fun)
    return 1-best
grid = np.linspace(0, .5, 20001)
for n in (2, 3):
    for M in (2, 3, 4):
        for lam in (1., 2., 2.4):
            v, w = attack(M, n, lam), (F(grid, n)-lam*grid).max()
            ok(f"Q2 blind n={n} M={M} slope {lam}", v <= w+1e-6, f"found {v:.5f} pair-swap {w:.5f}")

# LOCC pair-swap protocol, M=4, two and three holders: G and both errors, by explicit Kraus operators
def pairswap(M, n, a):
    P = np.kron(np.array([[0, 1], [1, 0]]), np.eye(M//2)); z = np.array([1]*(M//2)+[-1]*(M//2))
    K = [(np.cos(a)*np.eye(M)+s*np.sin(a)*P)/np.sqrt(2) for s in (1, -1)]; KS = [(np.eye(M)+s*P)/2 for s in (1, -1)]
    G = 0
    for m in itertools.product((0, 1), repeat=n+1):
        E = KS[m[0]].T@KS[m[0]]
        for q in m[1:]: E = E*(K[q].T@K[q])
        s = (-1)**sum(m); G += .5*s*(np.ones(M)@E@np.ones(M)-z@E@z)/M
    return G, np.sin(a)**2
for n in (1, 2, 3):
    G, d = pairswap(4, n, .3); ok(f"Q2 pair-swap LOCC n={n}", abs(G-F(d, n)) < 1e-12)
# per-branch inequalities with uneven slots: X/q >= 2W(1-2e)-W^2 for 1/2<=W<=1, and X/q >= 1-2(1+R)e under a leak R
worst = [9, 9]
for t in range(40000):
    M = 4; leak = t % 2; s = np.exp(leak*rng.normal(size=M)*rng.choice([.1, 1])+2j*np.pi*rng.random(M)); h = []
    for j in range(2):
        v = np.eye(M)+rng.choice([.05, .2, .6, 3], size=M)*(rng.normal(size=(M, M))+1j*rng.normal(size=(M, M))); h.append(v/np.linalg.norm(v, axis=0))
    p = abs(s)**2; E = np.outer(s.conj(), s)*(h[0].conj().T@h[0])*(h[1].conj().T@h[1]); X = E.sum().real/p.sum()
    e = np.mean([1-(p*abs(np.diag(v))**2).sum()/p.sum() for v in h]); R = np.sqrt(p.max()/p.min()); W = np.clip(1-2*e, .5, 1)
    worst[leak] = min(worst[leak], X-(1-2*(1+R)*e) if leak else X-(2*W*(1-2*e)-W*W))
ok("Q2 blind per-branch inequality, uneven slots", worst[0] > -1e-12, f"margin {worst[0]:.1e}")
ok("Q2 bounded-leak inequality", worst[1] > -1e-12, f"margin {worst[1]:.1e}")
# repair allowed: all holders Fourier-measured, S alone does the coherent POVM; so SDP value for the code applies.

# ---------- original-latch audit
def f2(x):                                            # M=2 per-holder inequality, unequal norms
    a = (x[:2]+1j*x[2:4]); b = (x[4:6]+1j*x[6:8]); sa, sb = np.linalg.norm(a)**2, np.linalg.norm(b)**2
    q = (sa+sb)/2; d = (abs(a[1])**2+abs(b[0])**2)/(2*q)
    return 2*np.sqrt(d*(1-d))-abs(np.vdot(a, b))/q
ok("orig M=2 per-holder inequality", min(min(f2(rng.normal(size=8)*np.exp(rng.normal(size=8))) for _ in range(20000)),
   min(minimize(f2, rng.normal(size=8), method="Nelder-Mead").fun for _ in range(10))) > -1e-9)
def psis(M, G):
    z = np.array([1]*(M//2)+[-1]*(M//2)); f = [np.ones(M)/np.sqrt(M), z/np.sqrt(M)]; a, b = np.sqrt(1+G), np.sqrt(1-G)
    out = []
    for g in (0, 1):
        w = (a, b) if g == 0 else (b, a)
        for k in range(M):
            out.append((g, k, (np.eye(M)[k]+sum((w[x]-1)*f[x]*f[x][k] for x in (0, 1)))/np.sqrt(2)))
    return f, out
def spike(M, n, G):
    f, P = psis(M, G); B = np.array([abs(v)**(2/n) for _, _, v in P]); ks = np.array([k for _, k, _ in P]); w = 0; off = 0
    for c in itertools.product(range(M), repeat=n):
        q = np.prod(B[:, list(c)], axis=1)
        if len(set(c)) > 1: off = max(off, q.sum())
        w = max(w, max(q[ks != cj].sum() for cj in c))
    g = .5*sum((2*gg-1)*((v@f[1])**2-(v@f[0])**2) for gg, _, v in P)
    return g, w, off
def dworst(G, M): t = (np.sqrt(1+G)-np.sqrt(1-G))/M; c = (2-u(G))/M; return t*(1+(M-3)*c)
for M in (2, 4, 8, 16, 32):
    for G in (.1, 1.):
        g, w, off = spike(M, 2, G); ok(f"orig separable spike n=2 M={M} G={G}", abs(g-G) < 1e-10 and off <= 1+1e-12 and abs(w-dworst(G, M)) < 1e-10,
            f"worst error {w:.5f}  G/error {G/w:.2f}  (pair-swap needs {(1-np.sqrt(1-G))/2:.5f}, coherent {dcoh(G,M):.5f})")
for M in (4, 8, 16):
    g, w, off = spike(M, 3, 1.); ok(f"orig separable spike n=3 M={M} G=1", abs(g-1) < 1e-10 and off <= 1, f"worst error {w:.4f}  times M^(2/3) {w*M**(2/3):.2f}")
M = 4; f, P = psis(M, 1.); Tot = np.zeros((16, 16), complex)     # explicit completeness on two latches
for ph in itertools.product((1, 1j, -1, -1j), repeat=M):
    ph = np.array(ph)
    for _, _, v in P:
        w = np.kron(np.sqrt(abs(v))*np.sign(v)*ph, np.sqrt(abs(v))*ph.conj()); Tot += np.outer(w, w.conj())/4**M
D = np.eye(16)-Tot; ok("orig spike: remainder is a non-negative diagonal", abs(D-np.diag(np.diag(D))).max() < 1e-12 and np.diag(D).real.min() > -1e-12,
   f"min diag {np.diag(D).real.min():.3f}")

# ---------- Q3
for M, v in ((4, .3), (6, .8), (6, -.1)):
    Gm = (1-v)*np.eye(M)+v; z = np.array([1]*(M//2)+[-1]*(M//2))
    G = .5*abs(np.linalg.eigvalsh((Gm-np.outer(z, z)*Gm)/M)).sum(); ok(f"Q3 M={M} v={v}", abs(G-abs(v)) < 1e-12)
m = 9
for _ in range(3000):
    M = 6; V = np.eye(M)+rng.choice([.05, .3, 1])*(rng.normal(size=(M, M))+1j*rng.normal(size=(M, M))); V /= np.linalg.norm(V, axis=0)
    B = (V.conj().T@V)[:3, 3:]; d = 1-np.mean(abs(np.diag(V))**2); m = min(m, 2*np.sqrt(min(d, .5)*(1-min(d, .5)))-2/M*np.linalg.svd(B)[1].sum())
ok("Q3 general untouched bound 2sqrt(d(1-d))", m > -1e-12, f"margin {m:.1e}")

# ---------- Q4: rank-K shared entanglement, attack X >= (1-2e-sqrt(Ke))^2
def ent(M, K, lam):
    def f(x):
        a = (x[0]+1j*x[1]); b = (x[2]+1j*x[3]); R = np.einsum("ilk,ilm->ikm", a, b); R /= np.linalg.norm(R, axis=(1, 2))[:, None, None]
        e = np.mean([1-.5*(np.sum(abs(R[i, i])**2)+np.sum(abs(R[i, :, i])**2)) for i in range(M)])
        return np.linalg.norm(R.sum(0))**2/M+lam*e
    best = 9
    for _ in range(2):
        x0 = rng.normal(size=(4, M, K, M))*.2
        for i in range(M): x0[0, i, 0, i] += 1; x0[2, i, 0, i] += 1
        best = min(best, minimize(lambda y: f(y.reshape(4, M, K, M)), x0.ravel(), method="L-BFGS-B", options=dict(maxiter=80, maxfun=20000)).fun)
    return 1-best
for K in (1, 2, 3):
    e = np.linspace(0, .5, 5001); s = 2*e+(np.sqrt(K*e) if K > 1 else 0); w = (1-np.clip(1-s, 0, 1)**2-2*e).max()
    v = ent(3, K, 2.); ok(f"Q4 M=3 rank K={K}", v <= w+1e-6, f"found {v:.4f} bound {w:.4f}")
print("failures:", bad, " time %.0f s" % (time.time()-T0))
