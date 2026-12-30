"""D269 - 29 December 2026 - Claude Code agent, sign-and-fingerprint solver.  Free photons on an equal-step lattice.
A. Count quadratic gauge-invariant terms F F p^(2n) allowed by hypercubic symmetry (with reflections), on shell,
   and see whether any splits the two polarisations.  Contrast: an ordinary cubic lattice in continuous time.
B. Wilson plaquette action: exact dispersion, both polarisations.
C. Search for a positive gauge action (N>=0, V>=0 for all momenta) whose photon is faster than light.
"""
import itertools, numpy as np
from scipy.optimize import linprog
rng = np.random.default_rng(2)

def pattern(ix, cubic):
    if any(ix.count(x) % 2 for x in set(ix)): return None
    lab = {}; out = []
    for x in ix:
        if cubic and x == 0: out.append('t'); continue
        out.append(lab.setdefault(x, len(lab)))
    return tuple(out)

def onshell(npow, cubic, samples=40):
    groups = {}
    for ix in itertools.product(range(4), repeat=4+npow):
        if ix[0] == ix[1] or ix[2] == ix[3]: continue
        p = pattern(ix, cubic)
        if p is not None: groups.setdefault(p, []).append(ix)
    groups = {k: np.array(v) for k, v in groups.items()}
    rows = []; tl = []
    for _ in range(samples):
        n = rng.normal(size=3); n /= np.linalg.norm(n)
        e1 = np.cross(n, rng.normal(size=3)); e1 /= np.linalg.norm(e1); e2 = np.cross(n, e1)
        P = np.array([1j, *n]); F = [np.outer(P, [0, *e])-np.outer([0, *e], P) for e in (e1, e2)]
        r = []
        for idx in groups.values():
            q = np.prod(P[idx[:, 4:]], axis=1)
            M = [[(F[a][idx[:,0],idx[:,1]]*F[b][idx[:,2],idx[:,3]]*q).sum() for b in (0,1)] for a in (0,1)]
            M = np.array(M); r.append([M[0,0]+M[1,1], M[0,0]-M[1,1], M[0,1]+M[1,0]])
        r = np.array(r); rows += [r[:,0], r[:,1], r[:,2]]; tl += [r[:,1], r[:,2]]
    rk = lambda X: np.linalg.matrix_rank(np.array(X), tol=1e-8)
    return len(groups), rk(rows), rk(tl)
print("terms F F p^m:            index patterns, independent on shell, of which polarisation-splitting")
for cubic in (0, 1):
    for m in (0, 2, 4):
        print("cubic lattice, cont. time" if cubic else "equal steps, four axes   ", f"m={m}", onshell(m, cubic))

def Kij(k3, u, c, d, g, h):
    """quadratic form in the gauge A_0=0; linear in the couplings and in u"""
    s = 2*np.sin(np.array([0, *k3])/2); s[0] = np.sqrt(u); U = s**2
    f = lambda m, n: np.eye(4)[n]*s[m]-np.eye(4)[m]*s[n]
    K = np.zeros((4, 4))
    for m, n in itertools.combinations(range(4), 2):
        a, b = [x for x in range(4) if x not in (m, n)]
        K += np.outer(f(m,n), f(m,n))*(1-c*(U[a]+U[b])+d*U[a]*U[b])
    for m in range(4):
        for n, r in itertools.permutations([x for x in range(4) if x != m], 2):
            q = 6-m-n-r
            K += np.outer(f(m,n), f(m,r))*s[n]*s[r]*(g+h*U[q])
    return ((K+K.T)/2)[1:, 1:]
def NV(k, th): V = Kij(k, 0., *th); return Kij(k, 1., *th)-V, V
k = np.array([.3, 1.1, 2.]); th = (.1, .02, -.01, .003); N, V = NV(k, th)
print("K linear in u:", np.abs(Kij(k, 3.7, *th)-3.7*N-V).max())
w = [np.linalg.eigvals(np.linalg.solve(*NV(k, (0,0,0,0)))).real for k in rng.uniform(-3, 3, (50, 3))]
print("B. Wilson action: photon levels minus sum of 4sin^2(k/2):", end=" ")
ks = rng.uniform(-3, 3, (50, 3)); dev = 0
for k in ks:
    N, V = NV(k, (0,0,0,0)); ev = np.sort(np.linalg.eigvals(np.linalg.solve(N, V)).real); t = (4*np.sin(k/2)**2).sum()
    dev = max(dev, abs(ev[1:]-t).max())
print(f"{dev:.1e} (both polarisations)")

# C: maximise gamma = 2c-2g (on axis: 4sinh^2(E/2) = v + gamma v^2) with N>=0, V>=0
E4 = np.eye(4); grid = list(itertools.product(np.linspace(0, np.pi, 9), repeat=3))
parts = {}
for k in grid:
    n0, v0 = NV(k, np.zeros(4)); parts[k] = (n0, v0, [NV(k, e)[0]-n0 for e in E4], [NV(k, e)[1]-v0 for e in E4])
def best(eps, box):
    A = []; b = []; th = np.array([.2, 0, 0, 0])
    for it in range(300):
        if A: th = linprog([-2, 0, 2, 0], A_ub=A, b_ub=b, bounds=box).x
        bad = 0
        for k, (n0, v0, dn, dv) in parts.items():
            for M0, dM, tol in ((n0, dn, eps), (v0, dv, 0)):
                lam, X = np.linalg.eigh(M0+sum(t*D for t, D in zip(th, dM)))
                if lam[0] < tol-1e-9:
                    x = X[:, 0]; A.append([-(x@D@x) for D in dM]); b.append(x@M0@x-tol); bad += 1
        if not bad: break
    return th, it
one = [(-1, 1), (-1, 1), (0, 0), (0, 0)]
for name, box in (("c,d only", one), ("all four, |x|<1", [(-1, 1)]*4), ("all four, |x|<20", [(-20, 20)]*4)):
    for eps in (1e-2, 1e-3, 1e-5):
        th, it = best(eps, box)
        print(f"C. {name}: N>={eps:g}  (c,d,g,h)={np.round(th,4)}  gamma={2*th[0]-2*th[2]:.6f}  (lambda<0 needs >1/6=0.166667; general bound 0.25)")
mode = np.array([1, -1, 0])/2**.5; k = np.array([np.pi, np.pi, 0])
r = [abs(mode@NV(k, t)[0]@mode-(1-12*(t[0]-t[2]))) for t in rng.normal(size=(20, 4))]
print("in-plane mode at k=(pi,pi,0): N = 1-12(c-g), largest error", max(r), " so gamma = 2(c-g) <= 1/6 in this family")
th = np.array([.083, .0115, 0, 0])
fine = [min(np.linalg.eigvalsh(NV(k, th)[j])[0] for k in rng.uniform(0, np.pi, (20000, 3))) for j in (0, 1)]
print("example c=0.083, d=0.0115: smallest eigenvalue of N, V at 20000 momenta:", fine)
for n in ((1,0,0), (1,1,0), (1,1,1), (1,2,3)):
    n = np.array(n)/np.linalg.norm(n); s = .03; N, V = NV(s*n, th)
    m2 = np.sort(np.linalg.eigvals(np.linalg.solve(N, V)).real)[1:]; E = 2*np.arcsinh(np.sqrt(m2)/2)
    print("   lambda, two polarisations:", -(E**2-s*s)/(s**4*((n**4).sum()+1)), "predicted", 1/12-(th[0]-th[2]))
