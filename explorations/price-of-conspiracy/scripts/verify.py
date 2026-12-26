"""Independent numerical checks for PROOF.md. Run: python scripts/verify.py  (numpy, scipy)"""
import itertools, math, numpy as np
from scipy.optimize import minimize
rng = np.random.default_rng(1)

def strategies(nx, ny, na, nb):
    F = list(itertools.product(range(na), repeat=nx)); G = list(itertools.product(range(nb), repeat=ny))
    M = np.zeros((len(F)*len(G), nx, ny, na, nb))
    for k, (f, g) in enumerate(itertools.product(F, G)):
        for x in range(nx):
            for y in range(ny): M[k, x, y, f[x], g[y]] = 1
    return M

def evidence(p, mu, M, iters=20000):
    """min over local p_L of E_mu D(p||p_L): EM on mixture weights. Returns (upper, certified lower)."""
    w = np.full(len(M), 1/len(M)); W = mu[:, :, None, None]*p
    for _ in range(iters):
        pl = np.tensordot(w, M, 1); r = np.where(W > 0, W/np.where(pl > 0, pl, 1), 0)
        w = w*np.tensordot(M, r, 4)
    pl = np.tensordot(w, M, 1); ok = W > 0
    val = (W[ok]*np.log2((p/np.where(pl > 0, pl, 1))[ok])).sum()
    r = np.where(ok, W/np.where(pl > 0, pl, 1), 0)
    return val, val-np.log2(np.tensordot(M, r, 4).max())   # duality gap for mixture likelihood

def conspiracy(p, mu, M, tries=4, seed=0):
    """min I(lambda;XY) directly, over q(lambda|xy) reproducing p. Never uses Theorem A.
    Alternating minimisation: q(.|xy) is the I-projection of r on {q reproduces p}; r = average of q.
    The projection is found by iterative scaling on constraints, not by the closed form."""
    out = []
    g = np.random.default_rng(seed); nx, ny = mu.shape
    for _ in range(tries):
        r = g.dirichlet(np.ones(len(M)))
        for it in range(4000):
            q = np.zeros((len(M), nx, ny))
            for x in range(nx):
                for y in range(ny):
                    A = M[:, x, y].reshape(len(M), -1); t = p[x, y].ravel(); v = r.copy()
                    for j in range(A.shape[1]):
                        s = (v*A[:, j]).sum(); v = np.where(A[:, j] > 0, v*(t[j]/s if s > 0 else 0), v)
                    q[:, x, y] = v
            r = np.tensordot(q, mu, 2)
        rr = np.where(r > 1e-300, r, 1)[:, None, None]; lr = np.where(q > 1e-300, np.log2(np.where(q > 1e-300, q, 1)/rr), 0)
        out.append((q*lr*mu).sum())
        assert abs(np.einsum('kxy,kxyab->xyab', q, M)-p).max() < 1e-9
    return min(out)

def slsqp_cost(p, mu, M, seed):
    """Third route: a generic optimiser over q(lambda|xy) as free numbers (small cases only)."""
    n = len(M); nx, ny = mu.shape; g = np.random.default_rng(seed); m = mu.ravel()
    M2 = M.reshape(n, nx*ny, -1)
    def f(v):
        q = v.reshape(n, nx*ny); r = q@m
        return (m*q*np.log2(np.maximum(q, 1e-15)/np.maximum(r, 1e-15)[:, None])).sum()
    Aeq = np.zeros((nx*ny*M2.shape[2], n*nx*ny)); beq = p.reshape(nx*ny, -1).ravel(); c = 0
    for s in range(nx*ny):
        for j in range(M2.shape[2]):
            for k in range(n): Aeq[c, k*nx*ny+s] = M2[k, s, j]
            c += 1
    q0 = np.stack([(p[x, y][None]*M[:, x, y]).sum((1, 2)) for x in range(nx) for y in range(ny)], 1)
    q0 = q0*g.uniform(.5, 1.5, q0.shape); q0 /= q0.sum(0)
    res = minimize(f, q0.ravel(), constraints={'type': 'eq', 'fun': lambda v: Aeq@v-beq, 'jac': lambda v: Aeq},
                   bounds=[(1e-12, 1)]*q0.size, method='SLSQP', options={'maxiter': 500, 'ftol': 1e-12})
    return res.fun, abs(Aeq@res.x-beq).max()

print("== Theorem A: evidence = conspiracy ==")
c = math.cos(math.pi/8)**2; p = np.zeros((2, 2, 2, 2))
for x, y, a, b in itertools.product(range(2), repeat=4): p[x, y, a, b] = (c if (a ^ b) == (x & y) else 1-c)/2
mu = np.full((2, 2), .25); M = strategies(2, 2, 2, 2)
print("CHSH evidence (value, certified lower)", evidence(p, mu, M)); print("CHSH conspiracy, direct       ", conspiracy(p, mu, M))
print("CHSH conspiracy, SLSQP        ", slsqp_cost(p, mu, M, 0))
print("CHSH closed form kl(cos^2(pi/8) || 3/4)", c*math.log2(c/.75)+(1-c)*math.log2((1-c)/.25))
for s in range(3):   # random non-local, no-signalling points, random mu
    g = np.random.default_rng(100+s); pr = np.zeros((2, 2, 2, 2))
    for x, y, a, b in itertools.product(range(2), repeat=4): pr[x, y, a, b] = .5*((a ^ b) == (x & y))
    w = g.dirichlet(np.ones(16)); q = .8*pr+.2*np.tensordot(w, M, 1); m2 = g.dirichlet(np.ones(4)).reshape(2, 2)
    print("random point", s, evidence(q, m2, M)[0], conspiracy(q, m2, M, 2))

print("\n== Quantum win formula and classical Fourier formula for the game (tiny D) ==")
def game_draw(D, m, q, eta, g):
    d = 2**D; T = np.array(list(itertools.product([0, 1], repeat=D))); chi = (-1.0)**(T@T.T)
    ci = g.integers(0, d, m); G = (g.normal(size=m)[:, None]*chi[ci]).sum(0); z = np.sign(G)*np.where(g.random(d) < eta, -1, 1)
    L = {0}; cur = {0}
    for _ in range(q): cur = {a ^ int(b) for a in cur for b in ci}; L |= cur
    return z, chi, sorted(L)
D = 3; d = 8
z, chi, L = game_draw(D, 2, 1, .1, rng); u = rng.choice([-1, 1], d)
P = ((u*chi)@(u*z*chi).T/d)**2/d
idx = np.arange(d); win = np.array([[(a ^ b) in L for b in idx] for a in idx])
zh = (chi@z)/d
print("sum of all outcome probabilities", P.sum(), "| win, matrix elements", P[win].sum(), "| win, Fourier", (zh[L]**2).sum())
# classical: random deterministic strategy at D=2, exact enumeration, compare direct win with d*Pr(u in A, u z chi_J in B)
D = 2; d = 4; cube = np.array(list(itertools.product([1, -1], repeat=d))); key = {tuple(v): i for i, v in enumerate(cube)}
z, chi, L = game_draw(D, 3, 1, .3, np.random.default_rng(5)); chi = chi.astype(int); z = z.astype(int)
cos = [frozenset(key[tuple(v*c_)] for c_ in chi) for v in cube]; g = np.random.default_rng(3)
Apick = {c_: sorted(c_)[g.integers(d)] for c_ in set(cos)}; Bpick = {c_: sorted(c_)[g.integers(d)] for c_ in set(cos)}
direct = 0; four = 0
for i, v in enumerate(cube):
    ua = cube[Apick[cos[i]]]; vb = cube[Bpick[cos[key[tuple(v*z)]]]]
    direct += any((ua*vb == z*chi[c_]).all() for c_ in L)/16
    for c_ in L: four += d*(Apick[cos[i]] == i)*(Bpick[cos[key[tuple(v*z*chi[c_])]]] == key[tuple(v*z*chi[c_])])/16
print("classical win: direct", direct, "| shift formula", four)

print("\n== Quantum win probability at moderate size, against the proof's lower bound ==")
def tau(q): return 1-sum((2/math.pi)*math.comb(2*j, j)/4**j/(2*j+1) for j in range(0, q) if 2*j+1 <= q)
for D, m, q, eta in [(12, 5, 1, 0), (12, 5, 3, 0), (14, 7, 3, .01), (14, 7, 5, .01)]:
    r = []
    for _ in range(40):
        d = 2**D; g = rng; ci = g.integers(0, d, m); par = lambda c_: 1-2*(np.array([bin(t & int(c_)).count('1') & 1 for t in range(d)]))
        G = sum(gi*par(c_) for gi, c_ in zip(g.normal(size=m), ci)); z = np.sign(G)*np.where(g.random(d) < eta, -1, 1)
        h = z.copy().astype(float); n = 1
        while n < d: h = h.reshape(-1, 2, n); h = np.stack([h[:, 0]+h[:, 1], h[:, 0]-h[:, 1]], 1).reshape(-1); n *= 2
        h /= d; L = {0}; cur = {0}
        for _ in range(q): cur = {a ^ int(b) for a in cur for b in ci}; L |= cur
        r.append((h[list(L)]**2).sum())
    print(f"D={D} m={m} q={q} eta={eta}: win {np.mean(r):.3f}, bound {max(0,1-(2*math.sqrt(eta)+math.sqrt(tau(q)))**2):.3f}, list {len(L)}")

print("\n== Lemma: signs of nearly independent Gaussians (exact values where known) ==")
for l, e in [(2, .001), (2, .005), (4, .0005), (4, .002)]:
    if l == 2: ex = 2/math.pi*math.asin(e)
    else:      # 4 equicorrelated: E over common factor of (erf)^4
        tt = np.linspace(-10, 10, 20001); from scipy.special import erf
        ex = np.trapezoid(erf(math.sqrt(e/(1-e))*tt/math.sqrt(2))**4*np.exp(-tt**2/2)/math.sqrt(2*math.pi), tt)
    print(f"l={l} eps={e}: exact {ex:.3e}  bound {(50*e*l)**(l/2):.3e}  (needs 8e*eps*l<=1: {8*math.e*e*l:.2f})")

print("\n== How large must D be before the proved classical bound bites? ==")
def bound(D, sq, q, eta, delta):
    ln2 = math.log(2); ld = D*ln2; lm = sq*ln2; l1 = delta*ld; l2 = ld/(2*eta); le = -lm/4
    if 8*math.e*math.exp(le)*l2 > 1: return None
    a = -ld+l1*math.log(2*math.e/delta); mid = l1/2*(math.log(50*l1)+le); mid2 = l2/2*(math.log(50*l2)+le)
    hoeff = 2*math.log(l2)-(math.exp(lm/2)/2 if lm < 1000 else math.inf)
    nJ = q*math.log(1+math.exp(lm)) if lm < 700 else q*lm
    return -(nJ+np.logaddexp.reduce([a, max(mid, mid2), hoeff, math.log(2)-ld]))/ld
for D in [10**3, 10**4, 10**5, 10**6, 10**8, 10**10]:
    best = (0,)
    for sq in np.geomspace(20, max(21, D/10), 40):
        for q in [1, 3, 5, 9, 21, 51, 101, 201]:
            for eta in [.03, .01, .003, .001, .0003]:
                wq = 1-(2*math.sqrt(eta)+math.sqrt(tau(q)))**2
                if wq <= 0: continue
                for dl in np.geomspace(1e-5, .3, 40):
                    b = bound(D, sq, q, eta, dl)
                    if b and wq*b-1/D > best[0]: best = (wq*b-1/D, b, wq, sq, q, eta, dl)
    print(f"D={D:.0e}: proved evidence per unit of entanglement >= {best[0]:.3f}", "exponent %.3f, quantum win %.3f" % best[1:3] if len(best) > 1 else "")
