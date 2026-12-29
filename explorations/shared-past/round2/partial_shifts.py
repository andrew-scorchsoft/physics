#!/usr/bin/env python3
"""Partly synchronised clocks: what replaces 4 delta (1-delta)?  Notes in PARTIAL-SHIFTS.md.

  python3 partial_shifts.py            parts 1 to 9 (a few minutes, one thread)
  python3 partial_shifts.py 3          one part
  python3 partial_shifts.py big        slow scaling runs at M=10 to 16 (tens of minutes)

Setting.  Address i, Alice's label l=i+g, Bob's l'=i+h, (g,h) drawn from a joint law on every run.
rho=h-g is the relative shift.  delta = chance that a keeper's row is audited wrong on named runs,
averaged over addresses and over the shifts THAT LAW PRODUCES.  Outputs are floating point.

Symmetry used by `fast` (alternating sign, flat packet, UNIFORM MARGINALS, any law of rho).  A shift of S's register
moves g and h together and only flips the overall sign of the packet, so the averaged states do not change.  Multiplying S by the sign swaps the two settings, so only "guess 0" effects are kept.  Averaging also
over the phases that fix every shifted packet leaves entries T[bh,rho](u,v): Alice's label u,v counted from her
answer, Bob's label u+rho, v+rho, Bob's answer bh (also counted from Alice's).  All cones are M x M.
`general` takes any sign and any joint law, and is the check on `fast`.  With other marginals the coalition also knows
something about the absolute shifts, and part 3 shows that this helps it.
"""
import os, sys, time, warnings
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1"); os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np, scipy.sparse as sp, cvxpy as cp
from itertools import product, combinations
warnings.filterwarnings("ignore")
phi = lambda d: 4*d*(1-d) if d < .5 else 1.

# ------------------------------------------------------------------ laws of the relative shift
def window(M, w): v = np.zeros(M); v[:w] = 1/w; return v
def known(M, p): v = np.full(M, p/M); v[0] += 1-p; return v
def vonmises(M, k): v = np.exp(k*(np.cos(2*np.pi*np.arange(M)/M)-1)); return v/v.sum()
def on(M, *s): v = np.zeros(M); v[list(s)] = 1/len(s); return v
def K(v, a):
    """effective number of values of rho: 2^(Renyi entropy of order a)"""
    v = v[v > 1e-15]
    return 2**(-(v*np.log2(v)).sum()) if a == 1 else 1/v.max() if a == np.inf else (v**a).sum()**(1/(1-a))

# ------------------------------------------------------------------ PPT programmes
def _solve(n, cones, M, A, rhs, o, ca, cb, d, G, each=None):
    x = cp.Variable(n); cons = []
    for idx in cones:
        P = sp.csr_matrix((np.ones(M*M), (range(M*M), idx)), shape=(M*M, n))
        cons.append(cp.reshape(P @ x, (M, M), order="F") >> 0)
    cons.append(A @ x == rhs)
    if each: pr = cp.Problem(cp.Maximize(o @ x), cons+[c @ x >= 1-d for c in each])
    elif G is None: pr = cp.Problem(cp.Maximize(o @ x), cons+[ca @ x >= 1-d, cb @ x >= 1-d])
    else: pr = cp.Problem(cp.Minimize(1-(ca+cb) @ x/2), cons+[o @ x >= G])   # least mean of the two errors
    pr.solve(solver=cp.CLARABEL); return float(pr.value)

def fast(M, nu, d=None, G=None, ppt=True, worst=None):
    """Alternating sign.  Largest G at error d, or (G given) least error.  worst = list of rho at which each row must
    separately be right with probability 1-d (instead of on average over nu)."""
    T = M*(M+1)//2; tid = np.zeros((M, M), int); k = 0
    for u in range(M):
        for v in range(u, M): tid[u, v] = tid[v, u] = k; k += 1
    var = lambda b, r, u, v: ((b % M)*M+(r % M))*T+tid[u % M, v % M]
    n = M*M*T; fam = [lambda b, p, i, j: var(b, p, i, j)]
    if ppt: fam += [lambda b, p, i, j: var(b, p+i+j, -j, -i), lambda b, p, i, j: var(b, p-i-j, i, j)]
    cones = [[f(b, p, i, j) for j in range(M) for i in range(M)] for f in fam for b in range(M) for p in range(M)]
    R, C, V, rhs = [], [], [], []
    for r in range(M):
        for t in range(0, M//2+1, 2):
            for b, u in product(range(M), repeat=2): R.append(len(rhs)); C.append(var(b, r, u, u-t)); V.append(2. if t == 0 else 1.)
            rhs.append(float(t == 0))
    A = sp.csr_matrix((V, (R, C)), shape=(len(rhs), n)); o, ca, cb = np.zeros((3, n))
    for b, r in product(range(M), repeat=2):
        for u, v in product(range(M), repeat=2):
            if (u-v) % 2: o[var(b, r, u, v)] += 2*nu[r]
        ca[var(b, r, 0, 0)] += 2*nu[r]; cb[var(b, r, b-r, b-r)] += 2*nu[r]
    each = None
    if worst is not None:
        each = []
        for r in worst:
            c1, c2 = np.zeros((2, n))
            for b in range(M): c1[var(b, r, 0, 0)] = 2; c2[var(b, r, b-r, b-r)] = 2
            each += [c1, c2]
    return _solve(n, cones, M, A, np.array(rhs), o, ca, cb, d, G, each)

def general(z, mu, d=None, G=None, joint=False):
    """Any balanced sign, any joint law mu[g,h].  joint=True uses uniform marginals (common row shift)."""
    M = len(z); T = M*(M+1)//2; tid = np.zeros((M, M), int); k = 0
    for u in range(M):
        for v in range(u, M): tid[u, v] = tid[v, u] = k; k += 1
    def var(a, b, g, h, i, j):
        if joint: a, b, g, h = 0, b-a, g-a, h-a
        return ((((a % M)*M+(b % M))*M+(g % M))*M+(h % M))*T+tid[i, j]
    n = M**(3 if joint else 4)*T; As = range(1 if joint else M)
    fam = [lambda a, b, u, v, i, j: var(a, b, u, v, i, j), lambda a, b, u, v, i, j: var(a, b, u-i-j, v, i, j),
           lambda a, b, u, v, i, j: var(a, b, u, v-i-j, i, j), lambda a, b, u, v, i, j: var(a, b, u-i-j, v-i-j, i, j)]
    cones = [[f(a, b, u, v, i, j) for j in range(M) for i in range(M)] for f in fam for a in As for b, u, v in product(range(M), repeat=3)]
    R, C, V, rhs = [], [], [], []; o, ca, cb = np.zeros((3, n))
    for g, h in product(range(M), repeat=2):
        if joint and g: continue
        for i in range(M):
            for j in range(i, M):
                if z[i] != z[j]: continue
                for a, b in product(range(M), repeat=2): R.append(len(rhs)); C.append(var(a, b, g, h, i, j)); V.append(2.)
                rhs.append(float(i == j))
    for g, h, a, b in product(range(M), repeat=4):
        if mu[g, h] == 0: continue
        for i, j in product(range(M), repeat=2):
            if z[i] != z[j]: o[var(a, b, g, h, i, j)] += 2*mu[g, h]/M
        ca[var(a, b, g, h, (a-g) % M, (a-g) % M)] += 2*mu[g, h]/M; cb[var(a, b, g, h, (b-h) % M, (b-h) % M)] += 2*mu[g, h]/M
    return _solve(n, cones, M, sp.csr_matrix((V, (R, C)), shape=(len(rhs), n)), np.array(rhs), o, ca, cb, d, G)

def joint_law(nu):
    M = len(nu); return np.array([[nu[(h-g) % M]/M for h in range(M)] for g in range(M)])

# ------------------------------------------------------------------ closed forms and bounds
def dco(G, n):
    """one keeper, n slots, a sign that is a character: least error at gap G"""
    return 1-((n-2+(1+G)**.5+(1-G)**.5)/n)**2
def gco(d, n):
    if d >= dco(1, n): return 1.
    lo, hi = 0., 1.
    for _ in range(60):
        m = (lo+hi)/2; lo, hi = (m, hi) if dco(m, n) < d else (lo, m)
    return lo
def _bd(eta, NC, d):
    """1-(sqrt(1-eta-2d)-sqrt(NC d))_+^2"""
    return 1-max(0., max(0., 1-eta-2*d)**.5-(NC*d)**.5)**2
def tiles(M):
    """(set of slides I, number of translates of I that cover Z_M): stretches of L steps of q, q dividing M"""
    for q in [q for q in range(1, M+1) if M % q == 0]:
        for L in range(1, M//q+1): yield q, L, q*int(np.ceil(M//q/L))
def smooth_bound_mu(mu, d):
    """the written bound for any joint law on M slots: slide one shift with the other held fixed"""
    M = len(mu); best = 1.
    for ax, (q, L, N) in product((0, 1), tiles(M)):
        near = np.min([np.roll(mu, s*q, axis=ax) for s in range(-L+1, L)], axis=0)
        Cr = np.where(near > 1e-15, mu/np.maximum(near, 1e-300), np.inf)
        for C in set(np.round(Cr[np.isfinite(Cr) & (mu > 0)], 9)): best = min(best, _bd(mu[Cr > C+1e-8].sum(), N*C, d))
    return best
smooth_bound = lambda nu, d: smooth_bound_mu(joint_law(nu), d)
def floor_G1(nu, LS=None):
    """least error that the written bound demands for G=1 (stretches of consecutive slots only)"""
    M = len(nu); best = 0.
    for L in (np.unique(np.geomspace(1, M, 40).astype(int)) if LS is None else LS):
        near = np.min([np.roll(nu, s) for s in np.unique(np.linspace(-L+1, L-1, min(2*L-1, 61)).astype(int))], axis=0)
        Cr = np.where(near > 1e-300, nu/np.maximum(near, 1e-300), np.inf)
        for C in np.r_[1.0000001, np.geomspace(1.01, 100, 60)]: best = max(best, (1-nu[Cr > C].sum())/(np.ceil(M/L)*C+2))
    return best
def mix_bound(M, p, d):
    """family (i): convex split into 'known' (one keeper's price) and 'uniform' (the theorem)"""
    return max((1-p)*gco((d-p*t)/(1-p), M)+p*phi(t) for t in np.linspace(0, min(.5, d/p), 2001))

# ------------------------------------------------------------------ explicit message protocols, simulated
def residue_protocol(M, w, c, z):
    """rho=-r with r=g-h in 0..w-1, w<=c, c | M.  S: Fourier.  Alice: l mod c, then Fourier in that class.  Bob: is the
    row in the one state that setting 0 would leave?  then reads k.  Alice writes the only label in k+[0,w) with her class."""
    n = M//c; om = np.exp(2j*np.pi/M); I = np.arange(M); P = np.zeros((2, 2)); err = np.zeros((2, w)); tot = 0
    for r, g in product(range(w), range(M)):
        for x in (0, 1):
            amp = (z if x else np.ones(M))/M**.5
            for s, cl, p in product(range(M), range(c), range(n)):
                l = (I+g) % M; use = l % c == cl
                v = np.zeros(M, complex); v[(l-r)[use] % M] = (amp*om**(-s*I)*om**(-p*(l-cl)))[use]/(M*n)**.5
                tau = om**(-(s+p)*I)/n**.5
                Pv = np.array([tau[k]*np.vdot(tau[k % c::c], v[k % c::c]) for k in range(M)])
                P[x, 0] += (abs(Pv)**2).sum()/w/M; P[x, 1] += (abs(v-Pv)**2).sum()/w/M
    # named runs: Bob's label l', projector P or 1-P, then read
    for r in range(w):
        for lp in range(M):
            l = (lp+r) % M
            for k in range(lp % c, M, c):
                pr = 1/n**2+((k == lp)-1/n)**2; tot += pr/M/w
                a = [q % M for q in range(k, k+w) if (q-l) % c == 0]
                err[0, r] += pr*(a[0] != l)/M; err[1, r] += pr*(k != lp)/M
    return P[1, 1]-P[0, 1], err, tot

def residue_character(M, w, c, G0):
    """the same with the alternating sign, c odd and n=M/c even: Bob uses the one-keeper instrument of gap G0 on his class"""
    n = M//c; om = np.exp(2j*np.pi/M); I = np.arange(M); z = (-1.)**I; P = np.zeros((2, 2)); err = np.zeros((2, w))
    def root(q, m):                       # square root of Bob's effect q when setting 0 leaves the phase om^(-m l')
        tau = [om**(-m*I)*(1 if t == 0 else z) for t in (0, 1)]; cl = (I[:, None]-I) % c == 0
        pr = [np.outer(t, t.conj())*cl/n for t in tau]; e = ((1+G0)/2, (1-G0)/2)
        return np.eye(M)/2**.5+(e[q]**.5-.5**.5)*pr[0]+(e[1-q]**.5-.5**.5)*pr[1]
    tot = 0
    for m in range(M):
        tot = max(tot, abs(sum(root(q, m)@root(q, m).conj().T for q in (0, 1))-np.eye(M)).max())
    for r, g, x, s, cl, p in product(range(w), range(M), (0, 1), range(M), range(c), range(n)):
        l = (I+g) % M; use = l % c == cl; v = np.zeros(M, complex)
        v[(l-r)[use] % M] = ((z if x else 1.)*om**(-s*I)*om**(-p*(l-cl)))[use]/(M*n*M)**.5
        for q in (0, 1): P[x, q] += (abs(root(q, s+p)@v)**2).sum()/w/M
    for r, lp, q, k in product(range(w), range(M), (0, 1), range(M)):
        l = (lp+r) % M; pr = abs(root(q, 0)[k, lp])**2
        if pr < 1e-15: continue
        a = [t % M for t in range(k, k+w) if (t-l) % c == 0]; err[0, r] += pr*(a[0] != l)/M; err[1, r] += pr*(k != lp)/M
    return P[1, 1]-P[0, 1], err, tot

def block_protocol(M, s, p, th, z):
    """family (i), z(i+M/2)=-z(i).  Public random blocks made of pairs {l,l+M/2}.  Same block: S and Alice read in Fourier
    bases, Bob tests, both write his reading.  Different blocks: the theorem's Swap protocol at angle th."""
    H = M//2; I = np.arange(M); om = np.exp(2j*np.pi/M); nu = known(M, p)
    parts = []
    def rec(rest, cur):
        if not rest: parts.append(cur); return
        for t in combinations(rest[1:], s//2-1):
            b = (rest[0],)+t; rec([q for q in rest if q not in b], cur+[b])
    rec(list(range(H)), []); P = np.zeros((2, 2)); e = np.zeros(2); W = np.exp(-2j*np.pi*np.outer(range(s), range(s))/s)/s**.5
    for part in parts:
        bl = np.zeros(M, int)
        for q, b in enumerate(part):
            for t in b: bl[t] = bl[t+H] = q
        for g, rho in product(range(M), range(M)):
            wt = nu[rho]/M/len(parts); l, lp = (I+g) % M, (I+g+rho) % M
            for x in (0, 1):
                amp = (z if x else np.ones(M))/M**.5
                same = bl[l] == bl[lp]
                for q in range(len(part)):
                    use = same & (bl[l] == q); mem = np.flatnonzero(bl == q); pos = {m: k for k, m in enumerate(mem)}
                    if not use.any(): continue
                    for sS, a in product(range(M), range(s)):
                        v = np.zeros(M, complex)
                        for i in I[use]: v[lp[i]] += amp[i]*om**(-sS*i)/M**.5*W[a, pos[l[i]]]
                        tau = np.zeros(M, complex); tau[mem] = om**(-sS*mem)*W[a]
                        c0 = abs(np.vdot(tau, v))**2; P[x, 0] += wt*c0; P[x, 1] += wt*((abs(v)**2).sum()-c0)
                d_ = (abs(amp[~same])**2).sum()
                for sg in product((1, -1), repeat=3):       # S, A, B outcomes of the swap protocol
                    v = np.zeros((M, M, M))
                    v[I[~same], l[~same], lp[~same]] = amp[~same]
                    v = (v+sg[0]*np.roll(v, H, 0))/2
                    for ax in (1, 2): v = (np.cos(th)*v+sg[ax]*np.sin(th)*np.roll(v, H, ax))/2**.5
                    P[x, int(np.prod(sg) < 0)] += wt*(v**2).sum()
            for i in I:                                      # named runs
                if bl[l[i]] == bl[lp[i]]:
                    for k in np.flatnonzero(bl == bl[l[i]]):
                        pr = 1/s**2+((k == lp[i])-1/s)**2; e += wt/M*pr*np.array([k != l[i], k != lp[i]])
                else: e += wt/M*np.sin(th)**2
    return P[1, 1]-P[0, 1], e, P.sum(1)

# ------------------------------------------------------------------ parts
def part1():
    print("PART 1  checks: fast against general, and the two known ends (delta=0.1)")
    alt = np.array([1, -1, 1, -1]); half = np.array([1, 1, -1, -1])
    for name, nu in (("known", window(4, 1)), ("window 2", window(4, 2)), ("p=0.5", known(4, .5)), ("uniform", window(4, 4))):
        mu = joint_law(nu)
        print(f"  M=4 {name:9s} fast {fast(4, nu, .1):.4f}  general(+-+-) {general(alt, mu, .1):.4f}  with common shift {general(alt, mu, .1, joint=True):.4f}"
              f"  general(++--) {general(half, mu, .1, joint=True):.4f}")
    print(f"  one keeper's price at M=4: {gco(.1, 4):.4f}; 4d(1-d): {phi(.1):.4f}")

def part2():
    print("PART 2  largest G allowed by PPT; delta averaged over the law")
    for M in (4, 6, 8):
        rows = [(f"(i) p={p}", known(M, p), p) for p in (.1, .25, .5, .75, .9)]+[(f"(ii) w={w}", window(M, w), None) for w in range(1, M+1)]
        rows += [(f"(iv) k={k}", vonmises(M, k), None) for k in (.3, 1, 3, 10)]
        for name, nu, p in rows:
            v = [fast(M, nu, d) for d in (.02, .1)]
            ex = "  split bound %.4f %.4f" % tuple(mix_bound(M, p, d) for d in (.02, .1)) if p else ""
            print(f"  M={M} {name:11s} G(.02)={v[0]:.4f} G(.1)={v[1]:.4f}  M/K1={M/K(nu, 1):.2f}{ex}", flush=True)

def part3():
    print("PART 3  family (iii): independent windows of width w each, M=4, any marginals (general)")
    for zn, z in (("+-+-", [1, -1, 1, -1]), ("++--", [1, 1, -1, -1])):
        for w in (1, 2, 3, 4):
            m = window(4, w); mu = np.outer(m, m); nu = np.array([sum(mu[g, (g+r) % 4] for g in range(4)) for r in range(4)])
            z_ = np.array(z)
            print(f"  z={zn} w={w}: own law {general(z_, mu, .1):.4f}   same law of rho, uniform marginals {general(z_, joint_law(nu), .1, joint=True):.4f}", flush=True)

def part4():
    print("PART 4  what controls the price: least error for a near-perfect test, M=8 (G=0.9999)")
    M = 8; L = [("known", on(M, 0))]+[(str(s), on(M, *s)) for s in ((0, 1), (0, 2), (0, 4), (0, 1, 2, 3), (0, 2, 4, 6), (0, 1, 4, 5), (0, 1, 2, 5))]
    L += [(f"(i) p={p}", known(M, p)) for p in (.1, .5)]+[(f"(iv) k={k}", vonmises(M, k)) for k in (1, 3, 10)]+[("uniform", window(M, M))]
    for name, nu in L:
        J = joint_law(nu); fl = 0.
        for q, Ln, N in tiles(M):
            near = np.min([np.roll(J, t*q, axis=1) for t in range(-Ln+1, Ln)], axis=0); Cr = np.where(near > 1e-15, J/np.maximum(near, 1e-300), np.inf)
            fl = max([fl]+[J[Cr < C+1e-8].sum()/(N*C+2) for C in set(np.round(Cr[np.isfinite(Cr) & (J > 0)], 9))])
        f = abs(np.fft.fft(nu)[1:]).max(); tv = abs(nu-1/M).sum()/2
        print(f"  {name:14s} delta*={fast(M, nu, G=.9999):.4f} (written floor {fl:.4f})  G(.02)={fast(M, nu, .02):.4f}  M/K for order 1/2,1,2,inf: "
              + " ".join(f"{M/K(nu, a):.2f}" for a in (.5, 1, 2, np.inf))+f"  max Fourier {f:.2f}  TV {tv:.2f}", flush=True)

def part5():
    print("PART 5  message protocols, simulated outcome by outcome")
    h = lambda M: np.array([1]*(M//2)+[-1]*(M//2))
    for M, w, c in ((8, 2, 2), (12, 2, 2), (12, 3, 3), (16, 2, 2)):
        G, e, t = residue_protocol(M, w, c, h(M)); n = M//c
        print(f"  residue: M={M} window {w}: G={G:.6f} errors A {e[0].max():.4f} B {e[1].max():.4f} (formula 2(n-1)/n^2={2*(n-1)/n**2:.4f}), total prob {t:.6f}")
    for M, w, c, G0 in ((6, 2, 3, .6), (12, 3, 3, 1.), (12, 2, 3, .6)):
        G, e, t = residue_character(M, w, c, G0)
        print(f"  residue, alternating sign: M={M} window {w} classes mod {c}: G={G:.6f} errors A {e[0].max():.4f} B {e[1].max():.4f} (one keeper on {M//c} slots: {dco(G0, M//c):.4f}), incompleteness {t:.0e}")
    for M, s, p, th in ((8, 4, .5, .3), (8, 4, .5, 0.), (12, 4, .3, .3)):
        G, e, t = block_protocol(M, s, p, th, h(M))
        print(f"  blocks: M={M} s={s} p={p} theta={th}: G={G:.4f} errors {e.round(4)} probabilities {t.round(6)}  formula G {block_formula(M, s, p, th)[0]:.4f} error {block_formula(M, s, p, th)[1]:.4f}")
    print("  the same formula at large M, p=0.5, against the split bound's limit 1-p+p*phi(delta/p):")
    for M in (10**3, 10**5, 10**7):
        s = 2*round(M**.5/2); r = [(block_formula(M, s, .5, t)) for t in (.0, .1, .2, .3)]
        print(f"    M={M}: "+"  ".join(f"d={d:.4f} G={G:.4f} (limit {.5+.5*phi(d/.5):.4f})" for G, d in r))

def block_formula(M, s, p, th):
    q = (s-2)/(M-2)                       # another pair falls in the same block
    same0 = 1-p+p*2/M                     # rho = 0 or M/2: always the same block
    e_t = 2*(s-1)/s**2
    # different labels in one block: Bob errs e_t; Alice is right only if Bob reads her label (prob 2/s^2)
    eB = (1-p+p/M)*e_t+p/M*e_t+p*(M-2)/M*(q*e_t+(1-q)*np.sin(th)**2)
    eA = (1-p+p/M)*e_t+(p/M+p*(M-2)/M*q)*(1-2/s**2)+p*(M-2)/M*(1-q)*np.sin(th)**2
    G = (1-p+p/M)+p*(M-2)/M*(1-q)*np.sin(2*th)**2   # same block, wrong shift: gap not counted (a lower estimate)
    return G, max(eA, eB)

def part6():
    print("PART 6  the written upper bound against PPT (it must never be smaller), M=8 and M=6")
    worst = 9
    for M in (6, 8):
        for name, nu in [(f"window {w}", window(M, w)) for w in range(2, M+1)]+[(f"k={k}", vonmises(M, k)) for k in (.3, 1, 3)]+[("p=.5", known(M, .5))]:
            r = [(d, fast(M, nu, d), smooth_bound(nu, d)) for d in (.0005, .005, .05)]; worst = min(worst, min(b-g for _, g, b in r))
            print(f"  M={M} {name:9s} "+"  ".join(f"d={d}: PPT {g:.4f} bound {b:.4f}" for d, g, b in r), flush=True)
    print(f"  smallest margin {worst:.4f}")
    print("  window of width w=vM, M=4096: a perfect test needs error at least FLOOR (written bound) and messages do it at 1.17v to 2v")
    M = 4096
    for v in (1/256, 1/64, 1/16, 1/4, 1/2, 1.): f = floor_G1(window(M, int(v*M))); print(f"    v={v:.4f}: floor {f:.5f} = {f/v:.3f} v")
    print("  the same for a bell-shaped offset of spread sigma, M=1024")
    for sg in (.001, .01, .03, .1, .2, .3, 1.):
        x = np.arange(1024)/1024; nu = sum(np.exp(-(x+k)**2/2/sg**2) for k in range(-9, 9)); print(f"    sigma/M={sg}: floor {floor_G1(nu/nu.sum()):.5f}")
    print("  bits of shared reference log2(M/w) for a perfect test at error delta (price 2w/M; 1.17w/M for a sign that is a character)")
    for d in (.1, .03, .01, .001): print(f"    delta={d}: {np.log2(2/d):.1f} bits ({np.log2((2-2**.5)*2/d):.1f})")

def part7():
    print("PART 7  attempts to break the bound: joint laws with non-uniform marginals, M=4 (smallest margin bound-PPT)")
    rng = np.random.default_rng(20261229); m = window(4, 2); one = window(4, 1); u = window(4, 4); laws = [("g uniform, h known", np.outer(u, one)), ("g window 2, h uniform", np.outer(m, u)), ("window 2 each", np.outer(m, m))]
    for k in range(4): a = rng.dirichlet(np.full(16, (.3, 1, 3, 30)[k])).reshape(4, 4); laws.append((f"random {k}", a))
    for name, mu in laws:
        for zn, z in (("+-+-", [1, -1, 1, -1]), ("++--", [1, 1, -1, -1])):
            r = [(d, general(np.array(z), mu, d), smooth_bound_mu(mu, d)) for d in (.001, .02)]
            print(f"  {name:22s} {zn} "+"  ".join(f"d={d}: PPT {g:.4f} bound {b:.4f}" for d, g, b in r), flush=True)

def part8():
    print("PART 8  other error rules, M=8, delta=0.05: average over the law / worst shift the law allows / worst over ALL label pairs")
    for w in (1, 2, 3, 4, 6, 8):
        nu = window(8, w); print(f"  window {w}: G = {fast(8, nu, .05):.4f} / {fast(8, nu, .05, worst=range(w)):.4f} / {fast(8, nu, .05, worst=range(8)):.4f}", flush=True)

def window_bound(M, w, d):
    return min(_bd(min(1., 2*(L-1)/w) if w < M else 0., np.ceil(M/L), d) for L in np.unique(np.geomspace(1, w, 300).astype(int)))
def part9():
    print("PART 9  window of width vM at large M (M=2^20): G reached by messages .. most the written bound allows")
    M = 2**20
    for v in (1/256, 1/64, 1/16, 1/4, 1/2, 1.):
        lo = lambda d: gco(d, 1/v) if v < 1 else phi(d)
        print(f"  v={v:.4f} ({np.log2(1/v):.0f} bits known): "+"  ".join(f"d={d:g}: {lo(d):.3f}..{window_bound(M, int(v*M), d):.3f}" for d in (1e-5, 1e-4, 1e-3, 1e-2, .05)))

def big():
    print("SCALING  least error for G=0.9999, window w; fixed w/M")
    for M, w in ((4, 2), (6, 3), (8, 4), (10, 5), (12, 6), (6, 2), (12, 4), (4, 1), (8, 2), (12, 3), (12, 2), (16, 4)):
        t = time.time(); print(f"  w/M={w/M:.3f} M={M} w={w}: delta*={fast(M, window(M, w), G=.9999):.4f}  residue price {dco(1, M/w):.4f}  {time.time()-t:.0f}s", flush=True)

if __name__ == "__main__":
    a = sys.argv[1:]
    if a == ["big"]: big()
    else:
        for f in (part1, part2, part3, part4, part5, part6, part7, part8, part9):
            if not a or f.__name__[-1] in a: t = time.time(); f(); print(f"  [{time.time()-t:.0f}s]", flush=True)
