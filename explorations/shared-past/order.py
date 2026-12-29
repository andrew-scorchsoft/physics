"""Checks for ORDER.md. numpy only, under a minute. Claude Opus 5.6, 29 December 2026.
Every line printed is a number quoted in ORDER.md; asserts guard the PROVED formulas."""
import numpy as np
from math import comb
rng = np.random.default_rng(254)
tn = lambda X: 0.5*np.abs(np.linalg.eigvalsh((X+X.conj().T)/2)).sum()      # half trace norm, Hermitian
close = lambda a, b, t=1e-9: abs(a-b) < t

def S(r):
    w = np.linalg.eigvalsh(r); w = w[w > 1e-13]; return float(-(w*np.log2(w)).sum())
def ptr(r, dims, keep):
    n = len(dims); r = r.reshape(list(dims)*2); k = n
    for a in sorted(set(range(n))-set(keep), reverse=True):
        r = np.trace(r, axis1=a, axis2=a+k); k -= 1
    d = int(np.prod([dims[i] for i in keep])); return r.reshape(d, d)
def rstate(d, rank=None):
    G = rng.normal(size=(d, rank or d))+1j*rng.normal(size=(d, rank or d)); r = G@G.conj().T
    return r/np.trace(r).real

print("== 1. STABILITY ==")
# 1a  D_AB <= D_A + D_B + c_0 + c_1, and the information identity
worst, idn = -9, 0
for _ in range(1500):
    d = (2, 2) if rng.random() < .5 else (2, 3); D = d[0]*d[1]
    r = [rstate(D, int(rng.integers(1, D+1))) for _ in range(2)]
    A = [ptr(q, d, [0]) for q in r]; B = [ptr(q, d, [1]) for q in r]
    c = [tn(r[x]-np.kron(A[x], B[x])) for x in (0, 1)]
    worst = max(worst, tn(r[0]-r[1])-tn(A[0]-A[1])-tn(B[0]-B[1])-sum(c))
    I = lambda f: S((f[0]+f[1])/2)-(S(f[0])+S(f[1]))/2
    mi = lambda q: S(ptr(q, d, [0]))+S(ptr(q, d, [1]))-S(q)
    idn = max(idn, abs(I(r)-I(A)-I(B)-(mi(r[0])+mi(r[1]))/2+mi((r[0]+r[1])/2)))
print(f"1a random states: max(lhs-rhs)={worst:.3f} (must be <=0); identity residual {idn:.1e}")
assert worst < 1e-9 and idn < 1e-8
# 1b  n-party parity sharing with strength lam: saturates; total correlation one bit
for n in (2, 3, 4, 5):
    P = [np.array([(b.bit_count() % 2 == x)/2**(n-1) for b in range(2**n)]) for x in (0, 1)]
    u = np.ones(2**n)/2**n
    for lam in (1., .3):
        p = [lam*q+(1-lam)*u for q in P]; full = .5*abs(p[0]-p[1]).sum(); cc = [.5*abs(q-u).sum() for q in p]
        part = max(.5*abs((p[0]-p[1]).reshape([2]*n).sum(k)).sum() for k in range(n))
        tot = n+(P[0][P[0] > 0]*np.log2(P[0][P[0] > 0])).sum()
        assert close(full, lam) and close(sum(cc), lam) and part < 1e-12 and close(tot, 1)
print("1b n=2..5 parity shares: D_all=lam=c0+c1, D_(n-1)=0, total correlation at lam=1 is 1 bit: OK")
# 1c  Readable event, independence given it: D <= sum D_k+(n-1)tau <= (2n-1)max; ratio approached
for n in (2, 3, 4):
    out = []
    for eta in (.05, .005, .0005):
        f = 2*eta/(.5+eta); D = 1-2*min((.5+eta)*(1-f)**n, .5-eta)      # flags drawn independently
        out.append(D/(2*eta))
    print(f"1c n={n}: D_all/D_one = {['%.3f'%o for o in out]} -> {2*n-1}")
    assert out[-1] < 2*n-1 and out[-1] > .98*(2*n-1)
worst = -9
for _ in range(1500):       # random quantum check with block-diagonal readable event, n=2
    m = 3; p = rng.dirichlet(np.ones(m), 2); a = [[rstate(2, 1+int(rng.integers(2))) for _ in range(m)] for _ in 'xy']; b = [[rstate(2, 1+int(rng.integers(2))) for _ in range(m)] for _ in 'xy']
    dA = sum(tn(p[0, e]*a[0][e]-p[1, e]*a[1][e]) for e in range(m)); dB = sum(tn(p[0, e]*b[0][e]-p[1, e]*b[1][e]) for e in range(m))
    dAB = sum(tn(p[0, e]*np.kron(a[0][e], b[0][e])-p[1, e]*np.kron(a[1][e], b[1][e])) for e in range(m))
    worst = max(worst, dAB-dA-dB-.5*abs(p[0]-p[1]).sum())
print(f"1c random quantum: max(lhs-rhs)={worst:.3f}"); assert worst < 1e-9
# 1d  Imperfectly readable event: sqrt(delta) coherent leak with D_A=D_B=0 and exact conditional product
for dl in (1/64, .1, .5):
    c, s = np.sqrt(1-dl), np.sqrt(dl); r = []
    for x in (0, 1):
        q = 0
        for e in (0, 1):
            v = np.zeros(2); v[e] = c; v[1-e] = s*(-1)**(x+e); w = np.kron(v, np.eye(2)[e]); q = q+.5*np.outer(w, w)
        r.append(q)
    dA, dB, dAB = (tn(ptr(r[0]-r[1], (2, 2), k)) for k in ([0], [1], [0, 1]))
    print(f"1d delta={dl:.4f}: D_A={dA:.1e} D_B={dB:.1e} D_AB={dAB:.4f}, 2sqrt(d(1-d))={2*c*s:.4f}, bound 2sqrt(d)+d={2*s+dl:.4f}")
    assert dA+dB < 1e-12 and close(dAB, 2*c*s) and dAB <= 2*s+dl

print("== 1e/2. EXACT DUALITY D_R = 2 sqrt(p+p-) F(out+,out-) ==")
def fid(P, Q):            # P,Q matrices with rho=PP*, fidelity = ||P*Q||_1
    return np.linalg.svd(P.conj().T@Q, compute_uv=False).sum()
bad = 0
for _ in range(400):
    M, r, o = 4, 3, 5; psi = rng.normal(size=(M, r, o))+1j*rng.normal(size=(M, r, o)); psi /= np.linalg.norm(psi)
    z = np.array([1, 1, -1, -1]); ph = (z[:, None, None]*psi).reshape(M*r, o); ps = psi.reshape(M*r, o)
    D = tn(ps@ps.conj().T-ph@ph.conj().T); pl, mi_ = psi[:2].reshape(-1, o).T, psi[2:].reshape(-1, o).T
    bad = max(bad, abs(D-2*fid(pl, mi_)))
print(f"random pure states, arbitrary outside: residual {bad:.1e}"); assert bad < 1e-9

print("== 2. COUNTERMODELS ==")
def ptrs(eps, q): return np.array([np.sqrt(1-q), np.sqrt(q)]), np.array([np.sqrt(eps), np.sqrt(1-eps)])
def ov(eps, q): a, b = ptrs(eps, q); return float(a@b)**2                  # overlap of two rows, different slots
def Evolve(model, M, eps, q, x1, x2, src=None, yblank=False):
    """Constant H = sum_t J_t(|t+1><t| U_t + hc), J_t=sqrt((t+1)(N-t))/2, stopped at pi. Exact transfer.
    Axes: clock, c1, c2, A1,B1 (rows for carrier 1->2), A2,B2 (carrier 2->1), W. Cell level M is 'quiet'."""
    d, L = M+1, 2**M; N = 5; z = np.array([1]*(M//2)+[-1]*(M//2)+[1.])
    al, be = np.arcsin(np.sqrt(q)), np.pi/2-np.arcsin(np.sqrt(eps)); mid, kap = (al+be)/2, (be-al)/2
    R = lambda t: np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]])
    G = []                                                                # row gate for each cell level
    for i in range(d):
        g = np.eye(1)
        for j in range(M): g = np.kron(g, R(kap if i == j else -kap))      # exp(-i kap (2n-1) Y)
        G.append(g)
    G = np.array(G); blank = np.eye(1)[0]
    for _ in range(M): blank = np.kron(blank, [np.cos(mid), np.sin(mid)])
    yb = np.eye(1)[0].astype(complex)                                     # rows prepared in the contact's own eigenstate: nothing is written
    for _ in range(M): yb = np.kron(yb, np.array([1, 1j])/np.sqrt(2))
    pk = np.append(np.ones(M)/np.sqrt(M), 0); s1, s2 = src if src else (pk, pk)
    v = np.einsum('a,b,c,d,e,f,g->abcdefg', s1, s2, *([yb]*4 if yblank else [blank]*4), blank).astype(complex)
    con = lambda c, r, dag: (lambda v: np.moveaxis(np.einsum('iab,ib...->ia...' if not dag else 'iba,ib...->ia...', G, np.moveaxis(v, (c, r), (0, 1)), optimize=True), (0, 1), (c, r)))
    ph = lambda v: v*(z**x1)[:, None, None, None, None, None, None]*(z**x2)[None, :, None, None, None, None, None]
    two = lambda f, g: (lambda v: g(f(v)))
    wc = {'P': 1, 'Q': 0}[model]                                          # THE ONLY DIFFERENCE: W touches cell 2 or cell 1
    U = [(ph, ph)]+[(two(con(0, a, 0), con(1, b, 0)), two(con(0, a, 1), con(1, b, 1))) for a, b in ((2, 4), (3, 5))]
    U += [(con(wc, 6, 0), con(wc, 6, 1)), ((lambda v: v.swapaxes(0, 1)),)*2]
    J = [np.sqrt((t+1)*(N-t))/2 for t in range(N)]
    psi = np.zeros((N+1,)+v.shape, complex); psi[0] = v
    def H(p):
        o = np.zeros_like(p)
        for t in range(N): o[t+1] += J[t]*U[t][0](p[t]); o[t] += J[t]*U[t][1](p[t+1])
        return o
    term = psi; out = psi.copy()
    for k in range(1, 48): term = H(term)*(-1j*np.pi/k); out += term
    assert close(np.linalg.norm(out[N]), 1, 1e-7)                          # delivered with probability one at the deadline
    return out[N]*(1j)**N
def red(v, keep):
    r = np.moveaxis(v, keep, range(len(keep))); r = r.reshape(int(np.prod(r.shape[:len(keep)])), -1); return r
def dist(v, w, keep):     # trace distance of reduced states from purifications, via the small Gram matrix
    X = np.hstack([red(v, keep), red(w, keep)]); n = X.shape[1]//2
    if X.shape[0] <= X.shape[1]: return tn(X[:, :n]@X[:, :n].conj().T-X[:, n:]@X[:, n:].conj().T)
    R = np.linalg.qr(X, mode='r'); return tn(R[:, :n]@R[:, :n].conj().T-R[:, n:]@R[:, n:].conj().T)
R2, R1 = [1, 2, 3], [0, 4, 5]                                              # full receiving coalitions at L2 and at L1
for eps, q, tag in ((1e-14, 0, "ideal"), (1/64, 0, "e=1/64,q=0"), (1/64, 1/64, "e=q=1/64")):
    u = ov(eps, q); V = {(m, a, b): Evolve(m, 2, eps, q, a, b) for m in 'PQ' for a, b in ((0, 0), (1, 0), (0, 1))}
    row = {m: (dist(V[m, 0, 0], V[m, 1, 0], R2), dist(V[m, 0, 0], V[m, 0, 1], R1)) for m in 'PQ'}
    noA = {m: (dist(V[m, 0, 0], V[m, 1, 0], [1, 3]), dist(V[m, 0, 0], V[m, 0, 1], [0, 5])) for m in 'PQ'}
    noS = {m: dist(V[m, 0, 0], V[m, 1, 0], [2, 3]) for m in 'PQ'}
    mm = max(dist(V['P', *s], V['Q', *s], [0, 1, 3, 5]) for s in ((0, 0), (1, 0), (0, 1)))
    full = dist(V['P', 0, 0], V['Q', 0, 0], [0, 1, 2, 3, 4, 5]) if tag == "ideal" else float('nan')
    print(f"M=2 {tag:11s} u={u:.4f} | full (1->2,2->1): P=({row['P'][0]:.4f},{row['P'][1]:.4f}) Q=({row['Q'][0]:.4f},{row['Q'][1]:.4f}) | without Alice P=({noA['P'][0]:.4f},{noA['P'][1]:.4f}) Q=({noA['Q'][0]:.4f},{noA['Q'][1]:.4f}) | rows only {noS['P']:.1e} | P vs Q without Alice {mm:.4f}")
    assert close(row['P'][0], 1, 1e-6) and close(row['P'][1], u, 1e-6) and close(row['Q'][0], u, 1e-6) and close(noA['P'][0], u, 1e-6) and close(noA['P'][1], u*u, 1e-6)
    everyone = dist(V['Q', 0, 0], V['Q', 1, 0], [1, 2, 3, 6]); assert close(everyone, 1, 1e-6)
    if tag != "ideal":   # named and quiet interventions agree exactly between models for everybody but W
        E3 = np.eye(3); mx = 0
        for a in range(3):
            for b in range(3):
                mx = max(mx, dist(Evolve('P', 2, eps, q, 0, 0, (E3[a], E3[b])), Evolve('Q', 2, eps, q, 0, 0, (E3[a], E3[b])), [0, 1, 2, 3, 4, 5]))
        print(f"      named/quiet pairs, all accessible systems, P vs Q: {mx:.1e}; Q with W added back: {everyone:.4f}"); assert mx < 1e-6
# held-out blank test: rows prepared so they cannot record; now each port ALONE is read
for eps, q in ((1/64, 0), (1/64, 1/64)):
    u = ov(eps, q); g = {}
    for m in 'PQ':
        v0, v1, v2 = (Evolve(m, 2, eps, q, *s, None, True) for s in ((0, 0), (1, 0), (0, 1)))
        g[m] = (dist(v0, v1, [1]), dist(v0, v2, [0]))
    print(f"M=2 e={eps:.4f},q={q:.4f} blank test, one port alone (1->2,2->1): P=({g['P'][0]:.4f},{g['P'][1]:.4f}) Q=({g['Q'][0]:.4f},{g['Q'][1]:.4f})")
    assert close(g['P'][0], 1, 1e-6) and close(g['P'][1], u, 1e-6) and close(g['Q'][0], u, 1e-6)
# larger M: effective slot matrices (exact because S keeps |i m_i m_i> orthonormal)
def eff(M, u): c = np.ones((M, M))/M; return u*c+(1-u)*np.eye(M)/M
def sg(M, r): z = np.array([1]*(M//2)+[-1]*(M//2)); return r*np.outer(z, z)
print("  M  records     P(1->2)  P(2->1)  noAlice P(1->2) P(2->1) | P vs Q: noAlice  full")
for M in (2, 4, 8):
    for eps, q in ((0, 0), (1/64, 0), (1/64, 1/64)):
        u = ov(eps, q); D = lambda t: tn(eff(M, t)-sg(M, eff(M, t)))
        cmp_ = lambda a: tn(np.kron(eff(M, a), eff(M, a*u))-np.kron(eff(M, a*u), eff(M, a)))
        print(f"  {M}  {eps:.4f},{q:.4f} {D(1):.4f}   {D(u):.4f}   {D(u):.4f}  {D(u*u):.4f}            | {cmp_(u):.4f}   {cmp_(1):.4f}   ceiling 2u(1-u)(1-1/M)={2*u*(1-u)*(1-1/M):.4f}")
        assert cmp_(u) <= 2*u*(1-u)*(1-1/M)+1e-12 and close(D(u*u), u*u)
# local Fourier readings plus classical messages find x; coherent joint test disturbs the address less at large M
for M in (2, 4, 8, 128):
    z = np.array([1]*(M//2)+[-1]*(M//2)); p0 = abs(np.fft.fft(z)/M)[0]**2
    c = np.ones(M)/np.sqrt(M); Pc = np.outer(c, c); i = np.eye(M)[0]
    ok = abs((Pc@i)[0])**2+abs(((np.eye(M)-Pc)@i)[0])**2
    print(f"  M={M}: local Fourier + classical messages gap {1-p0:.3f} (address then gone: error {1-1/M:.3f}); joint |C><C| test gap 1, address error {1-ok:.4f} = 2(M-1)/M^2")
    assert close(1-ok, 2*(M-1)/M**2)

# exact price of a gap g in the which-half record on NAMED slots: (1-sqrt(1-g^2))/M, attained by a weak C/D reading
for M in (2, 4, 16):
    h = M//2; pp = np.r_[np.ones(h), np.zeros(h)]/np.sqrt(h); pm = pp[::-1].copy(); C, Dm = (pp+pm)/np.sqrt(2), (pp-pm)/np.sqrt(2)
    rest = np.eye(M)-np.outer(C, C)-np.outer(Dm, Dm)
    for g in (.25, 1.):
        a, b = np.sqrt((1+g)/2), np.sqrt((1-g)/2); K = [a*np.outer(C, C)+b*np.outer(Dm, Dm)+rest/np.sqrt(2), b*np.outer(C, C)+a*np.outer(Dm, Dm)+rest/np.sqrt(2)]
        assert np.allclose(sum(k.T@k for k in K), np.eye(M))
        G = np.linalg.norm(K[0]@C)**2-np.linalg.norm(K[0]@Dm)**2
        dl = np.mean([sum((k[h:, i] if i < h else k[:h, i])@(k[h:, i] if i < h else k[:h, i]) for k in K) for i in range(M)])
        ad = np.mean([1-sum(k[i, i]**2 for k in K) for i in range(M)])
        assert close(G, g) and close(dl, (1-np.sqrt(1-g*g))/M)
        print(f"  M={M:2d} gap {g}: which-half error {dl:.4f} = (1-sqrt(1-g^2))/M, address error {ad:.4f}")
worst = -9
for _ in range(3000):    # random two-outcome instruments cannot beat it
    M = int(rng.choice([2, 4])); h = M//2; Q = np.linalg.qr(rng.normal(size=(3*M, M))*np.exp(rng.normal())+np.vstack([np.eye(M)*rng.exponential(4)]*3))[0]
    K = [Q[:M], Q[M:2*M], Q[2*M:]]; C = np.ones(M)/np.sqrt(M); Dm = np.r_[np.ones(h), -np.ones(h)]/np.sqrt(M)
    G = .5*sum(abs(np.linalg.norm(k@C)**2-np.linalg.norm(k@Dm)**2) for k in K)
    dl = np.mean([sum(np.linalg.norm(k[h:, i] if i < h else k[:h, i])**2 for k in K) for i in range(M)]); x = min(.5, M*dl/2)
    worst = max(worst, G-2*np.sqrt(x*(1-x)))
print(f"  random instruments: max(gap - 2sqrt(x(1-x)), x=min(1/2,M delta/2)) = {worst:.4f}"); assert worst < 1e-9

print("== 3. TIME ==")
def J(f): # f(x, r) -> tuple of shares; returns law over shares per x
    o = []
    for x in (0, 1):
        d = {}
        for r in (0, 1): d[f(x, r)] = d.get(f(x, r), 0)+.5
        o.append(d)
    return o
tv = lambda o: .5*sum(abs(o[0].get(k, 0)-o[1].get(k, 0)) for k in set(o[0]) | set(o[1]))
sub = lambda o, k: [{t: sum(v for s, v in d.items() if tuple(s[i] for i in k) == t) for t in {tuple(s[i] for i in k) for s in d}} for d in o]
m1, m2 = J(lambda x, r: (r, r ^ x)), J(lambda x, r: (r ^ x, r)); assert m1 == m2
print(f"sealed pair: D_A={tv(sub(m1,[0]))} D_B={tv(sub(m1,[1]))} D_AB={tv(m1)}; writing x into A or into B gives the same joint law: {m1==m2}")
late = J(lambda x, r: (r, r ^ x)); print(f"late-only: sealed D(T)={tv(sub(late,[0]))}, message alone {tv(sub(late,[1]))}, at reunion {tv(late)}")
padA = [abs((r ^ 0)-(r ^ 1)) for r in (0, 1)]                             # fix the pad: if x was written into A, A alone now shows it
print(f"fix the pad r (held out): share holding r^x moves by {padA}, share holding r moves by [0, 0] -> locus identified by intervening on the pad")
R_ = {x: {r: .5 for r in (0, 1)} for x in (0, 1)}                         # R holds a fair r whatever x is
un = .5*sum(abs(R_[0][r]-R_[1][r]) for r in (0, 1)); po = {x: {r: float(r == x) for r in (0, 1)} for x in (0, 1)}
print(f"postselect r=x: unconditional {un}, conditional {.5*sum(abs(po[0][r]-po[1][r]) for r in (0,1))}, accepted 1/2 | common cause x=r: observed 1, under do(x) {un}")
# two-setting tag: x before the seal, y after it; honest sealed pair answers x, late route answers y (or replays x)
print("tag test: sealed pair gap in (x,y)=(1,0); fresh late route (0,1); late route that remembers x (1,0) -> NOT excluded by statistics")

print("== 4. COMPOSITION ==")
b = .75; T = lambda b: np.array([[(1+b)/2, (1-b)/2], [(1-b)/2, (1+b)/2]])
for n in (1, 2, 3, 5): K = np.linalg.matrix_power(T(b), n); assert close(.5*abs(K[0]-K[1]).sum(), b**n)
print(f"relay margins b^n for b=.75: {[round(b**n,4) for n in (1,2,3,5)]}; threshold .75 fails at two links, falls below a=1/64 at n={int(np.ceil(np.log(1/64)/np.log(b)))}")
err = lambda k: sum(comb(k, j)*((1+b)/2)**(k-j)*((1-b)/2)**j for j in range(k//2+1, k+1))
for k in (1, 3, 5, 9, 15): print(f"   repeat each link {k:2d}x with majority: link margin {1-2*err(k):.6f}, ten links {(1-2*err(k))**10:.4f}")
print("non-relay: x1->bit p of L2, L2 sends bit q: D12=1 D23=1 D13=0. Setting-dependent wiring: 1->2 when k=0, 2->1 when k=1: union is a 2-cycle.")
# quantum product form a+b-ab
worst = -9
for _ in range(20000):
    a0, a1, b0, b1 = (rstate(2, 1+int(rng.integers(2))) for _ in range(4)); a, bb = tn(a0-a1), tn(b0-b1)
    worst = max(worst, tn(np.kron(a0, b0)-np.kron(a1, b1))-(a+bb-a*bb))
print(f"quantum product pairs: max D-(a+b-ab) over 20000 = {worst:.4f}")
print("ALL ASSERTIONS PASSED")
