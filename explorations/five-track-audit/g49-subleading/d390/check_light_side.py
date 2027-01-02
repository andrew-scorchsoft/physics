#!/usr/bin/env python3
"""D390 LIGHT-SIDE: lambda orders of the bare photon, SWY's light vertices, and the seam between the cylinder's and SWY's changer placements.
About a minute, one process.  Correlators: cyl_engine.py through long_cylinder_eight.py (unchanged).
`check_light_side.py long6 X N seed...` and `long8 X N seed` repeat the longer seams quoted in the report."""
import os, sys, time, itertools
t0 = time.time(); D = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [D, os.path.join(D, 'edge_test')]
from long_cylinder_eight import *
from gform import g_form
PI = np.pi; KA = 4*PI**2; C0 = 1/(2*PI**4); L8_ = list(L8)
def say(nm, x, lo, hi): print('%-112s %.4g   [%.0f s]' % (nm, x, time.time()-t0), flush=True); assert lo <= x <= hi, (nm, x, lo, hi)
amax = lambda a: float(np.max(np.abs(a)))
Hb = lambda X: -(2*PI)**11/2*float(g_form(X))*X/2/PI                     # edge_test closed form, lambda order B, S=1, e^{-hX} removed
up = lambda u, p: raiseR(u) if p == '+' else u
op = lambda q: lam(*L8[q[1]]) if q[0] == 'l' else theta(*TH[q[1]])


# ---------- 1. the light-string integral with SWY's vertices, exactly.  S = w(h+J)w - 2i chi mu mu + i lambda terms; mu integrated out gives
# det_2(h+J+N/h), N_ab = lambda_aA chi^{AB} lambda_bB.  One photon = part linear in J of -ln det; only chi^{01}=u, chi^{23}=v are non-zero in the fixture.
def light(lams):
    """coefficient of J_{ab} (a,b = -,+) times the given lambdas (A, +-1), as {(power of u, power of v): number}; -ln(1-a.a), a=N+J"""
    idx = {l: i for i, l in enumerate(lams)}
    def mul(x, y):
        r = {}
        for (m, p), c in x.items():
            for (n, q), d in y.items():
                if set(m) & set(n): continue
                s = m+n; sg = (-1)**sum(s[i] > s[j] for i in range(len(s)) for j in range(i+1, len(s))); k = (tuple(sorted(s)), (p[0]+q[0], p[1]+q[1])); r[k] = r.get(k, 0)+sg*c*d
        return {k: c for k, c in r.items() if c}
    add = lambda x, y, f=1: {k: x.get(k, 0)+f*y.get(k, 0) for k in set(x) | set(y)}
    def N(a, b):
        r = {}
        for A, B_, e, p in ((0, 1, 1, (1, 0)), (1, 0, -1, (1, 0)), (2, 3, 1, (0, 1)), (3, 2, -1, (0, 1))):
            if (A, a) in idx and (B_, b) in idx: r = add(r, mul({((idx[A, a],), p): e}, {((idx[B_, b],), (0, 0)): 1}))
        return r
    M = {ab: N(*ab) for ab in ((1, 1), (-1, -1), (1, -1))}; sq = add(mul(M[1, -1], M[1, -1]), mul(M[1, 1], M[-1, -1]), -1)
    full = tuple(range(len(lams))); out = {}; n = len(lams)//2
    for ab in M:                                                         # d/dJ of sum (a.a)^m/m: (a.a)^{m-1} 2 a.J, so N^{2m-1} with 2m-1=n
        if n % 2 == 0: out[ab] = {}; continue
        r = {((), (0, 0)): 2}
        for _ in range((n-1)//2): r = mul(r, sq)
        out[ab] = {p: c for (m, p), c in mul(r, M[ab]).items() if m == full and c}
    return out
four = [L8_[i] for i in (0, 1, 2)]+[(3, -1)]; six = [L8_[i] for i in range(6)]
say('1 light integral, one photon + lambda (1,1,1,-1): number of non-zero couplings, any photon', sum(map(len, light(four).values())), 0, 0)
l6 = light(six); print('   one photon + six lambda: couplings', l6); say('  six lambda is not zero', amax(list(l6[1, 1].values())), 1, 99)

# ---------- 2. lambda orders of the bare photon
X = 2.; hs = np.array([0., 1.]); f = lambda o, N=1009, X=X, s=1, **k: bottom2(X, hs, o, N, s, S=1., **k)*np.exp(X*hs)/Hb(X)
S16 = sym((4, 5, 6, 7)); v = np.array([f(o) for o in S16]).real
say('2 sixteen lambda orders at X=2: largest distance of |bare| from the closed form H', amax(abs(v)-1), 0, 1e-3); say('   number of orders with the sign -H', int((v[:, 0] < 0).sum()), 8, 8)
say('   their average, the D(-1) state prescription, over H', amax(v.mean(0)), 0, 1e-3)
a = [f(ORA, N, 3.5, s, pos=p) for N, s, p in ((16001, 1, None), (8009, 5, None), (16001, 2, place(8, 0, .5, 1.)))]
say('  X=3.5: order A / H - 1 at h=0', float(np.mean([q[0].real for q in a])-1), .002, .0034); say('   spread over two lattices, seeds and line positions', amax(np.ptp(np.array(a).real, axis=0)), 0, 8e-4)
def crossing(X, o, pics, i, N, seed, nc=6, rad=.02):
    """(line i to the right of line i+1) minus (to the left), as a small circle: all other lines integrated, bare photon, S=1"""
    n = len(o); T = X/2/PI; x = lattice(n, N, np.random.default_rng(seed)); q = place(n, 0); v = x[:, 0]; y = 1j*T*v*v*(3-2*v); w = 6*v*(1-v)*T/N; tb = (y+1j*T)/2+.031; z1 = np.asarray(0j)
    it = iter(x.T[1:]); P = [None if m == i else q[m]+1j*T*next(it) for m in range(n)]; e, we = circ(0j, rad, nc); tot = 0
    for a, b in zip(e, we):
        ops = [(B, tb), (ph0(B1, k1of(1.), 1), z1), (V2(), y)]+[(up(lam(*L8[j]), p), P[m] if m != i else P[i+1]+a) for m, (j, p) in enumerate(zip(o, pics))]; g = ({}, {}, {})
        tot = tot+2*PI*b/T*np.array([sum(s*np.sum(r*w) for s, r in zip(SG, corr(Cyl(X, h, [(k1of(1.), z1), (k2, y)], chi=chi_of(h)), ops, .123+.05j, per=True, geo=g))) for h in hs])
    return tot*parity(o)*(2*T)**n*np.exp(X*hs)/Hb(X)
o = list(ORB); p = '-+-+-+-+'; o2 = o[:3]+[4, 3]+o[5:]; p2 = '-+--++-+'
d = f(tuple(o2), 4001, pics=p2)-f(ORB, 4001, pics=p); r = crossing(X, o, p, 3, 2003, 1)
say('  one lambda-lambda crossing (3 past 4): direct jump over H at h=0', float(d[0].real), .15, .25); print('   direct', d.round(5), 'residue', r.round(5)); say('   the same from the residue, difference', amax(d-r), 0, 2e-2)

# ---------- 3. six lambda, one photon: one order is D347's kernel exactly
g = level(); q = []
for X in (3., 5., 7.): q.append(bottom1(X, (1.,), (0, 1, 2, 3, 4, 5), 8009, 3)[0].real*np.exp(X)/X**2/sum(n*c*np.exp(-4*PI**2*n/X) for n, c in enumerate(g)))
say('3 six lambda, one photon, order 0..5: density / D347 kernel, relative spread over X=3,5,7', float(np.ptp(q)/abs(q[0])), 0, 1e-4)

# ---------- 4. the seam.  X(a)-X(b) = Q(xi(a)-xi(b)): D = 4 pi^2 dL/dX, L computed directly with xi and without the b insertion
def geom(o, nl):
    nL = next(i for i, q in enumerate(o) if q[0] == 'l'); nR = len(o)-nL-nl; E = np.array([.05, .08, .11, .14] if nl == 8 else [.04, .065, .09, .115]); g = np.cumsum([0]+[3. if i % 2 == 0 else 1. for i in range(nl-1)])
    return nL, np.concatenate([E[:nL], .2+.6*g/g[-1], (1-E[:nR])[::-1]])
def steps(o, nl):
    """from pictures alternating over all lines (the cylinder) to SWY (3.8): bare theta, two changers beside photon 1, lambda as for the bare photon"""
    n = len(o); nL = geom(o, nl)[0]; h = [i for i in range(n) if i % 2]; w = [nL+i for i in range(nl) if i % 2]; src = [i for i in h if i not in w]; dst = [i for i in w if i not in h]+['p0', 'p1']; cur = set(h); free = []; out = []
    for a, b in zip(src, dst):
        cur.discard(a); out.append((''.join('+' if i in cur else '-' for i in range(n)), tuple(free), a, b))
        if isinstance(b, str): free.append(b)
        else: cur.add(b)
    return out
def seam(X, hs, lo, N, seed, two=False, rp=(.018, .05)):
    """rows: lambda flips, first changer, second changer; sum = what has to be added at the cut, with sign (cylinder placement) minus (SWY placement)"""
    nl = len(lo); T = X/2/PI; k = k1of(1.) if two else k1one; K = ph0(T1, k, 1); acc = np.zeros((3, len(hs)), complex); z1 = np.asarray(0j); n = nl+4; x0 = .123+.05j
    for o in lr([('t', i) for i in range(4)], ls(lo)):
        pos = geom(o, nl)[1]; x = lattice(n+(1 if two else 2), N, np.random.default_rng(seed)); wt = 1/N; P = [q+1j*T*t for q, t in zip(pos, x.T[two:] if two else x.T)]
        if two: v = x[:, 0]; y = 1j*T*v*v*(3-2*v); wt = 6*v*(1-v)*T/N; CC = dict(p0=np.asarray(.022+0j), p1=np.asarray(-.03+0j))
        else: CC = {'p%d' % m: rp[m]*np.exp(2j*PI*x[:, n+m]) for m in (0, 1)}
        for pics, free, a, b in steps(o, nl):
            ops = [(K, z1)]+[(XF, CC[c]) for c in free]+([(V2(), y)] if two else [])+[(up(op(q), p), z) for q, p, z in zip(o, pics, P)]
            for sg, c in ((1, a), (-1, b)):
                ge = ({}, {}, {}); pt = CC[c] if isinstance(c, str) else P[c]
                for m, h in enumerate(hs):
                    cy = Cyl(X, h, [(k, z1)]+([(k2, y)] if two else []), chi=chi_of(h))
                    acc[{'p0': 1, 'p1': 2}.get(b, 0), m] += sg*parity([j+10*(c_ == 'l') for c_, j in o])*sum(s*np.sum(f_*wt*np.ones(N)) for s, f_ in zip(cy.sg, corr(cy, [(XI, pt)]+ops, x0, per=True, geo=ge)))
    return KA*acc*(2*T)**n/(2*PI)**4/16/(-1j*((1/(AL*KB))**2 if two else KT**2))*np.exp(X*np.asarray(hs))
if len(sys.argv) > 3:
    X = float(sys.argv[2]); N = int(sys.argv[3]); h = np.array([.3, 1.])
    for s in map(int, sys.argv[4:]):
        if sys.argv[1] == 'long6': r = seam(X, h, (0, 1, 2, 3, 4, 5), N, s)/h/X**4; print('X', X, 'N', N, 'seed', s, 'L/(h X^4 e^-hX)', r.sum(0), 'parts', r[:, 1], '%.0f s' % (time.time()-t0), flush=True)
        else: lo = (4, 0, 1, 2, 3, 5, 6, 7); r = seam(X, [.5], lo, N, s, two=True)/Hb(X); print('X', X, 'N', N, 'seed', s, lo, 'L/(XH e^-hX)', r.sum(0), 'law', X**2/2/PI**2, 'parts', r[:, 0], '%.0f s' % (time.time()-t0), flush=True)
    sys.exit()
H2 = np.array([.3, 1.]); L8[7] = (3, -1); U = 24*PI**3*KT; lo4 = (0, 1, 2, 7)
for X in (1.5, 2.2):
    e = top1(X, H2, lo4, 1009)*np.exp(X*H2)/U/(X*X*(3-H2*X)); r = seam(X, H2, lo4, 4001, 1)/U/X**3
    print('   X=%.1f: Omega/(U X^3 e^-hX) from the cylinder %s, from the xi seam %s' % (X, e.round(4), r.sum(0).round(4)))
    say('4 lambda (1,1,1,-1), X=%.1f: |seam/Omega - 1|, two h' % X, amax(r.sum(0)/e.mean()-1), 0, 1e-2)
say('   leaving out the last changer must fail', amax(r[:2].sum(0)/e.mean()-1), .1, 99); w = np.array([top1(1.5, H2, q, 1009) for q in ((0, 1, 2, 7), (7, 0, 1, 2))])
say('   lambda averaged as the D(-1) state dictates: what is left of the excess, over one order', amax(w.sum(0))/amax(w), 0, 1e-3); L8[7] = L8_[7]

# ---------- 5. the light side: SWY (3.8), X_0^2 (theta Q)^4/2^4 on photon 1, all theta and both changers on circles round it, everything else as for the bare photon
def swy(X, hs, lo, N, seed, v, bare=False, wrong=False, rp=(.01, .04), rt=(.015, .022, .03, .055)):
    nl = len(lo); T = X/2/PI; k = k1of(1.); y = np.asarray(1j*T*v); z1 = np.asarray(0j); x = lattice(nl+(0 if bare else 6), N, np.random.default_rng(seed)); w = 1.; ops = [(ph0(B1 if bare else T1, k, 1), z1)]
    g = np.cumsum([0]+[2. if i % 2 == 0 else 1. for i in range(nl-1)]); pos = .13+.74*g/g[-1]
    if not bare:
        ops += [(XF, (y if wrong else 0)+rp[m]*np.exp(2j*PI*x[:, nl+4+m])) for m in (0, 1)]
        for b, (r, i) in enumerate(zip(rt, (3, 2, 1, 0))): e = r*np.exp(2j*PI*x[:, nl+b]); w = w*e; ops.append((theta(*TH[i]), e))
    ops += [(V2(), y)]+[(up(lam(*L8[j]), '-+'[b % 2]), pos[b]+1j*T*x[:, b]) for b, j in enumerate(lo)]; ge = ({}, {}, {})
    r = np.array([sum(s*np.mean(w*f_) for s, f_ in zip(SG, corr(Cyl(X, h, [(k, z1), (k2, y)], chi=chi_of(h)), [(B, (y+1j*T)/2+.031)]+ops, .223+.05j, per=True, geo=ge))) for h in hs])*(2*T)**nl
    return r*parity(lo) if bare else r*parity([3, 2, 1, 0]+[j+10 for j in lo])/(-1j*(1/(AL*KB))**2)
X = 2.; h = np.array([.2, 1.]); b = swy(X, h, ORA, 1009, 1, .4, bare=True)
say('5 two photons, eight lambda, X=2, all levels: |SWY-dressed/bare - 1|, two h, one seed (noise about 0.005)', amax(swy(X, h, ORA, 1009, 1, .4)/b-1), 0, .03)
say('   both changers beside the other photon (must fail)', amax(swy(X, h, ORA, 1009, 1, .4, wrong=True)/b-1), 1, 1e9)
print('all checks passed in %.0f s' % (time.time()-t0))
