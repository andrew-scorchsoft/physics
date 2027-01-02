#!/usr/bin/env python3
"""D390 CYLINDER-EIGHT, longer integrals and the shared engine for check_cylinder_eight.py (correlators: cyl_engine.py).
Every theta and lambda is a CLOSED line Im u in [0,T) at its own Re u in (0,1); the photons sit at Re u = 0 ~ 1.  The order of the lines is radial order
in the closed channel.  Pictures alternate -1/2,+1/2 along that order, so every cut has picture -1 (NS) or -1/2, -3/2 (R).
usage: long_cylinder_eight.py bottom6 | one SEED | tt SEED | four SEED | total one tt four      (results of each seed are kept in $CYL8OUT or .)
two photons and eight lambda, integrated over every line, photon 2 and X:  one = one theta on the edge and three round photon 1;
tt = two top photons, each with one theta on the edge and three round it;  four = four theta on the edge.   A seed of four takes 10 to 14 minutes, the others under five."""
import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cyl_engine import *
import cyl_engine
cyl_engine.ghost.__defaults__ = (4, .004)
from math import factorial

P4 = (0, 1, 2, 3); AMP = .9                                       # k2 = AMP in the engine's fixture
L8 = [(0, 1), (1, 1), (2, 1), (3, 1), (0, -1), (1, -1), (2, -1), (3, -1)]       # lambda labels: 0..3 = (A,+), 4..7 = (A,-)
TH = [(0, 1), (1, 1), (2, 1), (3, 1), (1, -1)]                                  # theta labels
KT = 1.3; k1one = V((0, -1, KT))


def cm(terms): return [(c*eps(E8(c=1), q), q+E8(c=1), i, t) for c, q, i, t in terms]       # c times a vertex
GA1 = cm(lam(0, -1)); GA3 = lam(1, 1); K1 = -np.exp(.25j*np.pi)                            # top photon with three theta round it; disc constant


def raiseK(terms, k):
    """changer on a D3 gaugino with momentum k: raiseR plus the k.psi term (finite because the state is on shell)"""
    out = raiseR(terms)
    for c, q, ins, _ in terms:
        for i, s in PS:
            x = k[i, 0 if s > 0 else 1]; p = psi(i, s, 1)
            if abs(x) > 1e-13: assert abs(dot(p, q)-1) < 1e-9; out.append((c*PX*(-1j*AL)*x*eps(p, q), p+q, ins, ''))
    return out


def gl(a, b, n): x, w = np.polynomial.legendre.leggauss(n); return (a+b)/2+(b-a)/2*x, (b-a)/2*w
def nodes(segs): L = [gl(*s) for s in segs]; return np.concatenate([a for a, _ in L]), np.concatenate([b for _, b in L])
def parity(p): return (-1)**sum(p[j] > p[i] for i in range(len(p)) for j in range(i))


GEN = {(7, 16001): 6885, (8, 16001): 13445, (9, 16001): 12224, (8, 64007): 51524, (9, 64007): 532}
def lattice(n, N, rng):
    """randomly shifted rank-1 (Korobov) lattice"""
    a = GEN.get((n, N)) or {1009: 76, 2003: 286, 4001: 722, 8009: 1206, 16001: 2833, 32003: 6229, 64007: 12543}[N]
    return (np.outer(np.arange(N), np.array([pow(a, j, N) for j in range(n)]))/N+rng.random(n)) % 1


def place(n, first, inn=.4, E=1.2):
    """Re u of the lines: a (-,+) pair is kept closer than a (+,-) pair; E is the gap next to the photons"""
    w = np.array([E]+[inn if (i+first) % 2 == 0 else 1. for i in range(n-1)]+[E]); return np.cumsum(w/w.sum())[:-1]


def amp(X, hs, order, N, seed, V1, k1=None, photon2=None, S=2., first=0, pics=None, pos=None, chi=None, sector=None):
    """closed-trace amplitude: order = [('t',i) or ('l',i)], integrated over all line times (and photon 2); one value for each h in hs"""
    n = len(order); T = X/2/np.pi; rng = np.random.default_rng(seed); two = photon2 is not None
    pics = pics or ''.join('-+'[(i+first) % 2] for i in range(n)); pos = place(n, first) if pos is None else pos
    x = lattice(n+two, N, rng); z1 = np.asarray(0j); k1 = k1of(S) if k1 is None else k1; w = np.full(N, 1/N)
    if two: v = x[:, 0]; y = 1j*T*v*v*(3-2*v); w = w*6*v*(1-v)*T; tb = (y+1j*T)/2+.031
    else: tb = np.asarray(.5j*T+.03)
    ops = [(B, tb), (V1, z1)]+([(photon2, y)] if two else [])
    for (c, j), p, q, t in zip(order, pics, pos, x.T[two:]):
        u = lam(*L8[j]) if c == 'l' else theta(*TH[j]); ops.append((raiseR(u) if p == '+' else u, q+1j*T*t))
    geo = ({}, {}, {}); out = []; nt = sum(c == 't' for c, _ in order)
    for h in hs:
        cy = Cyl(X, h, [(k1, z1)]+([(k2, y)] if two else []), chi=chi_of(h) if chi is None else chi)
        f = corr(cy, ops, .123+.05j, per=True, geo=geo)
        out.append(sum(s*np.sum(g*w) for s, g, c in zip(cy.sg, f, CH) if sector is None or c[1] == sector))
    return np.array(out)*parity([j+10*(c == 'l') for c, j in order])*(2*T)**n/(2*np.pi)**nt


ls = lambda lo: [('l', i) for i in lo]
V2 = lambda a=0.: ph0(V((1, -1, 1.), (0, 1, a)), k2)                            # bottom photon 2, gauge shift a
def lr(th_, mid):
    """a broken charge on the D(-1) state is (leftmost + rightmost)/2; the last theta is outermost"""
    o = [mid]
    for t in th_: o = [q for m in o for q in ([t]+m, m+[t])]
    return o


def bottom1(X, hs, lo, N, seed=1, **k): return amp(X, hs, ls(lo), N, seed, ph0(B1, k1one, 1), k1one, **k)
def top1(X, hs, lo, N, seed=1, **k): return np.mean([amp(X, hs, o, N, seed, ph0(T1, k1one, 1), k1one, **k) for o in lr([('t', i) for i in range(4)], ls(lo))], axis=0)/(-1j*KT**2)
def bottom2(X, hs, lo, N, seed=1, S=2., a=0., **k): return amp(X, hs, ls(lo), N, seed, ph0(B1, k1of(S), 1), photon2=V2(a), S=S, **k)
def one2(X, hs, lo, N, seed=1, S=2., a=0., **k): return np.mean([amp(X, hs, o, N, seed, GA1, photon2=V2(a), S=S, first=1, **k) for o in lr([('t', 0)], ls(lo))], axis=0)/K1
def four2(X, hs, lo, N, seed=1, S=2., a=0., **k): return np.mean([amp(X, hs, o, N, seed, ph0(T1, k1of(S), 1), photon2=V2(a), S=S, **k) for o in lr([('t', i) for i in range(4)], ls(lo))], axis=0)/(-1j*(S/(AL*KB))**2)
def tt2(X, hs, lo, N, seed=1, S=2., **k): return np.mean([amp(X, hs, o, N, seed, GA1, photon2=raiseK(GA3, k2), S=S, **k) for o in lr([('t', 0), ('t', 4)], ls(lo))], axis=0)/(-1j)


def sym(minus): return [tuple(q[1] for q in o) for o in lr(ls(minus), ls(P4))]   # lambda average dictated by the D(-1) state; the four (A,+) anticommute
def level(nm=20):
    """g_N: coefficient of b^4 q^N in [theta1(J)/theta2(J)]^2 (normalised to b^2), b = tan(pi J), q = exp(-4 pi^2/X)  (flux kernel, D347)"""
    import mpmath as mp
    mp.mp.dps = 30; n = 32; r = mp.mpf('.25')
    k = lambda q: mp.taylor(lambda b: (lambda J: (mp.jtheta(1, mp.pi*J, q)/mp.jtheta(2, mp.pi*J, q)*mp.jtheta(2, 0, q)/mp.jtheta(1, 0, q, 1))**2)(mp.atan(b)/mp.pi), 0, 4)[4]
    v = [k(mp.sqrt(r*mp.expjpi(mp.mpf(2*j)/n))) for j in range(n)]
    return [float(mp.re(sum(v[j]*mp.expjpi(-mp.mpf(2*j*m)/n) for j in range(n))/n/r**m)) for m in range(nm)]


def run_bottom6(N=16001):                                        # N=32003 with this generator has a short dual vector: wrong for one order (seed-dependent)
    g = level(); out = {}
    for h, segs in ((2., [(1.2, 4, 6), (4, 9, 7), (9, 17, 5)]), (3., [(1.2, 4, 6), (4, 11, 8)])):
        for first in (0, 1):
            b = p = 0; sp = []
            for X, w in zip(*nodes(segs)):
                u = np.mean([bottom1(X, (h,), lo, N, 3, first=first)[0] for lo in sym((4, 5))]); m = h*X**2*np.exp(-h*X)*sum(n*c*np.exp(-4*np.pi**2*n/X) for n, c in enumerate(g))
                b += w*u; p += w*m; sp.append((u/m).real)
            out[h, first] = b/p; print('h=%g first picture %s: integrated / D347 =' % (h, '-+'[first]), b/p, ' pointwise range', min(sp), max(sp), flush=True)
    v = np.array(list(out.values())); print('relative spread over h and pictures', np.max(abs(v/v.mean()-1))); assert np.max(abs(v/v.mean()-1)) < 5e-4


ORA = (4, 5, 0, 1, 2, 3, 6, 7); ORB = P4+(4, 5, 6, 7); HS = (3., 4.5); OUT = os.environ.get('CYL8OUT', '.')
CASES = dict(one=(one2, ORB, 16001, dict(S=3., a=.7)), tt=(tt2, ORA, 8009, dict(S=3., first=1)), four=(four2, ORA, 8009, dict(S=3.)))
HK = dict(one=HS, tt=(5., 7.), four=(5., 7.))                       # noise grows with X, so the harder rows are run where the integral sits at X = 2.5 to 5


def xgrid(seed, lo=1.1, hi=7.6, m=10):
    """randomly shifted trapezoid rule after X = lo+(hi-lo) v^2(3-2v): unbiased over the shift, so the scatter between seeds includes the X quadrature"""
    v = (np.arange(m)+np.random.default_rng(1000+seed).random())/m; return lo+(hi-lo)*v*v*(3-2*v), (hi-lo)*6*v*(1-v)/m


def run(kind, seed):
    f, lo, N, k = CASES[kind]; kb = {a: b for a, b in k.items() if a != 'first'}; hs = HK[kind]; X, w = xgrid(seed, m=8 if kind == 'one' else 10); t = []; b = []; t0 = time.time()
    for i, x in enumerate(X):
        t.append(f(x, hs, lo, N, 31*seed+i, **k)); b.append(np.mean([bottom2(x, hs, lo, 16001, 7000+31*seed+i+500*j, **kb) for j in range(2)], axis=0))
        print(kind, seed, 'X=%.3f density ratio top/bottom' % x, np.round(t[-1]/b[-1], 4), '%.0f s' % (time.time()-t0), flush=True)
    t = np.array(t); b = np.array(b); np.savez('%s/%s_%d.npz' % (OUT, kind, seed), X=X, w=w, t=t, b=b); print('   this seed: integrated ratio - 1', (w@t)/(w@b)-1, flush=True)


def total(kind):
    import glob
    R = [np.load(f) for f in sorted(glob.glob('%s/%s_*.npz' % (OUT, kind)))]; t = np.array([r['w']@r['t'] for r in R]); b = np.array([r['w']@r['b'] for r in R]); n = len(R)
    d = t-b; r = d.mean(0)/b.mean(0); e = np.std(d, axis=0, ddof=1)/np.sqrt(n)/abs(b.mean(0)); q = np.concatenate([(r_['t']/r_['b']).real for r_ in R])
    print(kind, n, 'seeds; h =', HK[kind], ' integrated top/bottom - 1 =', r, '+-', e, ' density ratio ranges over', q.min(0), q.max(0)); return r, e


if __name__ == '__main__':
    what = sys.argv[1] if len(sys.argv) > 1 else ''
    if what == 'bottom6': run_bottom6()
    elif what in CASES and len(sys.argv) > 2: run(what, int(sys.argv[2]))
    elif what == 'total': [total(k) for k in sys.argv[2:]]
    else: print(__doc__)
