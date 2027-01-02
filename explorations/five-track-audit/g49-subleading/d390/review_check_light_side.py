#!/usr/bin/env python3
"""Hostile check of LIGHT-SIDE.md.  About a minute, one process.  Correlators: cyl_engine.py (the authors' engine), but the tests are new.
`review_check_light_side.py long X N seed... ` repeats the long dressed runs quoted in the review (about 160 s per order at N=64007).
`... point X N` and `... cell v N` give the cluster test at larger N, with one photon, or with photon 2 at height v of the circumference (X=3.4).
`review_check_light_side.py eight X N` gives the averaged eight-lambda bare density over the fixed-order H."""
import os, sys, time, itertools
t0 = time.time(); D = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [D, os.path.join(D, 'edge_test')]
from long_cylinder_eight import *
import long_cylinder_eight as LC, cyl_engine
import mpmath as mp
from scipy.special import gammainc, gamma
from gform import g_form
PI = np.pi; Q = lambda X: np.exp(-4*PI**2/X); amax = lambda a: float(np.max(np.abs(a)))
LC.GEN.update({(10, 16001): 974, (10, 64007): 61238})               # chosen by a merit function that never sees the integrand
Hb = lambda X: -(2*PI)**11/2*float(g_form(X))*X/2/PI
UNIT = -2026.1*(1+1j)                                                # the page's six-lambda unit: Omega = UNIT h X^4 e^{-hX} for order 0..5
def say(nm, x, lo, hi): print('%-118s %.4g   [%.0f s]' % (nm, x, time.time()-t0), flush=True); assert lo <= x <= hi, (nm, x, lo, hi)


def kern(p, nm=6):
    """coefficients of b^p q~^N in [theta1(J)/theta2(J)]^2, b = tan(pi J): D347's flux kernel"""
    mp.mp.dps = 30; n = 20; r = mp.mpf('.25')
    k = lambda q: mp.taylor(lambda b: (lambda J: (mp.jtheta(1, mp.pi*J, q)/mp.jtheta(2, mp.pi*J, q)*mp.jtheta(2, 0, q)/mp.jtheta(1, 0, q, 1))**2)(mp.atan(b)/mp.pi), 0, p)[p]
    v = [k(mp.sqrt(r*mp.expjpi(mp.mpf(2*j)/n))) for j in range(n)]
    return np.array([float(mp.re(sum(v[j]*mp.expjpi(-mp.mpf(2*j*m)/n) for j in range(n))/n/r**m)) for m in range(nm)])
G4, G6 = kern(4), kern(6); NN = np.arange(6)
K6 = lambda X, h: h*X**2*np.exp(-h*X)*np.sum(NN*G4*Q(X)**NN)         # one photon, six lambda
S4 = sym((4, 5)); hs = np.array([.3, 1.])


def point(X, hs, lo, tl, N, seed=1, bare=False, base=.0016, q=2.2, y=None, wide=False):
    """dressed cluster (two X0 and four bare theta on circles round photon 1, SWY (3.8)) or the bare photon, at FIXED lambda positions"""
    cyl_engine.ghost.__defaults__ = (4, base/4); nl = len(lo); T = X/2/PI; z1 = np.asarray(0j); k = k1one if y is None else k1of(1.); w = 1.
    g = np.cumsum([0]+[1.3 if i % 2 == 0 else 1. for i in range(nl-1)]); pos = .16+.68*g/g[-1]; ops = [(ph0(B1 if bare else T1, k, 1), z1)]
    if not bare:
        x = lattice(6, N, np.random.default_rng(seed)); R = [base*q**m for m in range(6)]
        ops += [(XF, R[m]*np.exp(2j*PI*x[:, 4+i])) for i, m in enumerate((0, 4))]
        for b, (m, i) in enumerate(zip((1, 2, 3, 5), (3, 2, 1, 0))): e = R[m]*np.exp(2j*PI*x[:, b]); w = w*e; ops.append((theta(*TH[i]), e))
    mom = [(k, z1)]
    if y is not None: y = np.asarray(y, complex); ops.append((V2(), y)); mom.append((k2, y))
    ops += [(raiseR(lam(*L8[j])) if b % 2 else lam(*L8[j]), np.asarray(pos[b]+1j*T*tl[b])) for b, j in enumerate(lo)]; tb = np.asarray(.5j*T+.031 if y is None else (y+1j*T)/2+.031)
    r = np.array([sum(s*np.mean(w*f*np.ones(1 if bare else N)) for s, f in zip(SG, corr(Cyl(X, h, mom, chi=chi_of(h)), [(B, tb)]+ops, .223+.05j, per=True, geo=({}, {}, {})))) for h in hs])
    cyl_engine.ghost.__defaults__ = (4, .004); kk = KT**2 if y is None else (1/(AL*KB))**2
    return r*parity(lo) if bare else r*parity([3, 2, 1, 0]+[j+10 for j in lo])/(-1j*kk)


if len(sys.argv) > 1:
    X = float(sys.argv[2]); N = int(sys.argv[3])
    if sys.argv[1] == 'long':
        u = hs*X**3*np.exp(-hs*X)*UNIT; b = np.array([bottom1(X, hs, o, 8009, 3) for o in S4])/u
        for s in map(int, sys.argv[4:]):
            for k, o in enumerate(S4):
                d = np.mean([amp(X, hs, q, N, s, ph0(T1, k1one, 1), k1one, pos=place(10, 0, .9, 1.2)) for q in lr([('t', i) for i in range(4)], ls(o))], axis=0)/(-1j*KT**2)/u
                print('X', X, 'N', N, 'seed', s, 'order', k, 'dressed - massless', d-(.5 if k in (1, 2) else 1.)*(4-hs*X), 'bare', b[k].real, '%.0f s' % (time.time()-t0), flush=True)
    elif sys.argv[1] in ('point', 'cell'):
        one = sys.argv[1] == 'point'; o = S4[3] if one else ORA; tl = np.random.default_rng(3).random(len(o)); y = None if one else 1j*3.4/2/PI*X; XX = X if one else 3.4
        print(sys.argv[1], X, 'dressed/bare', point(XX, hs, o, tl, N, y=y)/point(XX, hs, o, tl, 1, bare=True, y=y), 'circle radii .0016 to .0825' + ('' if one else ', |y|=%.4f' % abs(y)))
    else:
        h2 = np.array([0., 1.]); r = np.mean([bottom2(X, h2, o, N, 1, S=1.) for o in sym((4, 5, 6, 7))], axis=0)*np.exp(X*h2); print('X', X, 'average of 16 over H', r/Hb(X), 'divided by q~', r/Hb(X)/Q(X))
    sys.exit()

# ---------- 1. the averaging rule and the yardstick
def halves(lines):                                                   # exp(lambda Q')|D>: each charge is (leftmost + rightmost)/2 of what is already there
    o = [()]
    for c in lines: o = [q for m in o for q in ((c,)+m, m+(c,))]
    return o
X = 3.5; full = [q[::1] for q in halves(range(6))]; val = {}
for o in full: val[o] = val.get(o) if o in val else bottom1(X, hs, o, 2003, 2)
a64 = np.mean([val[o] for o in full], axis=0); a4 = np.mean([bottom1(X, hs, o, 2003, 2) for o in S4], axis=0)
say('1 six lambda, X=3.5: all 64 left/right orders (32 distinct) against the 4 orders with (A,+) fixed', amax(a64/a4-1), 0, 2e-3)
c0 = bottom1(3., hs, S4[3], 4001, 3)/np.array([K6(3., h) for h in hs]); c0 = c0.mean(); w = []
for X in (3., 4., 5.):
    bv = np.array([bottom1(X, hs, o, 4001, 3) for o in S4]); k = c0*np.array([K6(X, h) for h in hs]); one = bv[3]/k; av = bv.mean(0)/k
    law = 1-np.array([np.sum(G4*Q(X)**NN*(4*X+4*PI**2*NN-h*X*X))/np.sum(NN*G4*Q(X)**NN) for h in hs])/(64*PI**2)
    w.append((amax(one-1), amax(av.real/law-1), amax(av.real-1))); print('   X=%.0f: order 0..5 / D347' % X, one.round(5), ' average / D347', av.round(4), ' law', law.round(4))
w = np.array(w); say('   order 0..5 against D347 at fixed X', w[:, 0].max(), 0, 2e-4); say('   the AVERAGE misses D347 at fixed X by', w[:, 2].max(), .05, .12)
say('   average = D347 - (1/64 pi^2) d/dX[h X^4 sum g_N q^N e^{-hX}], left over', w[:, 1].max(), 0, 1e-2)
say('   eight lambda: massless coefficient in D347 (b^6 q^0), so the averaged density has no massless closed level', abs(G6[0]), 0, 1e-4)

# ---------- 2. the light side, lambda positions fixed, cluster resolved exactly
rng = np.random.default_rng(3); m = []
for X, h in ((3.5, [.3, 1.]), (12., [.01, .1])): t = rng.random(6); m.append(amax(point(X, h, S4[3], t, 4001)/point(X, h, S4[3], t, 1, bare=True)-1))
say('2 SWY cluster / bare photon at fixed lambda positions, X=3.5 and 12, N=4001 (1e-7 to 1e-12 at N=16001)', max(m), 1e-9, 2e-3)
def spread(X, h, o, N=4001):
    """mean |bare integrand| over |its mean|, lambda times sampled by a lattice"""
    T = X/2/PI; x = lattice(6, N, np.random.default_rng(4)); pos = place(6, 0); ops = [(B, np.asarray(.5j*T+.03)), (ph0(B1, k1one, 1), np.asarray(0j))]+[(raiseR(lam(*L8[j])) if b % 2 else lam(*L8[j]), pos[b]+1j*T*x[:, b]) for b, j in enumerate(o)]
    f = sum(s*g for s, g in zip(SG, corr(Cyl(X, h, [(k1one, np.asarray(0j))], chi=chi_of(h)), ops, .123+.05j, per=True, geo=({}, {}, {})))); return np.mean(abs(f))/abs(np.mean(f))
say('   |bare integrand| over its mean at X=3.5, largest over orders: turns a pointwise error into an error on the true density', max(spread(3.5, .3, o) for o in S4), 1, 1e5)

# ---------- 3. one photon, six lambda, cylinder placement: LONG, from `long X 64007 seeds`
# keys (X, lambda order, layout); entries [h=0.3, h=1]: real part of dressed - w d/dX(UNIT h X^4 e^{-hX}), w = 1,1/2,1/2,1, in UNIT h X^3 e^{-hX}, one per seed.  Layout B: other lattice, other line spacing
LONG = {(3.5, 0, 'A'): [[0.006295, 0.006039], [0.00562, 0.005385], [0.006163, 0.005915]], (3.5, 0, 'B'): [[0.005965, 0.005695]], (3.5, 1, 'A'): [[0.004661, 0.004748], [0.004567, 0.004652], [0.005006, 0.00509]], (3.5, 1, 'B'): [[0.004067, 0.00415]], (3.5, 2, 'A'): [[0.005774, 0.005616], [0.005059, 0.0049], [0.005749, 0.005591]], (3.5, 3, 'A'): [[0.005586, 0.005389], [0.005665, 0.005475], [0.005634, 0.005436]], (4.0, 0, 'A'): [[0.022924, 0.021772], [0.019728, 0.018717]], (4.0, 0, 'B'): [[0.021297, 0.020062]], (4.0, 1, 'A'): [[0.016308, 0.016739], [0.016128, 0.016545]], (4.0, 1, 'B'): [[0.014481, 0.014887]], (4.0, 2, 'A'): [[0.021149, 0.020439], [0.017746, 0.017019]], (4.0, 3, 'A'): [[0.019845, 0.018962], [0.020286, 0.019452]]}
mn = lambda X, k, l: np.mean(LONG[X, k, l], axis=0)
def rem(X, orders, lay):
    """(k fitted, remainder over true bare density with k from the h-slope, the same with k=3/8).  End term tried: UNIT h e^{-hX} X^4 (w + k sum g_N q~^N)"""
    G = float(np.sum(G4*Q(X)**NN)); N1 = float(np.sum(NN*G4*Q(X)**NN)); q = {k: (8*PI**2*N1/X if k == 3 else (bottom1(X, hs, S4[k], 4001, 3)/(UNIT*hs*X**3*np.exp(-hs*X))).real) for k in orders}
    d = np.mean([np.mean([mn(X, k, l) for l in lay if (X, k, l) in LONG], axis=0)-q[k] for k in orders], axis=0); bm = np.mean([q[k]*np.ones(2) for k in orders], axis=0)
    sl = (d[1]-d[0])/.7; kf = -sl/(G*X); f = lambda k: (d-k*(4*G+4*PI**2*N1/X-hs*X*G))/bm; return kf, f(kf), f(3/8)
for X in (3.5, 4.):
    for nm, o, l in (('order 0..5 only', (3,), 'A'), ('average, layout A', range(4), 'A'), ('average, A and B for orders 0 and 1', range(4), 'AB')):
        kf, r1, r2 = rem(X, o, l); print('3 X=%.1f %-38s k from the h-slope %.3f; remainder/(R bare) at h=0.3, 1: %s;  with k=3/8: %s' % (X, nm, kf, r1.round(3), r2.round(3)))
    say('   averaged remainder (both layouts), k=3/8', amax(r2), 0, .1)

# ---------- 4. which X matter as g_B -> 0
a = lambda g: g/16/PI**3; L = lambda X: X/2/PI; g4 = kern(4, 15)[:12]; hm = lambda g: 3*a(g)**.5*gamma(3)/gamma(3.5)   # <h> under W^9 h^2 exp(-aW^2-hW)
say('4 open-channel law of the flux kernel, sinh^2(l arctan b)/l^2 with l=X/2pi, at X=30: direct closed-level sum over it', float(np.sum(np.arange(12)*g4*Q(30.)**np.arange(12))/(30.**2/4/PI**2*2*L(30.)/3/2/PI)), .99, 1.01)
for g in (1., .1, .01): print('   g_B=%-5g <h>=%.4f  most likely W=%.0f  share of the W integral below 3.4: %.0e, below 6: %.0e;  share of the two-photon eight-lambda strip (X^7 e^{-hX} at h=<h>) below 3.4: %.0e, below 6: %.0e'
                              % (g, hm(g), (3/a(g))**.5, gammainc(3.5, a(g)*3.4**2), gammainc(3.5, a(g)*36), gammainc(8, 3.4*hm(g)), gammainc(8, 6*hm(g))))
say('   share below X=6 at g_B=1', gammainc(8, 6*hm(1.)), 0, 1e-6)

# ---------- 5. "theta never turns a light string into a light string, by symmetry" is false: theta^2 (left singlet, symmetric in A,B) times mubar mu chi^2
x = np.random.default_rng(0).normal(size=(4, 4)); x = x-x.T; t = np.einsum('ac,bd->abcd', x, x); t = t+t.transpose(1, 0, 2, 3)
say('5 size of the invariant chi_AC chi_BD theta^A.theta^B mubar^C mu^D (built from indices only, so covariant)', amax(t), .1, 99)
print('all checks passed in %.0f s' % (time.time()-t0))
