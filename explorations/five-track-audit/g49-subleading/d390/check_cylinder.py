#!/usr/bin/env python3
"""D390 CYLINDER: the D(-1)/D3 cylinder with theta-dressed photons, spin sum and all ghost terms (engine: cyl_engine.py).
About a minute.  Longer integrals (two tops, six lambda, four theta with far changers): long_cylinder.py."""
import time; t0 = time.time()
from cyl_engine import *
import cyl_engine
cyl_engine.ghost.__defaults__ = (4, .004)


def gl(a, b, n): x, w = np.polynomial.legendre.leggauss(n); return (a+b)/2+(b-a)/2*x, (b-a)/2*w
def nodes(segs): L = [gl(*s) for s in segs]; return np.concatenate([a for a, _ in L]), np.concatenate([b for _, b in L])
def fy(n): x, w = np.polynomial.legendre.leggauss(n); v = (x+1)/2; return v*v*(3-2*v), w/2*6*v*(1-v)
def cm(terms): return [(c*eps(E8(c=1), q), q+E8(c=1), i, t) for c, q, i, t in terms]       # c times a vertex
def say(nm, x, tol):
    print('%-112s %.1e' % (nm, x)); assert x < tol, (nm, x)


KT = 1.3; k1 = V((0, -1, KT)); chig = np.array([[.3, .2], [.2, -.1], [.1, .4]])           # chi^2 = 0.16


def row2(X, top, P, n, per=False, h=.16):
    """one photon, two lambda, 0 or 4 bare theta, everything integrated along the D(-1) edge; every changer at a free point"""
    T = X/2/np.pi; N = 6 if top else 2; ax = []; W = 1.
    for j in range(N):
        s = [1]*N; s[j] = -1; ax.append((.5+1j*T*((np.arange(n)+(.5 if j in (2, 3) else 0))/n)).reshape(s)); W = W*(T/n)/(np.pi if j > 1 else 1)
    z1 = np.asarray(0j); cy = Cyl(X, h, [(k1, z1)], chi=chig)
    o = [(XF, np.asarray(p+0j)) for p in P]+[(B, 1j*T/2), (ph1(T1 if top else B1, 1), z1)]+[(lam(A, 1), ax[A]) for A in (0, 1)]
    o += [(theta(A, 1), ax[2+A]) for A in range(4)] if top else []
    r = np.array([np.sum(q*W) for q in corr(cy, o, .123+.05j, per=True)]); return r if per else np.sum(r*np.array(cy.sg))


def sign_test():
    """spin-structure signs from periodicity only: theta (-1,+1), lambda (+1,+1) under u->u+1, u->u+tau"""
    X = 4.1; cy = Cyl(X, .16, [(k1, np.asarray(0j))], chi=chig); t = cy.tau
    la = [.5+.1j, .5+.33j]; th_ = [.5+.05j, .47+.21j, .5+.44j, .55+.6j]
    def f(la, th_): return np.array(corr(cy, [(XF, q) for q in (.11+.02j, .23-.05j, .31+.1j, -.4)]+[(B, .3j), (ph1(T1, 1), 0j)]
                                         + [(lam(A, 1), u) for A, u in enumerate(la)]+[(theta(A, 1), u) for A, u in enumerate(th_)], .123+.05j, per=True))
    rows = []
    for d in (0, .07, .13j, .05+.02j):
        L = [la[0]+d, la[1]]; b = f(L, th_)
        rows += [f([L[0]+t, L[1]], th_)-b, f([L[0]+1, L[1]], th_)-b, f(L, [th_[0]+t]+th_[1:])-b, f(L, [th_[0]+1]+th_[1:])+b]
    u, s, v = np.linalg.svd(np.array(rows)/np.max(np.abs(rows))); n = v[-1].conj(); n = n/n[0]
    return s, n


s, n = sign_test(); say('1 spin-structure signs: one solution of the periodicity conditions; equal to SG', max(s[-1]/s[0], np.max(abs(n-SG))), 1e-9); assert s[-2]/s[0] > 1e-3
vac = [sg*th((a+.5) % 1, b, 0., .7j)**2*th(a, b, 0., .7j)**2 for sg, (a, b) in zip(SG, CH)]      # H1,H2 shifted; one of H3..H5 cancels phi
say('  vacuum: signed theta-function sum / largest term (odd structure is zero by itself)', abs(sum(vac))/max(map(abs, vac)), 1e-12)

c0 = row2(2., 0, (.1, .2), 8)*np.exp(.16*2)/4
say('2 one bottom photon + two lambda: density is const X^2 exp(-hX), X=.5 to 8 (so chi/h^3, no massive part)',
    max(abs(row2(X, 0, (.1, .2), 8 if X < 4 else 16)*np.exp(.16*X)/X**2/c0-1) for X in (.5, 1., 3., 3.3, 5., 8.)), 1e-10)
Pp, Pd = (.01, .05, .1, .15), (.49, .45, .4, -.33)
say('  the same + four theta on the edge: top/bottom = -i kappa^2 (disc value) at X=.5,2,5, changers by the photon',
    max(abs(row2(X, 1, Pp, 6 if X < 3 else 8)/row2(X, 0, (.1, .2), 8)/(-1j*KT**2)-1) for X in (.5, 2., 5.)), 1e-9)
say('  changers by the photon or at the D(-1) end, in EACH spin structure: same density',
    max(np.max(abs(row2(2., 1, Pp, 6, True)/row2(2., 1, Pd, 6, True)-1)), np.max(abs(row2(2., 0, Pp[:2], 6, True)/row2(2., 0, Pd[:2], 6, True)-1))), 1e-9)


# ------------------------------------------------------------- two photons
def bot(X, h, S, y, w=None, P2=B2, a=0.):
    """bottom pair, changers on the photons (picture 0)"""
    z1 = np.asarray(0j); y = np.asarray(y+0j); cy = Cyl(X, h, [(k1of(S), z1), (k2, y)], chi=chi_of(h)); e2 = V((1, -1, 1.), (0, 1, a))
    return corr(cy, [(B, (y+1j*X/2/np.pi)/2), (ph0(B1, k1of(S), 1), z1), (ph0(e2, k2), y)], .41+.07j, weight=w)


v = [sum(bot(X, h, 1e-7, q*.2+1j*X/2/np.pi*(np.arange(40)+.5)/40, 1/40/2/np.pi) for q in (1, -1))/2e-7*np.exp(h*X) for X in (2., 4., 10.) for h in (.5, 2.)]
say('3 bottom pair, no lambda, momentum to 0: density = const X exp(-hX), i.e. exactly J^2/h^2', np.max(abs(np.array(v)/v[0]-1)), 1e-5)

GA = {1: lam(0, -1), 2: lam(0, 1), 3: lam(1, 1)}                                        # top photon with three theta round it
Ktb = -np.exp(.25j*np.pi)                                                             # local constant, tested in 4


def part(kind, X, S, hs, y, n, o1, o2, ew=None, loc=None, a2=0., d=.12, x0=.41+.07j):
    """bb; tb: theta on the edge + gaugino (= top photon with three theta round it) + bottom photon; tt: the same on both photons.
    Two free changers, photon1+o1 and photon2+o2, ALL ghost terms; the second moves with photon 2 and brings + d(xi) c V2."""
    T = X/2/np.pi; z1 = np.asarray(0j); na = dict(bb=0, tb=1, tt=2)[kind]; y = np.asarray(y+0j).reshape((-1,)+(1,)*na)
    w = (np.ones(1) if ew is None else np.asarray(ew)).reshape(y.shape); p1 = np.asarray(z1+o1); p2 = y+o2; tb = (y+1j*T)/2
    v1 = ph1(B1) if kind == 'bb' else GA[1]; v2 = ph1(V((1, -1, 1.), (0, 1, a2))) if kind != 'tt' else GA[3]; tot = 0
    for s_ in ((1, -1) if kind == 'tt' and not loc else (1,)):
        th_ = []; W = w
        for j in range(na):
            sh = [1]*(na+1); sh[j+1] = -1
            if loc: u = circ(0., loc, n, .5+.13*j); z = (0. if j == 0 else y)+u[0].reshape(sh); ww = u[1]
            else: z = (.5+(s_*d*(2*j-1) if na == 2 else 0)+1j*T*((np.arange(n)+.5)/n+.07*j)).reshape(sh); ww = np.full(n, T/n/np.pi)
            th_.append((theta(j, 1-2*j), z)); W = W*ww.reshape(sh)
        g1, g2 = ({}, {}, {}), ({}, {}, {}); r = []
        for h in hs:
            cy = Cyl(X, h, [(k1of(S), z1), (k2, y)], chi=chi_of(h))
            r.append(corr(cy, [(XF, p1), (XF, p2), (B, tb), (cm(v1), z1), (v2, y)]+th_, x0, weight=W, geo=g1)
                     + corr(cy, [(XF, p1), (B, tb), (cm(v1), z1), (DXI, p2), (cm(v2), y)]+th_, x0, weight=W, geo=g2))
        tot = tot+np.array(r)
    return tot/(2 if kind == 'tt' and not loc else 1)/dict(bb=1, tb=Ktb, tt=-1j)[kind]


if __name__ == '__main__':
    y = .4j*8/2/np.pi
    for kind in ('tb', 'tt'):
        r = [part(kind, 8., 2., (1.,), y, 16, e, 1.3*e, loc=.1)[0]/part('bb', 8., 2., (1.,), y, 0, e, 1.3*e)[0]-1 for e in (.008, .004)]
        say('4 theta circles and changers beside the photons, %s: departure falls in proportion to the distance; limit' % kind, abs(2*r[1]-r[0]), 2e-3)
    hs = (1., 2.); S = 2.; cases = [('bb', .1, .15, 0.), ('tb', .12, -.12, 0.), ('tb', .1, -.25, .7)]; tot = np.zeros((3, 2), complex); ref = 0; dev = np.zeros(3)
    for X, wx in zip(*nodes([(.9, 2, 4), (2, 4, 7), (4, 7, 7), (7, 12, 6), (12, 20, 6)])):
        v, w = fy(18 if X < 5 else 24 if X < 12 else 30); T = X/2/np.pi; y = 1j*T*v; w = w*T; b = np.array([bot(X, h, S, y, w) for h in hs]); ref = ref+wx*b
        for i, (kind, o1, o2, a2) in enumerate(cases):
            r = part(kind, X, S, hs, y, int(8+X), o1, o2, ew=w, a2=a2); tot[i] += wx*r
            if 4 < X < 12: dev[i] = max(dev[i], abs(r[0]/b[0]-1))
    for i, c in enumerate(cases):
        print('   %s changers at %+.2f,%+.2f gauge %.1f: density differs by up to %.0f%% for 4<X<12; integrated ratio - 1 at h=1,2:' % (c[:4]+(100*dev[i],)), tot[i]/ref-1)
    say('5 bottom pair with all ghosts: free = attached changers after the X integral', np.max(abs(tot[0]/ref-1)), 3e-5)
    say('  one theta on the edge, three round the photon, ALL ghosts: top/bottom = local constant after the X integral', np.max(abs(tot[1:]/ref-1)), 3e-5)
    assert dev[1] > .05

    # eight lambda, generic chi, two photons, theta circles round photon 1 (pointwise, any raising)
    chi = np.array([[.3, .2], [.5, -.1], [.1+.2j, .4]]); hh = (2*np.sum(chi[:, 0]*chi[:, 1])).real; X = 9.; T = X/2/np.pi; y = np.asarray(.47j*T); S = 2.
    L8 = [(A, a) for a in (1, -1) for A in range(4)]; rl = (0, 1, 4, 5); rg = np.random.RandomState(1)
    def lset(target):
        while 1:
            p = rg.rand(8); g = np.diff(np.append(np.sort(p), np.sort(p)[0]+1)).min(); f = sum(p[i]*(.5 if i in rl else -.5) for i in range(8)) % .5
            if abs(f-target) < .01 and g > .05: return [np.asarray(.5+1j*T*q) for q in p]
    def run(top, lp, ra=(0, 1), n=8, rr=.04):
        z1 = np.asarray(0j); cy = Cyl(X, hh, [(k1of(S), z1), (k2, y)], chi=chi); W = 1.
        o = [(B, (y+1j*T)/2+.13), (ph0(T1 if top else B1, k1of(S), 1), z1), (ph0(B2, k2), y)]+[(raiseR(lam(*l)) if i in rl else lam(*l), lp[i]) for i, l in enumerate(L8)]
        for A in range(4) if top else ():
            sh = [1]*4; sh[A] = -1; z, w = circ(0., rr*(1 if A == ra[0] else 4 if A == ra[1] else 2), n, .5+.13*A)
            o.append((raiseR(theta(A, 1)) if A in ra else theta(A, 1), z.reshape(sh))); W = W*w.reshape(sh)
        return corr(cy, o, .41+.07j, weight=W)/(-1j*(S/(AL*KB))**2 if top else 1)
    lp = lset(.25); b = run(0, lp); say('6 eight lambda on the cylinder, theta circles round the photon: top/bottom - 1, two raisings', max(abs(run(1, lp, r)/b-1) for r in ((0, 1), (2, 3))), 2e-3)
    lp = lset(.02); print('   the same with a spurious pole inside the circles (must fail): %.2f' % abs(run(1, lp)/run(0, lp)-1))
    print('all checks passed in %.0f s' % (time.time()-t0))
