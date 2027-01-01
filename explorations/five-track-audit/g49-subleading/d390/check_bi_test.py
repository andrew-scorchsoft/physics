#!/usr/bin/env python3
"""Checks for BI-TEST.md: slope in h=chi^2 of (light modes) x (annulus), D(-1)/D3, order g_B^0.

Strip frame, D(-1) on the edge carrying the chi's, s along the strip.  h=1 throughout (everything is linear in h).
<J J>(s) = f(s) = 1/(2 sinh^2(s/2)) for two picture-0 chi's (2h/s^2 from <d_n X d_n X>=2 alpha'/s^2);  f=-C', C=coth(s/2).
Section data: stub a on chi cubics; c(x)= total strip length of the two-chi blob (c'(0)=0, c=x+2a for x>2a), separately
for w and mu; rho(x,y)=delta = edge of the three-chi blob on the pure D(-1) disc.  'FP' never means a dropped constant:
each 1/eps is cancelled by the computed picture-changing wall C(eps).  One process, well under a minute.
"""
import os
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.optimize import brentq
PI = np.pi
f = lambda s: .5/np.sinh(s/2)**2
C = lambda s: 1/np.tanh(s/2)
X6, W6 = leggauss(60)
def quad(fn, pts):
    """composite Gauss-Legendre between the listed points"""
    return sum(((b-a)/2*W6*fn((a+b)/2+(b-a)/2*X6)).sum() for a, b in zip(pts, pts[1:]))
logpts = lambda a, b, n=8: list(np.geomspace(a, b, n+1))

# ---------------------------------------------------------------- 1. picture-changing walls from free-field correlators
sh = lambda z: 2*np.sinh(z/2)
def fac_cluster(s, spect, move, p):
    """e^phi eta psi at spect; e^-phi c psi at the two others; xi(move)-xi(p). psi's are left out. Strip frame, R ground state."""
    o = [i for i in range(3) if i != spect and i != move][0]
    ph = (s[spect]-s[o], s[spect]-s[move])
    zz = lambda a, b: 1/(1-np.exp(b-a))                     # <xi(a) eta(b)>, weight one in b
    return sh(ph[0])*sh(ph[1])/sh(s[move]-s[o])*(zz(s[move], s[spect])-zz(p, s[spect]))
rng = np.random.default_rng(1); s3 = np.cumsum(rng.uniform(.3, 1.5, 3))
for sp, mv, to in ((2, 0, 1), (0, 1, 2), (1, 0, 2)):
    assert abs(abs(fac_cluster(s3, sp, mv, s3[to]))-1) < 1e-12
# direct R correlator with an explicit X(p): e^phi psi J(p) + c dxi(p), against the wall form: F_p = F_{13} - d(omega), generic complex p
S = lambda z: .5/np.tanh(z/2); JJ = lambda z: .25/np.sinh(z/2)**2          # 2h=1 here
W3 = lambda a, b, c: S(b-a)-S(c-a)+S(c-b)                                  # <psi psi psi> on the R ground state
ft = lambda s1, s2, s3, p: np.sinh((s3-s2)/2)*np.sinh((p-s1)/2)/(np.sinh((s2-s1)/2)*np.sinh((s3-p)/2))
for _ in range(4):
    s1, s2, s_ = np.cumsum(rng.uniform(.3, 1.5, 3)); p = rng.uniform(-1, 4)+1j*rng.uniform(.5, 2.5); e = 1e-4
    om = lambda d: -W3(s1-d, s2-d, s_)*ft(s1-d, s2-d, s_, p)               # dx-component; moving (1,2) away = d/dy
    dom = (om(e)-om(-e))/(2*e); dp = (ft(s1, s2, s_, p+e)-ft(s1, s2, s_, p-e))/(2*e)
    G = (S(s2-s1)-S(p-s1)+S(p-s2))*JJ(p-s_)*sh(p-s1)*sh(p-s2)/sh(s2-s1)    # e^phi psi J at p
    best = min((abs(JJ(s_-s1)+dom-(a_*G+b_*W3(s1, s2, s_)*dp)), a_, b_) for a_ in (1, -1) for b_ in (1, -1))
    assert best[0] < 1e-6, best
th = np.linspace(0, 2*PI, 400, endpoint=False)
x, y = .9, .7; assert abs(ft(0, x, x+y, .4+1j*th).mean()+(1-np.exp(-y))/(np.exp(x)-1)) < 1e-10
# NS pair wall on the w, w-dagger disc: kept chi averaged over the two, other changer at w, w-dagger, or averaged
for x in (.01, .8):
    k1 = lambda end: 1/(np.exp(x)-1)+(0 if end > 0 else 1)                 # kept on chi_1, other at +inf / -inf
    k2 = lambda end: 1/(1-np.exp(-x))-(0 if end > 0 else 1)
    for avg in ((k1(1)+k2(1)), (k1(-1)+k2(-1)), (k1(1)+k2(1)+k1(-1)+k2(-1))/2): assert abs(avg-C(x)) < 1e-9
print('1  walls: unit factors; explicit X(p) on mu-bar mu chi^3 reproduces F_13 - d omega; NS pair wall = C(x), no constant')

# ---------------------------------------------------------------- 2. sections
def cfun(a, bump):
    """c(0)=2a, c'(0)=0, c(x>=2a)=x+2a"""
    b = 2*a
    def c(x): r = np.minimum(x/b, 1); return np.where(x < b, b+b*r**2*(1+bump*(1-r)**2), x+b)
    def dc(x): r = np.minimum(x/b, 1); return np.where(x < b, 2*r*(1+bump*(1-r)**2)-2*bump*r**2*(1-r), 1)
    return c, dc
rho1 = lambda x, y: np.sqrt(x*x+x*y+y*y)
rho2 = lambda x, y: rho1(x, y)*(1+.9*x*x*y*y*(1.3*x-y)/(x+y)**5)
SEC = [dict(name='I   equal stubs', a=7., bN=0., bR=0., rho=rho1, mid=None),
       dict(name='II  curved, skew', a=8., bN=1.4, bR=-.8, rho=rho2, mid=None),
       dict(name='III changers moved', a=7.5, bN=-.5, bR=.9, rho=rho1, mid=(.45, 1.7, (.2, .1, .7)))]
# three chi's at s, s+x, s+x+y.  F[i]: chi_i has picture -1, the other two 0.  P1 (y<x), P2 (x<y): what sewing demands.
F = (lambda x, y, f: f(y), lambda x, y, f: f(x+y), lambda x, y, f: f(x))
P1, P2 = (0, .5, .5), (.5, .5, 0)
def om_R(wf, wt, x, y, dx, dy, C):
    """wall one-form between weight vectors wf -> wt (R strip, psi left over, zero mode): route through F_2"""
    W = C(x)-C(x+y)+C(y); return -(wf[0]-wt[0])*(-W*dx) + (wf[2]-wt[2])*(-W*dy)
# F_2->F_1 is -W dx, F_2->F_3 is +W dy; check d(omega)=F_from-F_to
e = 1e-5; x, y = .8, 1.3
for (i, j), (ox, oy) in {(1, 0): (-1, 0), (1, 2): (0, 1)}.items():
    W = lambda x, y: C(x)-C(x+y)+C(y)
    d = oy*(W(x+e, y)-W(x-e, y))/(2*e)-ox*(W(x, y+e)-W(x, y-e))/(2*e)
    wf, wt = np.eye(3)[i], np.eye(3)[j]
    assert abs(d-(F[i](x, y, f)-F[j](x, y, f))) < 1e-7
    assert abs(om_R(wf, wt, x, y, 1, 0, C)-ox*W(x, y)) < 1e-12 and abs(om_R(wf, wt, x, y, 0, 1, C)-oy*W(x, y)) < 1e-12

def weight(x, y, mid):
    """which changer weights apply at (x,y)"""
    if mid and mid[0]*x < y < x/mid[0] and x+y < mid[1]: return mid[2]
    return P1 if y < x else P2

def u_slope(sec, delta):
    """relative h-slope of the chi mu-bar mu coupling from the mu-bar mu chi^3 disc, massless strips removed (X0 kills them)."""
    a, rho, mid = sec['a'], sec['rho'], sec['mid']; tot = 0
    L = 2*a                                                 # beyond 2a only exp(-2a); the two-strip region has F_2
    q, r0, wm = mid if mid else (1., 0., P1)
    def radial(t, w, rlo, rhi):                             # bulk along a ray x=r(1-t), y=rt
        g = lambda r: r*(w[0]*f(r*t)+w[1]*f(r)+w[2]*f(r*(1-t)))
        return quad(g, logpts(rlo, rhi, 8))
    tq = q/(1+q); R = lambda t: delta/rho(1-t, t)
    segs = [(0, tq, P1, 0), (tq, .5, P1, 1), (.5, 1-tq, P2, 1), (1-tq, 1, P2, 0)] if mid else [(0, .5, P1, 0), (.5, 1, P2, 0)]
    gx, gw = leggauss(40)
    for lo, hi, w, inner in segs:
        for z, wz in zip((lo+hi)/2+(hi-lo)/2*gx, (hi-lo)/2*gw):
            top = 60.
            if inner: tot += wz*(radial(z, wm, R(z), r0)+radial(z, w, r0, top))
            else: tot += wz*radial(z, w, R(z), top)
    # correction: in x,y<2a nothing else; for x>2a or y>2a the integrand is already O(exp(-2a)).
    line = lambda wf, wt, t, lo, hi: quad(lambda r: om_R(wf, wt, r*(1-t), r*t, 1-t, t, C), logpts(lo, hi, 8))
    if not mid: tot += line(P1, P2, .5, R(.5), 2*L)
    else:
        tot += line(P1, wm, tq, R(tq), r0)+line(wm, P2, 1-tq, R(1-tq), r0)+line(P1, P2, .5, r0, 2*L)
        for lo, hi, w, sg in ((tq, .5, P1, 1), (.5, 1-tq, P2, 1)):     # arc x+y=r0, mid inside: counter-clockwise is t increasing
            tt = (lo+hi)/2+(hi-lo)/2*gx; tot -= sum((hi-lo)/2*gw*om_R(wm, w, r0*(1-tt), r0*tt, -r0, r0, C))
    return tot

Cl, fl = (lambda s: 2/s), (lambda s: 2/s**2)                # three-chi blob is small: flat functions
def om_N(keep, x, y, dx, dy):
    """attached (0,0,0) -> two kept, third changer on the neck; J left over, J4 far away"""
    r = x+y
    if keep == (0, 1): return -Cl(r)*dy+Cl(y)*(dx+dy)
    if keep == (1, 2): return Cl(r)*dx-Cl(x)*(dx+dy)
    return Cl(y)*dx-Cl(x)*dy
d = lambda g, x, y, e=1e-5: (g(x+e, y, 0, 1)-g(x-e, y, 0, 1)-g(x, y+e, 1, 0)+g(x, y-e, 1, 0))/(2*e)
for keep, want in {(0, 1): (0, 1, 1), (0, 2): (1, 0, 1), (1, 2): (1, 1, 0)}.items():   # which of f(x), f(r), f(y) is removed
    assert abs(d(lambda *v: om_N(keep, *v), .7, 1.1)-want[0]*fl(.7)-want[1]*fl(1.8)-want[2]*fl(1.1)) < 1e-6
def kappa_N(sec):
    """three-chi blob on the NS strip: wall around it minus what the pair-regulated integral had inside"""
    rho, mid = sec['rho'], sec['mid']; R = lambda t: 1/rho(1-t, t); K = {0: (1, 2), 1: (0, 2), 2: (0, 1)}
    def wl(t):
        out = np.zeros_like(t); h_ = 1e-4*np.minimum(t, 1-t)
        xy = lambda t: (R(t)*(1-t), R(t)*t); (x, y), (x1, y1), (x0, y0) = xy(t), xy(t+h_), xy(t-h_)
        dx, dy = (x1-x0)/(2*h_), (y1-y0)/(2*h_)
        for i in range(3):
            w = np.array([(mid[2] if mid and mid[0]*(1-v) < v < (1-v)/mid[0] else P1 if v < .5 else P2)[i] for v in t])
            out += w*om_N(K[i], x, y, dx, dy)
        return out
    e = 1e-6; br = [.5] if not mid else [mid[0]/(1+mid[0]), .5, 1/(1+mid[0])]
    wall = quad(wl, logpts(e, br[0])+br[1:]+[1-v for v in logpts(e, br[0])[::-1][1:]])
    # inside: pair (separation s) + leftover J at 0. L(s) = measure of allowed pair positions; counterterm 2/eps * L(0)
    def L(s):
        g = lambda v: rho(s, v)-1; g2 = lambda v: rho(v, s)-1
        out = (brentq(g, 1e-14, 3) if g(1e-14) < 0 else 0)+(brentq(g2, 1e-14, 3) if g2(1e-14) < 0 else 0)
        tt = np.linspace(0, 1, 101); vals = s*rho(tt, 1-tt)-1
        if (vals < 0).all(): return out+s
        ed = [0.]+[brentq(lambda t: s*rho(t, 1-t)-1, tt[i], tt[i+1]) for i in range(100) if vals[i]*vals[i+1] < 0]+[1.]
        return out+s*sum(b-a for a, b in zip(ed, ed[1:]) if s*rho((a+b)/2, 1-(a+b)/2) < 1)
    smax = 1/rho(np.linspace(0, 1, 4001), 1-np.linspace(0, 1, 4001)).min()
    k = lambda s: np.array([(L(v)-L(1e-9))*2/v**2 for v in s])
    inside = quad(k, [1e-3, .03, .3, .7, .9, .96, .99, 1., 1.0001, 1.001, 1.01, 1.04, 1.08, 1.12, 1.15, smax, 1.3])+(-L(1e-9)*2/1.3)+1e-3*k(np.array([2e-3]))[0]
    return wall-inside

def zc_(a, bump, e=1e-5):
    c, _ = cfun(a, bump); return quad(lambda s: f(s)*c(s), logpts(e, 2*a, 12)+[2*a+5, 2*a+40])-C(e)*c(0.)
# six-point disc on the w strip, all Wick terms with one pair cutoff e: (12)(34) minus the cut w strip, (13)(24), (14)(23)
for a, bump in ((5., 0.), (3., 1.4)):
    c, _ = cfun(a, bump); e = 2e-5; br = logpts(e, 1., 12)+[3, 2*a, 2*a+10, 2*a+40]
    p1 = (quad(f, br)-C(e))*(quad(lambda s: f(s)*(c(s)-s), br)-C(e)*c(0.))
    p2 = e*(C(e)-1)**2+quad(lambda y: (C(y)-1)**2, br)
    p3 = quad(lambda y: -2*f(y)*np.log(-np.expm1(-y)), br)-C(e)*quad(lambda u: u*f(u), br)
    assert abs(p1+p2+p3+zc_(a, bump)) < 3e-3, (p1+p2+p3, zc_(a, bump))
    print('2  six-point w disc: Wick terms %.3f %.3f %.3f, sum %.4f = -(FP int f c) = %.4f' % (p1, p2, p3, p1+p2+p3, -zc_(a, bump)))

# ---------------------------------------------------------------- 3. annulus: actual theta functions, continued from closed string to two chi's
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'check_mu_seam.py')).read()
M = {}; exec(compile(src.split('# ---------------------------------------------------------------- 1. picture')[0], 'museam', 'exec'), M)
Zinf = (M['Z']('mixed', 2, np.array([70.]))).real[0]; al = 2/(8*PI*Zinf)
def pos(X): return np.stack([1.3+.5j*X, 1.3+PI+.5j*X])      # X0 in the middle of the outer strip
def FR(s, X): return al*M['Fcl']('mixed', 2, .5j*s, X).real          # = 1/2 <JJ> x 2 e^{-X N}, both arcs
def gR(s, X): return sum((al*(2/1j)*(M['g']('mixed', 2, .5j*s, p, X)-M['g']('mixed', 2, -.5j*s, p, X))/2).real for p in pos(X))/2
def Fp(s, X): return sum((al*(M['Fp']('mixed', 2, .5j*s, p, X)+M['Fp']('mixed', 2, -.5j*s, p, X))/2).real for p in pos(X))/2
s, X = np.array([.5, 2., 3.]), np.array([3., 5., 9.])
dg = (gR(s+1e-4, X)-gR(s-1e-4, X))/2e-4
assert np.allclose(FR(s, X)-dg, Fp(s, X), atol=2e-5*abs(FR(s, X)).max())
Zs = sum(M['SG'][k]*M['Z']('mixed', k, X) for k in (2, 3, 4)); assert abs(Zs).max() < 1e-12*abs(M['Z']('mixed', 2, X)).max()
assert abs(gR(np.array([2.]), np.array([40.]))[0]+C(2.)) < 1e-6 and abs(Fp(np.array([2.]), np.array([40.]))[0]) < 1e-6
print('3  annulus: bulk spin sum 0 pointwise; F - dg = F_p with X0 on the R strip; ground state g = -coth(s/2), F_p = 0')
def annulus(sec, wall=True):
    """massive part of the D(-1)/D3 annulus.  Attached changers: bulk sum zero.  Left: retained w strip (c_N), R region with X0 and its wall (c_R)."""
    a = sec['a']; (cN, _), (cR, dR) = cfun(a, sec['bN']), cfun(a, sec['bR']); Lm = 4*a+30
    xs = logpts(1e-4, 2*a, 11); e = xs[0]
    # NS: -2 int f (Lm-c_N); R: +2 int_B (F_R - F_p); each 1/eps times C(eps) wall.  eps-strip: f -> C(eps) at s=0
    ns = -2*(quad(lambda s: f(s)*(Lm-cN(s)), xs)-C(e)*(Lm-cN(0.)))
    T6, WT = leggauss(24)
    def inner(s):
        out = []
        for v in s:
            lo = float(cR(v)); E_ = [lo, lo+4, lo+12, Lm]; X = np.concatenate([(p+q)/2+(q-p)/2*T6 for p, q in zip(E_, E_[1:])]); w = np.concatenate([(q-p)/2*WT for p, q in zip(E_, E_[1:])])
            out.append((w*(FR(np.full_like(X, v), X)-Fp(np.full_like(X, v), X))).sum())
        return np.array(out)
    gx, gw = leggauss(12); r = sum(((q-p)/2*gw*inner((p+q)/2+(q-p)/2*gx)).sum() for p, q in zip(xs, xs[1:]))
    NR = lambda X: (M['Z']('mixed', 2, X)/Zinf).real        # the pair wall sees the whole R trace, not only its ground state
    lo = float(cR(0.)); r = 2*(r-C(e)*quad(NR, [lo, lo+2, lo+5, lo+12, Lm]))
    wl = -2*quad(lambda s: gR(s, cR(s))*dR(s), xs)
    return ns, r, wl if wall else 0.

# ---------------------------------------------------------------- 4. the sum
ks = []
for sec in SEC:
    a = sec['a']; kN = kappa_N(sec); u1, u2 = (u_slope(sec, q) for q in (1e-3, 1e-4)); assert abs(u1-u2) < 1e-3; kR = u2+2*a; ks.append((kN, kR))
    z = zc_(a, sec['bN'])+2*kN; ns, r, wl = annulus(sec); tot = -2*z+4*u2+ns+r+wl
    print('4  %-20s three-chi blob: w disc %.5f, mu disc %.5f' % (sec['name'], kN, kR))
    print('     z %.4f  u %.4f | -2z %.4f  4u %.4f  annulus: NS %.4f  R %.4f  R wall %.4f | SUM %.5f  (pieces %.0f)' % (z, u2, -2*z, 4*u2, ns, r, wl, tot, sum(map(abs, (2*z, 4*u2, ns, r, wl)))))
    print('     control: annulus wall left out %.2f' % (tot-wl))
    assert abs(kN-kR) < 2e-4 and abs(tot) < 2e-4 and abs(tot-wl) > 1
print('     control: three-chi blob of section I on the w disc, of III on the mu disc: %.3f' % (4*(ks[2][1]-ks[0][0])))
for a in (1., 1.5, 2., 3.):                                # only long-stub (ground state) discs are used: what short stubs cost
    sec = dict(SEC[0], a=a); ns, r, wl = annulus(sec); err = -2*zc_(a, 0.)-8*a+ns+r+wl
    print('5  stub a=%.1f: sum %.5f, over exp(-2a): %.3f' % (a, err, err*np.exp(2*a)))
# one photon: K=(h-eps)(1+z h+z' eps).  Retained-strip bookkeeping with a zero-momentum F (ground-state value eps at any position)
import sympy as sp
h, eps, zc, aF = sp.symbols('h epsilon z_c a_F')            # FP int f = -h, FP int f c = z_c h; an F blob has length 2 a_F
Mtot = -h+eps-zc*h**2+eps*(zc*h-2*aF*h)+2*aF*eps**2
assert sp.expand(-Mtot-(h-eps)*(1+zc*h+2*aF*eps)) == 0
print('6  disc {F,w,w+,chi,chi}: -M=(h-eps)(1+z_c h+2 a_F eps): no unmatched chi^2 F.W')
print('all checks passed')
