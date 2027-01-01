#!/usr/bin/env python3
"""Checks for MU-SEAM.md: picture-changing wall on Ramond strips, one soft dilaton on the annulus.

One engine for the D(-1)/D(-1) annulus ('pure') and the D(-1)/D3 annulus ('mixed').  About 40 s, one process.
Strip 0<Re w<pi, w ~ w+2 pi i t, X=2 pi t, v=exp(-X).  Closed string at Re w=u, Im w=0; D(-1) at u=0.
tD, tN: traces of the dilaton polarisation over DD and ND directions, divided by 8 (physical total 1).
Numbers are in the thesis's S units: a canonical real dilaton gives 2 pi per power of g_s.
"""
import os
import numpy as np
import sympy as sp
import mpmath as mp
from numpy.polynomial.legendre import leggauss
PI = np.pi
SG = {2: 1, 3: -1, 4: 1}                                  # Ramond, NS, NS(-1)^F; overall sign of BLIND-SEAM
SWAP = {2: 3, 3: 2, 4: 1}                                 # fermion characteristic seen by ND directions

# ---------------------------------------------------------------- engine
N_ = np.arange(-14, 15); H_ = N_+.5
def th(k, w, X, d=0):
    """theta_k(w/2) with nome exp(-X/2); d derivatives in w."""
    w = np.asarray(w, complex)[..., None]; X = np.asarray(X, float)[..., None]
    n = N_ if k > 2 else H_
    c = np.exp(-X/2*n*n+1j*n*w)*(1j*n)**d
    if k == 4: c = c*(-1.)**N_
    if k == 1: c = c*(-1j)*(-1.)**N_
    return c.sum(-1)
def E(w, X): return th(1, w, X)/th(1, 0., X, 1)
def eta(X): return np.exp(-np.asarray(X)/24)*np.prod([1-np.exp(-np.asarray(X)*n) for n in range(1, 60)], axis=0)
def images(w, X, tw, d=0):
    """sum over strip images of 1/(4 sin^2(w/2)) (DD) or cos(w/2)/(4 sin^2(w/2)) (ND): double pole 1/w^2."""
    out = 0
    for m in range(-45, 46):
        s = (np.asarray(w, complex)+1j*m*np.asarray(X))/2
        big = np.abs(s.imag) > 300
        s = np.where(big, .3+300j, s)
        out = out+np.where(big, 0, (np.cos(s) if tw else 1)/(4*np.sin(s)**2))
    return out
def pref(sysm, k, X):
    """boson x bc x fermion zero-point factors with one psi pair and the superghost theta(0) taken out."""
    c = {j: th(j, 0., X) for j in (1, 2, 3, 4)}
    if sysm == 'pure': return c[k]**3/eta(X)**12
    return c[k]*c[SWAP[k]]**2/(eta(X)**6*c[4]**2)
def Z(sysm, k, X): return pref(sysm, k, X)*th(k, 0., X)
def pair(sysm, k, z, X, tD, tN):
    """theta_k(z) psi-pair, DD and ND directions; only traces enter."""
    d = tD*th(k, z, X)
    if sysm == 'mixed' and tN and k != 4:                 # k=4: the other ND plane keeps theta_1(0)=0
        j = SWAP[k]; d = d+tN*th(k, 0., X)*th(j, z, X)/th(j, 0., X)
    return d
def g(sysm, k, u, p, X, tD=1., tN=0.):
    """seam: closed string (0,-1), xi(-u)-xi(p), one antighost along the strip."""
    return 4*PI*pref(sysm, k, X)*pair(sysm, k, 2*u, X, tD, tN)/E(2*u, X) \
        * th(k, p-u, X)*E(p+u, X)/(th(k, p+u, X)*E(p-u, X))
def Fcl(sysm, k, u, X, tD=1., tN=0.):
    """both picture changers on the closed string: <dX dbarX> only."""
    return -8*PI*Z(sysm, k, X)*(tD*images(2*u, X, 0)+tN*images(2*u, X, 1))
def Fp(sysm, k, u, p, X, tD=1., tN=0., e=1e-4):
    """one picture changer at p: e^phi psi.dX(p) against the (0,-1) closed string, plus its c dxi branch."""
    # ND fermions: theta_j(p+u)/theta_j(0) against the superghost theta_k(0)/theta_k(p+u)
    z, zb = p-u, p+u
    dd = tD*images(z, X, 0)
    if tN:
        j = SWAP[k]
        dd = dd+(0 if k == 4 else tN*images(z, X, 1)*th(j, zb, X)*th(k, 0., X)/(th(j, 0., X)*th(k, zb, X)))
    dg = sum(c*(g(sysm, k, u, p+s*e, X, tD, tN)-g(sysm, k, u, p-s*e, X, tD, tN)) for c, s in ((2/3, 1), (-1/12, 2)))/e
    return -8*PI*Z(sysm, k, X)*dd-dg
def du(f, u, e=1e-4): return sum(c*(f(u+s*e)-f(u-s*e)) for c, s in ((2/3, 1), (-1/12, 2)))/e

# ---------------------------------------------------------------- 1. picture counting (disc total -2, annulus total 0)
def changers(ramond_legs, ns_legs, closed=1): return -2+2*closed+ns_legs+sp.Rational(1, 2)*ramond_legs
for strip in ('(-1)3', '(-1)(-1)', '33'):                 # the count does not see the Chan-Paton type
    ns, r = changers(0, 2), changers(2, 0)
    assert (ns, r) == (2, 1)                              # annulus interior: 2, so a Ramond strip carries 1
assert changers(0, 3, 0) == 1 and changers(2, 1, 0) == 0     # cubic vertices: NS NS NS has one, R R NS none
print('1  disc {closed, two open}: NS 2 changers, R 1; the annulus interior has 2, so R strips carry X0 and jump')

# ---------------------------------------------------------------- 2. descent: size and sign of g against the bulk, no wall used
rng = np.random.default_rng(3)
for sysm, tD, tN in (('pure', 1, 0), ('mixed', 1, 0), ('mixed', 0, 1), ('mixed', .75, .25)):
    worst = 0
    for k in (2, 3, 4):
        if k == 4 and tD == 0: assert abs(g(sysm, 4, .8, 2.+.4j, 2., tD, tN)) == 0; continue
        for _ in range(3):
            u, p, X = rng.uniform(.4, 1.3), rng.uniform(1.6, 2.9)+.4j, rng.uniform(1.5, 4)
            a = Fcl(sysm, k, u, X, tD, tN); b = du(lambda x: g(sysm, k, x, p, X, tD, tN), u); c = Fp(sysm, k, u, p, X, tD, tN)
            worst = max(worst, abs(a-b-c)/(abs(a)+abs(b)+abs(c)+1e-12))
    print('2  %-5s tD=%.2f tN=%.2f: F_closed - d_u g = F_p for every spin structure, error %.0e' % (sysm, tD, tN, worst))
    assert worst < 1e-6
for X in (1.3, 3.):
    u = .8
    for args in (('pure', 1, 0), ('mixed', 1, 0), ('mixed', 0, 1)):
        s, t = args[0], args[1:]
        v = [SG[k]*Fcl(s, k, u, X, *t) for k in (2, 3, 4)]; assert abs(sum(v)) < 1e-12*max(map(abs, v))
# the xi^1 one-point function on the mixed annulus (analogue of thesis (2.109)) removes the PCO-position dependence
X, p = 2.1, 1.1
l3 = du(lambda q: du(lambda r: du(lambda s: np.log(E(s, X)), r, 3e-3), q, 3e-3), p, 3e-3)
pw = lambda k: th(k, 0., X)**2*th(SWAP[k], 0., X)**2
L = sum(SG[k]*pw(k)*th(k, 0., X)**2/th(k, p, X)**2 for k in (2, 3))*E(p, X)**2*l3
R = 2*sum(SG[k]*pw(k)*th(k, p, X, 1)/th(k, p, X) for k in (2, 3))
assert abs(L+R) < 1e-5*abs(R) and abs(R) > .1
print('2  spin sums of the bulk vanish pointwise; mixed xi^1 tadpole identity holds')

# ---------------------------------------------------------------- 3. ground state of the Ramond strip, and the same from disc correlators
for u in (.3, 1.1, 2.5):
    for f in (.35, .6):
        X = 60.; p = .7+1j*f*X
        assert abs(g('pure', 2, u, p, X)-32*PI/np.tan(u)) < 1e-6
        assert abs(g('mixed', 2, u, p, X, 1, 0)-8*PI/np.tan(u)) < 1e-6
        assert abs(g('mixed', 2, u, p, X, 0, 1)-8*PI/np.sin(u)) < 1e-6
        assert abs(Fp('mixed', 2, u, p, X, .6, .4)) < 1e-6 and abs(Fp('pure', 2, u, p, X)) < 1e-6
U = sp.symbols('u', positive=True); z, zb = sp.exp(sp.I*U), sp.exp(-sp.I*U); rt = (sp.exp(sp.I*U)+sp.exp(-sp.I*U))/2
jac = z*zb                                                # legs at 0 and infinity on the half-plane, z=e^{iu}
dens = {'DD': -jac/(z-zb)**2, 'ND': -jac*rt/(z-zb)**2}    # untwisted and Z2-twisted <dX dX>
ferm = {'DD': sp.I*rt/(z-zb), 'ND': sp.I/(z-zb)}          # Ramond ground state: spin field on DD, none on ND
for s_, want, wg in (('DD', 1/(4*sp.sin(U)**2), sp.cot(U)/2), ('ND', sp.cos(U)/(4*sp.sin(U)**2), 1/(2*sp.sin(U)))):
    for x in (.4, 1.9):
        assert abs(sp.N((dens[s_]-want).subs(U, x))) < 1e-12 and abs(sp.N((ferm[s_]-wg).subs(U, x))) < 1e-12
    assert sp.simplify(sp.diff(wg, U)+2*want) == 0
print('3  Ramond ground state: g = 32 pi cot u (pure), 8 pi (tD cot u + tN/sin u) per orientation (mixed); F_p -> 0')

# ---------------------------------------------------------------- 4. actual sewing wall, exact thetas
def wall(beta, al, lt, c=0.):
    """thesis (2.86),(2.90) at q2=1: u and X=2 pi T.  The two punctures at -beta, beta may be boundary changing."""
    fe = (3-4*lt**2)/(8*lt**2)
    f = fe*((beta-1/beta)/(beta+1/beta))/((4*lt**2-1)/(4*lt**2+1))*(1+c*((beta-1/beta)**2-(2*lt-1/(2*lt))**2)/(beta+1/beta)**2)
    a = al*lt; A, B = np.array([[a, a*beta], [-beta-lt*f, 1-lt*f*beta]]), np.array([[a, -a*beta], [beta+lt*f, 1-lt*f*beta]])
    H = np.linalg.inv(A)@np.array([[0, -1], [1, 0]])@B; H = H/np.sqrt(np.linalg.det(H))
    X = 2*np.arccosh(abs(np.trace(H))/2); d = np.sqrt((H[1, 1]-H[0, 0])**2+4*H[0, 1]*H[1, 0])
    z1, z2 = (H[0, 0]-H[1, 1]+d)/(2*H[1, 0]), (H[0, 0]-H[1, 1]-d)/(2*H[1, 0])
    return abs(np.angle((1j-z1)/(1j-z2))), X
COEF = {'pure': .25, 'mixed': .5}                         # 1/2 (spin projection) x 1/2 x number of orientations (1, 2)
gx, gw = leggauss(120)
def seam(sysm, al, lt, tD, tN, h=0., c=0., hand=1, pick=1, neck=.5):
    L = np.log(2*lt); tot = 0
    for s, w in zip(L*gx, L*gw):
        u, X = wall(np.exp(s), al, lt, c); e = 1e-4
        dX = (wall(np.exp(s+e), al, lt, c)[1]-wall(np.exp(s-e), al, lt, c)[1])/(2*e)
        ps = np.array([.3, .3+PI])+1j*pick*neck*X
        val = (g(sysm, 2, u, ps, X, tD, tN) if hand > 0 else -g(sysm, 2, -u, ps, X, tD, tN)).mean().real
        tot += w*val*dX/(2*PI)*np.exp(-h*X)
    return COEF[sysm]*tot*np.sign(wall(2*lt, al, lt)[0]-wall(1/(2*lt), al, lt)[0])
lt, al = 6., 3000.; u0 = 2*np.arctan(1/(2*lt)); J = 2/np.tan(u0)-PI+2*u0
for kw in ({}, dict(c=2.), dict(hand=-1), dict(pick=-1), dict(neck=.4)):
    s = seam('pure', al, lt, 1, 0, **kw); assert abs(s-8*J) < 2e-2, (kw, s, 8*J)
print('4  VALIDATION pure D(-1): seam %.5f = 8 int cot^2 = %.5f  (16 l - 8 pi = %.5f up to 1/l)' % (s, 8*J, 16*lt-8*PI))
for name, tD, tN in (('l, p along the D3', .75, .25), ('l, p normal to the D3', .5, .5)):
    for kw in ({}, dict(c=2.), dict(hand=-1), dict(neck=.4)):
        s1, s3 = (seam('mixed', a_, lt, tD, tN, **kw) for a_ in (1000., 3000.)); s = (3*s3-s1)/2   # first massive level: 1/al
        assert abs(s-4*tD*J) < 5e-3, (kw, s, 4*tD*J)
    print('4  mixed D(-1)/D3, %-22s: seam %.5f = tD (8 l - 4 pi) = %.5f: NOT zero' % (name, s, 4*tD*J))

# ---------------------------------------------------------------- 5. complete one-mark annulus with a curved wall, all levels
gx, gw = leggauss(28)
def nodes(a, b, n=1):
    e = np.linspace(a, b, n+1); return np.concatenate([(x+y)/2+(y-x)/2*gx for x, y in zip(e, e[1:])]), np.concatenate([(y-x)/2*gw for x, y in zip(e, e[1:])])
def av(f):                                                # holomorphic/antiholomorphic average of the seam
    return lambda u, p, X: (f(u, p, X)-f(-u, p, X))/2
def full(sysm, tD, tN, h, al, l1, l3, curved=True, x0=.9, loop=0):
    """every region of fig. 2.5; edges u1=1/l1 (D(-1)), pi-1/l3 (second boundary). Returns the pieces in S units."""
    u1, u2 = 1/l1, PI-1/l3; X0 = 2*np.log(al); c = COEF[sysm]
    def wallX(u):                                         # log(al^2 l(u)^2 sin^2 u), l(u) interpolating l1 -> l3
        r = (u-u1)/(u2-u1); ll = (1-r)*np.log(1/np.sin(u1))+r*np.log(1/np.sin(u2))
        return X0+(2*(ll+np.log(np.sin(u))) if curved else 0*u)
    r_, wr = nodes(np.log(np.tan(u1/2)), np.log(np.tan(u2/2)), 3); us = 2*np.arctan(np.exp(r_)); wu = wr*np.sin(us)
    W = wallX(us); dW = du(wallX, us)
    G = lambda k: av(lambda u, p, X: g(sysm, k, u, p, X, tD, tN))
    avp = lambda f: lambda u, X: (f(u, x0+.5j*X, X)+f(u, x0+PI+.5j*X, X))/2     # X0: average across the strip, mid-neck
    G2 = avp(G(2)); ex = lambda X: np.exp(-h*X)/(2*PI)/X**loop   # loop=2: D3/D3 strip, four Neumann momenta
    out = {}
    out['R seam'] = c*(wu*G2(us, W)*dW*ex(W)).sum()
    # region X>W: NS with both changers on the closed string, R with X0 on the strip.  Massless part by hand.
    a0 = {'pure': 32*PI, 'mixed': 8*PI}[sysm]
    gr0 = lambda u: a0*(tD/np.tan(u)+tN/np.sin(u)); ns0 = lambda u: a0*(tD+tN*np.cos(u))/np.sin(u)**2
    s, ws = nodes(0, 26, 4); massive = 0
    FpR = lambda u, X: avp(lambda a, p, Y: (Fp(sysm, 2, a, p, Y, tD, tN)+Fp(sysm, 2, -a, p, Y, tD, tN))/2)(u, X)
    for u, w, X1 in zip(us, wu, W):
        X = X1+s; f = sum(SG[k]*Fcl(sysm, k, u, X, tD, tN) for k in (3, 4))-ns0(u)+FpR(u, X)
        massive += w*(ws*f*ex(X)).sum()
    out['massive strips'] = c*massive
    # edges. X<X0: all spin structures, changer at a fixed point po (left/right averaged); X>X0: changer on the strip,
    # wall for NS only.  Inside the edge strips one changer sits on the closed string.  NS massless level subtracted.
    po, XL = 1.3, 24. if sysm == 'pure' else 42.; Fav = lambda k: lambda u, p, X: (Fp(sysm, k, u, p, X, tD, tN)+Fp(sysm, k, -u, p, X, tD, tN))/2
    at = lambda f, u, X: f(u, po, X); edge = inner = 0
    Xa, wa = nodes(1., X0, 4); Xb, wb = nodes(X0, X0+26, 4)   # X<1 is left out of every row: closed-channel growth, spin sums cancel
    NSg = lambda u, X: sum(SG[k]*avp(G(k))(u, X) for k in (3, 4)); NSF = lambda u, X: sum(SG[k]*avp(Fav(k))(u, X) for k in (3, 4))
    for uu, sgn in ((u2, 1), (u1, -1)):
        edge -= sgn*(wa*sum(SG[k]*at(G(k), uu, Xa) for k in (2, 3, 4))*ex(Xa)).sum()
        edge -= sgn*(wb*(NSg(uu, Xb)-NSg(uu, XL))*ex(Xb)).sum()
        x6, w6 = leggauss(6); lo, hi = (0, u1) if sgn < 0 else (u2, PI)
        for x, w in zip((lo+hi)/2+(hi-lo)/2*x6, (hi-lo)/2*w6):
            inner += w*(wa*sum(SG[k]*at(Fav(k), x, Xa) for k in (2, 3, 4))*ex(Xa)).sum()
            inner += w*(wb*(NSF(x, Xb)-NSF(x, XL)+avp(Fav(2))(x, Xb))*ex(Xb)).sum()
    out['edge walls'] = c*edge; out['edge strips'] = c*inner
    # massless NS strip with its edge walls: int ns0 e^{-hX}/h over X>W, minus the boundary values
    ret = (lambda Y: 1/Y) if loop else (lambda Y: np.exp(-h*Y)/h) if h > 0 else (lambda Y: -Y)
    out['massless NS strip'] = c*(wu*ns0(us)*(ret(W)-ret(X0))).sum()/(2*PI)
    out['check edges of massless'] = abs((wu*ns0(us)).sum()+gr0(u2)-gr0(u1))
    return {k: float(np.real(v)) for k, v in out.items()}
for sysm, tD, tN, h, l1, l3, curved, loop in (
        ('pure', 1, 0, 0, 200, 200, True, 0), ('mixed', .75, .25, 0, 200, 200, True, 0), ('mixed', .5, .5, .13, 200, 200, True, 0),
        ('mixed', .75, .25, .13, 200, 90, True, 0), ('mixed', .75, .25, .13, 200, 90, False, 0), ('pure', .5, 0, 0, 200, 200, True, 2)):
    o = full(sysm, tD, tN, h, 8., l1, l3, curved, loop=loop); ed = o.pop('check edges of massless'); tot = sum(o.values())
    print('5  %-5s tD=%.2f h=%.2f l=(%g,%g) %s ' % ('D3/D3' if loop else sysm, tD, h, l1, l3, 'curved' if curved else 'flat  '), {k: round(v, 3) for k, v in o.items()}, ' total %.4f' % tot)
    assert ed < 1e-3 and abs(tot) < 2e-4*sum(abs(v) for v in o.values()) and (abs(o['R seam']) > 10 if curved else abs(o['R seam']) < 1e-12)

# ---------------------------------------------------------------- 6. ground-state identity: seam + retained w strip = 0 at every h, every wall
us = sp.symbols('us')
def ground(tD, tN, h, al, l1, l3, bump):
    u1, u2 = 1/l1, PI-1/l3; r, w = nodes(np.log(np.tan(u1/2)), np.log(np.tan(u2/2)), 8); u = 2*np.arctan(np.exp(r)); w = w*np.sin(u)
    f = lambda u: bump*np.sin(PI*(u-u1)/(u2-u1))**2*(1+u); X0 = 2*np.log(al)
    W = lambda u: X0+2*np.log(np.sin(u)/((np.sin(u2)-np.sin(u1))*(u-u1)/(u2-u1)+np.sin(u1)))+f(u)
    gr = 8*PI*(tD/np.tan(u)+tN/np.sin(u)); ns = 8*PI*(tD+tN*np.cos(u))/np.sin(u)**2
    a = .5*(w*gr*du(W, u, 1e-6)*np.exp(-h*W(u))).sum()/(2*PI)
    b = .5*(w*ns*((np.exp(-h*W(u))-np.exp(-h*X0))/h if h else -(W(u)-X0))).sum()/(2*PI)
    return a, b
for args in ((.75, .25, 0, 2.5, 12, 12, 0), (.75, .25, .4, 2.5, 12, 7, .8), (.5, .5, .05, 2.5, 30, 9, -1.1)):
    a, b = ground(*args); assert abs(a+b) < 1e-4*abs(a); print('6  any wall: seam %.5f, retained w strip %.5f' % (a, b), args)
# order h=chi^2 of the seam on its own, closed form, and what it would do to E if its partner were dropped
def seam_h(tD, al, l):
    return -4*tD*(2*(2*l-PI)*np.log(al)-2*PI*np.log(l)+4*l-2*PI+2*PI*np.log(2))
l, a_ = 400., 2.5; q = [ground(.75, .25, e, a_, l, l, 0)[0] for e in (1e-4, -1e-4)]
assert abs((q[0]-q[1])/2e-4/seam_h(.75, a_, l)-1) < 2e-3
n, aa = sp.Integer(2), sp.symbols('a', positive=True)     # row D^4F^4, as check_rho_partners.py
mom = lambda m, k: sp.gamma(n+sp.Rational(3, 2)+sp.Rational(m-k, 2))/sp.gamma(n+sp.Rational(3, 2))*aa**(-sp.Rational(m-k, 2))*sp.gamma(3+k)/2
yy = sp.symbols('y', positive=True); ev = lambda m, k: sp.simplify(mom(m, k).subs(aa, 1/(16*sp.pi**3*yy)))
assert sp.simplify(ev(1, 0)-64*sp.pi*sp.sqrt(yy)/5) == 0 and sp.simplify(ev(0, 1)*sp.sqrt(yy)-4/(5*sp.pi**2)) == 0
for l in (10., 20.):
    print('6  seam alone at order h, al=2.5, l=%g: %.2f h, i.e. |E| = %.1f if the w strip were forgotten' % (l, seam_h(.75, 2.5, l), abs(16/5/PI*seam_h(.75, 2.5, l)/(2*PI))))

# ---------------------------------------------------------------- 7. finite soft momentum: only the double fermion contraction survives the spin sum
for X in (1.7, 3.2):
    for a_, b_ in (('D', 'D'), ('D', 'N'), ('N', 'N')):
        S = lambda k, t, z: th(k if t == 'D' else SWAP[k], z, X)/th(k if t == 'D' else SWAP[k], 0., X)/E(z, X)
        v = [sum(SG[k]*Z('mixed', k, X)*S(k, a_, 2*u)*S(k, b_, 2*u) for k in (2, 3)) + (Z('mixed', 4, X)*S(4, a_, 2*u)*S(4, b_, 2*u) if a_+b_ == 'DD' else 0) for u in (.02, .9, 2.7)]
        assert abs(v[0]-v[1]) < 1e-6*(1+abs(v[1])) and abs(v[1]-v[2]) < 1e-6*(1+abs(v[1]))
        if X > 3: print('7  p^2 term, psi pairs %s%s: spin sum %.4f at every mark position' % (a_, b_, v[1].real))
        assert (abs(v[1]) < 1e-9) == (a_ != b_)

# ---------------------------------------------------------------- 8. with w and w-dagger: pointwise zero inside, X0 b0 on a long Ramond strip
for X, y in ((1.5, .6), (4., 2.2)):                       # all four changers attached, zero-momentum mark: same spin factor for every boson correlator
    v = [SG[k]*th(k, 0., X)**2*th(k, 1j*y/2, X)**2 for k in (2, 3, 4)]; assert abs(sum(v)) < 1e-10*max(map(abs, v))
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'check_annulus_k.py')).read()
K = {}; exec(compile(src.split('# ---------------------------------------------------------------- 1. twisted')[0], 'annulus_k', 'exec'), K)
def rs(T, y, o, s, s0):                                   # X0 at Im z=s on the Ramond strip, other changer round w-dagger
    f = K['Forms'](K['Annulus'](T, y, o, 80), 2, s0); return f.W(*np.meshgrid(.03*K['ring8'], (np.arange(16)+.5)/16+1j*s)).mean().imag
T_ = (2., 2.5, 3.)
m = [rs(T, T-.3, 'D', (T-.3)/2, T-.15) for T in T_]; d = [rs(T, .3, 'D', (T+.3)/2, T-.2) for T in T_]
rates = [-np.log(x[i+1]/x[i])/(2*PI*.5) for x in (m, d) for i in (0, 1)]
print('8  X0 on a Ramond strip with w, w+ elsewhere: decay per unit strip length %s (mixed: 1/2), %s (neutral: 1); no constant' % (np.round(rates[:2], 4), np.round(rates[2:], 4)))
assert abs(rates[1]-.5) < 5e-3 and abs(rates[3]-1) < 5e-3
print('all checks passed')
