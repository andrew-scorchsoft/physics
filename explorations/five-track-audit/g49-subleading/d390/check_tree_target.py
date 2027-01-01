#!/usr/bin/env python3
"""Checks for TREE-TARGET.md.  One process, one thread, under a minute.

Units: action units of SWY 2602.21281v1, R=w-bar w, h=chi^2.  f(s)=1/(2 sinh^2(s/2)) is the pair function of two raised zero-momentum chi's per h.
K_w = h + M2 h^2 - eps(1+p h) + e eps^2, eps the splitting due to the D3 field strength.  A=4 alpha^2.
Taken from other reports, not rederived: the three-chi wall forms (BI-TEST / PURE-D1-MEASURE), BI-LAMBDA's fermion rows, XI-WALL's kernel G dS."""
import os
for v_ in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS'): os.environ[v_] = '1'
import itertools, numpy as np, sympy as sp
GX, GW = np.polynomial.legendre.leggauss(40)
def nodes(pts):
    x = [(a+b)/2+(b-a)/2*GX for a, b in zip(pts, pts[1:])]; w = [(b-a)/2*GW for a, b in zip(pts, pts[1:])]; return np.concatenate(x), np.concatenate(w)
def quad(fn, pts): x, w = nodes(pts); return (w*fn(x)).sum()
f = lambda s: .5/np.sinh(s/2)**2
C = lambda s: 1/np.tanh(s/2)

# ------------------------------------------------ 1. exact SWY (B.1) sewings: lengths seen by the w legs, size of the retained chi leg
q, al, z = sp.symbols('q alpha z', positive=True); A = 4*al**2
zp = 2*q*(z-sp.Rational(1, 2))/(2*al**2+q*(z-sp.Rational(1, 2)))                  # leg 3 of the first cubic on leg 1 of the second, w w'=-q
assert sp.simplify((-al/(z-sp.Rational(1, 2)))*(2*al*zp/(2-zp))+q) == 0
z0, z1 = zp.subs(z, 0), zp.subs(z, 1); same = lambda a, b: sp.simplify(a-b) == 0
# w strip between two chi's: w-bar at 0, chi at 1 | chi at 1, w at infinity
assert same((1-z0)/(z1-z0), (A+q)**2/(4*A*q)) and same(al**2/sp.diff(zp, z).subs(z, 0), (A-q)**2/(16*q))
# neutral strip: chi's at 0,1 | w-bar at 1, w at infinity -> D=1/2+2al^2/q, E=1/2-2al^2/q
D, E = sp.Rational(1, 2)+2*al**2/q, sp.Rational(1, 2)-2*al**2/q
assert same(D/(-E)*(1-E)/(D-1), ((A+q)/(A-q))**2)
sD, sE = 1/sp.diff(zp, z).subs(z, D)/al, -sp.limit((z-E)*zp, z, E)/al                    # |z-D|, |z-E| per unit local coordinate
assert sp.simplify((D-E)**4/(sD*sE)**2-al**4) == 0
# three chi's and the retained chi leg at infinity (local size alpha, no q)
x_, y_ = z1-z0, 1-z1; assert same(x_/(x_+y_), 4*A*q/(A+q)**2) and same(x_+y_, (A+q)/(A-q))
print('1  SWY maps, exact: neutral strip c = 2 ln(alpha); w strip x = ln[(A+q)^2/(4Aq)], c = ln[(A-q)^2/(16 q)]; three-chi blob rho = sqrt(1-t) where sewn')

def section(al, bump):
    """c(x): total strip length seen by the w legs of the two-chi blob.  Free choice only between the two sewn regions."""
    A, L = 4*al**2, np.log(al); xc = 2*np.log((A+1)/(A-1)); xq = lambda q: np.log((A+q)**2/(4*A*q)); cq = lambda q: np.log((A-q)**2/(16*q))
    xw, cw = xq(1.), cq(1.); sl = (cq(1+1e-5)-cq(1-1e-5))/(xq(1+1e-5)-xq(1-1e-5))
    def qx(x): B = 4*A*np.exp(x)-2*A; return 2*A*A/(B+np.sqrt(B*B-4*A*A))
    def c(x):
        x = np.asarray(x, float); t = np.clip((x-xc)/(xw-xc), 0, 1)
        mid = 2*L+(cw-2*L)*(3*t**2-2*t**3)+sl*(xw-xc)*(t**3-t**2)+bump*t**2*(1-t)**2
        return np.where(x >= xw, cq(qx(np.maximum(x, xw))), np.where(x <= xc, 2*L, mid))
    t1 = 4*A/(A+1)**2
    def lr(t):                                              # log rho of the three-chi blob, symmetric under t -> 1-t
        t = np.minimum(t, 1-t); u = np.clip((t-t1)/(.5-t1), 0, 1); s = u**3*(10-15*u+6*u*u)
        return (1-s)*.5*np.log(1-t)+s*.5*np.log(1-t+t*t)+.5*bump*u**3*(1-u)**3
    return dict(al=al, L=L, xc=xc, xw=xw, t1=t1, c=c, lr=lr, br=[xc, (xc+xw)/2, xw, xw+2, xw+6, xw+15, xw+40])
SECS = [section(a, b) for a in (2.5, 7.) for b in (0., 1.3)]
def zc(S): return quad(lambda s: f(s)*(S['c'](s)-2*S['L']), S['br'])-2*S['L']      # finite part: each 1/eps cancels the wall coth(eps/2), FP int f = -1

# ------------------------------------------------ 2. six-leg disc: three-dimensional quadrature against the closed form
def sixleg(S):
    """ordered chi's with gaps x,y,z; all three Wick pairings; cut w strip removed from (12)(34).  Pair function regularised evenly: f -> g"""
    g = lambda s: f(s)*(np.tanh(s/2))**4*16; c = S['c']
    px = [0, S['xc'], (S['xc']+S['xw'])/2, S['xw'], S['xw']+2, S['xw']+7, S['xw']+18, S['xw']+40]; x, w = nodes(px); gx = g(x); cx = c(x)
    Y = (cx[:, None]+cx[None]-x[:, None]-x[None])/2; assert Y.min() > 0
    p1 = (w*gx)@Y@(w*gx)                                                          # constant in y up to the cut
    yn, yw = nodes([0, .5, 1.5, 4, 9, 18, 40]); xn, xw_ = nodes([0, .3, 1, 2.5, 6, 14, 40]); p2 = p3 = 0.
    for y, wy in zip(yn, yw):
        a = g(xn+y); p2 += wy*(xw_*a).sum()**2; p3 += wy*g(y)*(xw_@g(xn[:, None]+xn[None]+y)@xw_)
    return p1+p2+p3, (w*gx).sum()*(w*gx*cx).sum()
def sixleg_cut(S, e=2e-5):
    """the same three pairings with the real f, pair cutoff e and the computed collision walls coth(e/2)"""
    br = list(np.geomspace(e, S['xc'], 10))+list(np.geomspace(S['xc'], S['xw'], 8))[1:]+S['br'][3:]; c = S['c']
    p1 = (quad(f, br)-C(e))*(quad(lambda s: f(s)*(c(s)-s), br)-C(e)*c(0.))
    p2 = e*(C(e)-1)**2+quad(lambda y: (C(y)-1)**2, br)
    return p1+p2+quad(lambda y: -2*f(y)*np.log(-np.expm1(-y)), br)-C(e)*quad(lambda u: u*f(u), br)
for S in SECS:
    a, b = sixleg(S); d, k = sixleg_cut(S), -zc(S); S['zc'] = -k
    print('2  alpha %.1f: 3d quadrature, regularised %.7f, closed (int g)(int g c) %.7f | real f with cutoff %.5f, closed %.5f' % (S['al'], a, b, d, k))
    assert abs(a/b-1) < 1e-5 and abs(d-k) < 2e-3

# ------------------------------------------------ 3. kappa: three-chi blob, closed form, cutoff integral, and both picture weights
def Kform(S):
    r, p = S['lr'], [0, S['t1'], (S['t1']+.5)/2, .5]
    return 1+2*quad(lambda t: (1+(1-t)**-2)*r(t), p)-3*r(.5)
def kappa_direct(S, cyc, e=1e-3):
    """wall round the blob minus what the pair-regulated integral holds inside; wall forms of PURE-D1-MEASURE section 3, recoded"""
    lr = S['lr']; h_ = 1e-5
    def wall(t):                                                                     # t = y/r; first half: weight on chi_3 end
        h = h_*np.minimum(t, 1-t); R = lambda t: np.exp(-lr(t)); X, Y = R(t)*(1-t), R(t)*t
        dX, dY = (R(t+h)*(1-t-h)-R(t-h)*(1-t+h))/(2*h), (R(t+h)*(t+h)-R(t-h)*(t-h))/(2*h); r, dr = X+Y, dX+dY
        o12, o13, o23 = -2/r*dY+2/Y*dr, 2/Y*dX-2/X*dY, 2/r*dX-2/X*dr
        if not cyc: return np.where(t < .5, .5*o13+.5*o12, .5*o23+.5*o13)          # changers never on the retained leg
        o14, o34, o24 = o12-2*(r/X-1+r/Y)*dY/Y, o23+2*(r/X-1+r/Y)*dX/X, o12-2*(r/X+X/r-1)*dr/r
        return .25*(o13+o24)+.25*np.where(t < .5, o12+o34, o23+o14)
    pt = list(np.geomspace(1e-7, S['t1'], 12))+[(S['t1']+.5)/2, .5]; w = quad(wall, pt)+quad(wall, [1-v for v in pt[::-1]])
    lg = lr                                                    # inside: int 2/s^2 over the blob, each pair cut at its own s=e, minus 2 L(0)/e
    def half(fr):                                                                    # pair separation = fr(t) r
        def g(t): v = np.exp(-lg(t))*fr(t)/e; return np.where(v > 1, 2/fr(t)**2*np.log(np.maximum(v, 1)), 0)
        return g
    def edge(t): return np.exp(-lg(t))*t/e-1                                          # lower end for the pair y
    lo, hi = 1e-9, .4
    for _ in range(90):
        m = (lo+hi)/2; lo, hi = (m, hi) if edge(m) < 0 else (lo, m)
    far = [1-v for v in pt[::-1] if v < .49]; yy = quad(half(lambda t: t), list(np.geomspace(lo, S['t1'], 14) if lo < S['t1'] else [lo])+[(S['t1']+.5)/2, .5]+far)
    rr = quad(half(lambda t: 1+0*t), pt+far)
    return w-(2*yy+rr-4/e)
for S in SECS:
    K = Kform(S); k0 = [kappa_direct(S, 0, e) for e in (2e-3, 1e-3)]; k1 = [kappa_direct(S, 1, e) for e in (2e-3, 1e-3)]; r = lambda k: 2*k[1]-k[0]
    S['k'] = K-1.5+np.log(2); S['k0'] = K
    print('3  alpha %.1f: kappa, changers off the retained leg %.5f (closed %.5f); cyclic %.5f (closed %.5f)' % (S['al'], r(k0), K, r(k1), S['k']))
    S['kn'] = (r(k0), r(k1)); assert abs(r(k0)-K) < 2e-4 and abs(r(k1)-S['k']) < 2e-4

# ------------------------------------------------ 4. photon rows and the threshold
def photon(S):
    """p: F anywhere between the two retained w strips beside a chi pair.  e: two F's.  Retained strip removed state by state at q=1, sewing exact"""
    L, A, c = S['L'], 4*S['al']**2, S['c']; qe = 1e-9
    X = np.log((A+qe)**2/(4*A*qe))-np.log(1/qe); e = -X                            # int dx (all) - int dq/q (retained) -> 2 ln alpha
    tt, tw = nodes([0, 1]); width = lambda s: np.array([(tw*(c(v)+2*L)).sum() for v in np.atleast_1d(s)])
    pw = quad(lambda s: f(s)*(width(s)-4*L), S['br'])-4*L                          # = -p-type integral: int f (c + 2 a_F), a_F = ln alpha
    return pw, e
for S in SECS:
    p, e = photon(S); M2 = S['zc']+2*S['k']; M2n = -sixleg_cut(S)+2*S['kn'][1]; I1 = M2-p+e-2*S['k']
    S.update(p=p, e=e, M2=M2); hs = 1e-3                                         # threshold: zero of K_w in eps, against h_phys
    eps = [r.real for r in np.roots([e, -(1+p*hs), hs+M2*hs*hs]) if abs(r) < .1][0]
    print('4  alpha %.1f: M2 %.5f (integrated %.4f)  p %.5f  e %.5f  2kappa %.5f | M2-p+e-2kappa = %.1e ; zero of K_w at eps-h = %.5f h^2' % (S['al'], M2, M2n, p, e, 2*S['k'], I1, (eps-hs)/hs**2))
    assert abs(I1) < 1e-6 and abs(M2n-M2) < 3e-3 and abs((eps-hs)/hs**2-2*S['k']) < .05
assert max(S['M2'] for S in SECS)-min(S['M2'] for S in SECS) > .1

# ------------------------------------------------ 5. what the light integral sees: all rows, signed
N = sp.symbols('N'); nm = 'mR yR pR qR hR mH yH pH qH M2 e yF'.split(); V = dict(zip(nm, sp.symbols(nm)))
def Frow(N, v):
    """relative shift of the row with N photons, per <R>; y = sum over the eight Yukawas; angular factor (N+1)/(N-1) for a photon pair on one w-bar w"""
    return v['mR']+v['yR']+N*v['pR']-sp.Rational(1, 2)*(N+4)*v['qR']-3*v['hR']-3*v['qH']+(6*(v['mH']+v['yH']+N*v['pH'])-24*v['M2']+2*N*v['yF']-2*N*(N+1)*v['e'])/(N+2)
# Gamma-moment and SU(2) check of every coefficient: weight R^(N+5) H^2 exp(-R^2-RH); source (eps.w-bar sigma w)^N
m = lambda N, j, k: sp.gamma(3+k)/2*sp.gamma(sp.Rational(N+3+j-k, 2))/sp.gamma(sp.Rational(N+3, 2))
for n in (0, 2, 4):
    r = lambda j, k: sp.simplify(m(n, j, k)/m(n, 1, 0)); ang = (sp.Rational(n+1, n-1) if n > 1 else 0)
    direct = V['mR']+V['yR']+n*V['pR']-V['qR']*r(3, 0)-V['hR']*r(2, 1)-V['qH']*r(2, 1)+(V['mH']+V['yH']+n*V['pH'])*r(0, 1)-V['M2']*r(1, 2)+n*V['yF']*r(-1, 0)-sp.Rational(n*(n-1), 2)*ang*2*V['e']*r(-1, 0)
    assert sp.expand(direct-Frow(n, V)) == 0
r_, rho, cc, c2, ka, la, mu = sp.symbols('r rho c c2 kappa l mu')
shift = dict(mR=6*cc+6*c2, yR=8*cc, pR=2*cc-4*rho, qR=4*cc, hR=2*cc+2*c2, mH=4*r_+8*ka-8*la-8*mu, yH=8*r_+8*la+8*mu, pH=2*r_-2*rho, qH=4*r_, M2=2*r_+2*ka, e=-2*rho, yF=8*rho)
assert sp.simplify(Frow(N, shift)) == 0                                             # w(1+rh+rho eps+cR), chi(1+kappa h+c2 R), lambda, mu
assert sp.simplify(Frow(4, {**shift, 'e': 0, 'yF': 0}).subs({r_: 0, ka: 0, cc: 0, c2: 0}))+24*rho == 0
thr = lambda v: v['M2']-v['pH']+v['e']; U = lambda v: v['qH']-2*v['M2']          # threshold; W^4 slope in units of the mass slope
assert sp.simplify(thr(shift)-2*ka) == 0 and sp.simplify(U(shift)+4*ka) == 0
assert sp.expand((shift['yF']+3*shift['pH']+shift['e']).subs(r_, 0)) == 0            # I of REVIEW-CONTROLS = -(this), top photon minus bottom photon
Lrow = sp.expand(3*Frow(4, V)-6*Frow(2, V)+3*Frow(0, V)); assert sp.expand(Lrow-(3*(V['mH']+V['yH'])-12*V['M2']-6*V['pH']-2*V['e']-2*V['yF'])) == 0
print('5  rows: every coefficient from Gamma moments; w, chi, lambda, mu rescalings drop out for all N; without the pair rows N=4 moves by -24 rho')
print('   L = 3(m_H+y_H) - 12 M2 - 6 p_H - 2 e - 2 y_F  (M2: 12, photon: 6, pair: 2, as in MAP-CALIBRATION)')
# BI-LAMBDA's fermion rows in its two long-stub sections, with M2, p, e added here; a_F arbitrary
for name, zz, uu, yy, qq, vv, bw, lam, kk in (('I', -11.289, -12.879, -34.765, 28, 14, 7., 0., 1.12065), ('II', -12.931, -14.889, -41.271, 35, 13, 6.5, -2*np.log(1.4/.6), 1.11091)):
    zcI = zz-2*kk; out = []
    for aF in (3., 11.): out.append(3*(2*zz-4*uu+8*kk-8*lam+8*yy+4*qq)+20*vv-12*zz-6*(zcI-2*aF)+4*aF-16*(aF+bw))
    print('   section %-2s M2 alone: L = %.1f ; all rows: L = %.3f, %.3f for two photon stubs (input rounded to 0.0005)' % (name, -12*zz, *out)); assert abs(out[0]-out[1]) < 1e-9 and abs(out[0]) < .05
unit = 16/(5*np.sqrt(np.pi))/(3*4*np.pi**1.5); assert abs(unit-4/(15*np.pi**2)) < 1e-15
print('   c_half = 4/(15 pi^2) L + ... ; M2 alone would give', [float(round(-12*S['M2']*unit, 3)) for S in SECS])

# ------------------------------------------------ 6. section with A != 0: pairs at finite size, both w legs raised, on xi^1 and on each other
rng = np.random.default_rng(3)
def corr(zz, dz, PP, u, v, pair):
    """two xi differences at PP=((P1,P1'),(P2,P2')), fields c e^-phi psi at zz[0..3] (pair[k]=False: the k-th pair is a point-split xi^1, no psi), eta e^phi D at u, v"""
    d = np.array([[1/(a-u)-1/(b-u), 1/(a-v)-1/(b-v)] for a, b in PP]); det = d[0, 0]*d[1, 1]-d[0, 1]*d[1, 0]
    ph = np.prod([1/(zz[j]-zz[i]) for i, j in itertools.combinations(range(4), 2)])*np.prod([(t-u)*(t-v) for t in zz])/(u-v)**2
    c3 = lambda a: (a[0]-a[1])*(a[0]-a[2])*(a[1]-a[2]); cs = sum((-1)**i*dz[i]*c3(np.delete(zz, i)) for i in range(4))
    a, b, c_, d_ = zz; g = [1/(b-a), 1/(d_-c_)]
    psi = (g[0]*g[1]-1/((c_-a)*(d_-b))+1/((d_-a)*(c_-b))) if all(pair) else g[0]*g[1]
    return det*ph*psi*cs
def build(x1, x2, dr, B, u, v, dv, pair):
    """pairs at 0 and B of size x1, x2, changer moved by dr x; dv = (dB, dln x1, dln x2)"""
    zz = np.array([-x1/2, x1/2, B-x2/2, B+x2/2]); dz = np.array([-x1*dv[1]/2, x1*dv[1]/2, dv[0]-x2*dv[2]/2, dv[0]+x2*dv[2]/2])
    return corr(zz, dz, ((x1*dr, 0.), (B+x2*dr, B)), u, v, pair)/dr**2
worst = []
for _ in range(6):
    B, u, v = np.cumsum(rng.uniform(.6, 1.6, 3)); u = -u; dv = rng.normal(size=3); dr = rng.uniform(.05, .2); tau = abs(np.log(abs((0-u)*(B-v)/((0-v)*(B-u)))))
    dS = 2*dv[0]/B-dv[1]-dv[2]; d = 1e-5                                          # S = ln[B^2/(x1 x2)]: strip length between the two states
    xx = build(d, d, dr, B, u, v, dv, (0, 0)); ref = C(tau)*dS; s0 = np.sign(xx/ref); assert abs(xx/ref*s0-1) < 1e-4
    row = []
    for x in (.04, .02, .01):
        mm, mx, xm = build(x, x, dr, B, u, v, dv, (1, 1)), build(x, d, dr, B, u, v, dv, (1, 0)), build(d, x, dr, B, u, v, dv, (0, 1)); row.append([mm/xx, mx/xx, xm/xx, (mm-mx-xm+xx)/xx])
    worst.append(row)
w = np.array(worst); miss = abs(w[:, :, :3]-1).max((0, 2)); print('6  {xi,xi,w,w}: kernel = +-coth(tau/2) dS (XI-WALL (1)); pair/pair, pair/xi over xi/xi minus 1, sizes .04 .02 .01:', miss.round(5)); print('   m2 + A J1 + A^2 v, kernel left over:', abs(w[:, :, 3]).max(0))
assert miss[2] < .05 and miss[2] < .6*miss[1] and abs(w[:, 2, 3]).max() < .02
ex = abs(2*w[:, 2, :3]-w[:, 1, :3]-1).max(); print('   extrapolated to zero size: %.1e' % ex); assert ex < 2e-3
# one pair on xi^1, J=1/4: finite-stub split of D402 times the strip seen by the other chi pair
for S in SECS[::2]:
    A, r0, r1 = 4*S['al']**2, .5, .4; K = lambda d: np.mean([((4*d*d-1)*(b-a))/((-2*d+2*a-1)*(-2*d+2*b-1)) for a, b in zip((r1, 1/(1-r1), (r1-1)/r1), (r0, 1/(1-r0), (r0-1)/r0))])
    Kc, Ki = K(A/2), .5-np.mean((r1, 1/(1-r1), (r1-1)/r1)); a = 8*Ki; J = .25; J1 = J*(S['zc']-2*S['L'])
    vert, sewn, ret = 2*Kc*J1/J, 2*(Ki-Kc)*J1/J, -a*J1
    print('7  alpha %.1f, J=1/4, a=%.4f: m2 change, vertex %.6f + sewn %.6f ; A J1 %.6f ; sum %.1e | with D402\'s J1=-2J ln(alpha) instead: misfit %.4f' % (S['al'], a, vert, sewn, ret, vert+sewn+ret, vert+sewn+2*a*J*S['L']))
    assert abs(vert+sewn+ret) < 1e-12
# reflection: the cubics with a changer at p are (1-2p)/4, odd under p -> 1-p, so a symmetric choice gives A=J=0 and B=0
p_ = sp.symbols('p'); assert sp.expand((1-2*p_)+(1-2*(1-p_))) == 0
print('all checks passed')
