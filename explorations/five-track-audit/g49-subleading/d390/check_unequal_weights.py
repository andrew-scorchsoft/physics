#!/usr/bin/env python3
"""Checks for UNEQUAL-WEIGHTS.md: one D(-1), unequal picture weights on two colliding phi, the auxiliary xi^1 and its annulus tadpole.

Reused, read only: the strip and xi^1-disc correlators and the row bookkeeping of check_pure_d1_measure.py (sections 1-4, before its tests), the Fock
space of check_blind_gauge.py, and two functions of check_bi_lambda.py.  New here: changers at arbitrary points for all four rows, a cyclic vertex that
does source xi^1, the xi^1 annulus with theta functions, the phi phi collision wall on the annulus.  One process, one thread, about a minute."""
import os
for v_ in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS'): os.environ[v_] = '1'
import io, contextlib, itertools, numpy as np, mpmath as mp
HERE = os.path.dirname(os.path.abspath(__file__))
def load(name, stop, ns):
    """run the part of another script before the marker `stop`"""
    s = open(os.path.join(HERE, name)).read(); assert stop in s, name
    with contextlib.redirect_stdout(io.StringIO()): exec(s.split(stop)[0], ns)
    return ns

# ------------------------------------------------ 1. a(P): phi phi -> xi^1, operator products in Fock space
K = load('check_blind_gauge.py', 'def phiop(k):', {'__name__': 'x'}); F, fp, lin = K['F'], K['fieldproduct'], K['lin']
c_, e_, J_, psi_, E_ = K['c'], K['e'], K['J'], K['psi'], K['E']
Xphi = lambda s, l: lin((F(1, 2), fp(s, [c_, J_], l)), (F(-1, 4), fp(s, [e_, E_(1), psi_], l)))
st = Xphi(K['vac'], F(0)); cEta = list(K['DD'])[0]
A1, A2 = Xphi(K['VV'], F(0)), fp(st, [c_, E_(-1), psi_], F(0))
assert A1 == {cEta: F(-1, 4)} and A2 == {cEta: F(1, 4)} and K['DD'] == {cEta: F(-1, 2)}
# N^2=8: (P-Q)(-1/4)(8) h c eta - (1/2) xi c eta = 0  =>  xi = -4(P-Q)h
aP = lambda P: 4*(2*P-1)
print('1  (X phi)phi -> -c eta/4, phi(X phi) -> +c eta/4, Q xi = -c eta/2: saddle xi = -a h, a = 4(P-Q) = 8(P-1/2)')
assert K['Xm'](K['XI1']) == {((('c', 1),), (), 0, (1,), (), ()): F(1, 2), ((('c', 0),), (), 0, (), (), ()): F(-1, 4)}
# level-0 trace with the changer as X_0 on either side of xi^1 (NS; Ramond gives 0)
V = lambda s, l: fp(s, [c_, K['dc'], K['dxi'], E_(-2)], l); b0, vac = K['b0'], K['vac']
base = [(fp(vac, [c_, E_(-1), psi_], F(0)), 10), (K['LAM'], 1), (fp(vac, [c_, e_], F(0)), 1)]; S0 = [(x, m) for s, m in base for x in (s, K['mode'](s, 'c', 0))]
def tr(op):
    r = 0
    for s, m in S0: k = list(s)[0]; r += m*(-1)**K['par'](k)*op(s).get(k, F(0))/s[k]
    return r
Xm = K['Xm']; fock = [tr(lambda s: b0(Xm(V(s, F(n)), n))) for n in range(4)]; inside = [tr(lambda s: b0(V(Xm(s, -n), F(0)))) for n in range(4)]
assert fock == [F(-2), F(-9, 2), F(-4), F(-4)] and inside == [-x for x in fock]
print('   level-0 trace of X(z) xi^1(1), coefficients of z^-n:', *fock, '; other side: opposite sign')

# ------------------------------------------------ 2. the xi^1 tadpole on the annulus, changer at strip distance u
mp.mp.dps = 30
def jt(j, x, T): return mp.jtheta(j, x/(2j), mp.exp(-T/2))
def E1(x, T): return mp.jtheta(1, x/(2j), mp.exp(-T/2))*2j/mp.jtheta(1, 0, mp.exp(-T/2), 1)
def eta12(T): return mp.exp(-T/2)*mp.qp(mp.exp(-T))**12
SG = {3: 1, 4: -1, 2: -1}; th0 = lambda T: {j: jt(j, 0, T) for j in SG}
def pref(T, nd):
    """ten psi (signs of the spin sum); nd: D(-1)/D3, four of them with mixed boundary conditions"""
    t0 = th0(T); return {3: t0[3]**3*t0[2]**2, 2: -t0[2]**3*t0[3]**2} if nd else {j: SG[j]*t0[j]**5 for j in SG}
def omega(u, T, w): return -mp.mpf(1)/4*E1(2*u, T)/E1(u, T)**2*sum(k*jt(d, 0, T)/jt(d, u, T)**2 for d, k in w.items())       # closed form
def tad(u, T): return omega(u, T, pref(T, 0))/2/eta12(T)
def direct(u, T, x0=mp.mpc('.37', '.61')):
    """-1/4 (2 d_y + d_w) of C(w) d_x<xi(x0) xi(x) eta(y) e^2phi(w) e^-2phi(0)>, b(w) dc(0) without its zero mode"""
    q = mp.exp(-T); C = lambda w: mp.nsum(lambda n: n*(mp.exp(-n*w)+mp.exp(n*w)*q**n)/(1-q**n), [1, mp.inf]); tot = 0
    for j, k in pref(T, 0).items():
        bg = lambda x, y, w: jt(j, x0+x-2*y+2*w, T)/(jt(j, x-y+2*w, T)*jt(j, x0-y+2*w, T))*E1(x0-x, T)/(E1(x0-y, T)*E1(x-y, T))*E1(w, T)**4
        Fw = lambda y, w: C(w)*mp.diff(lambda x: bg(x, y, w), 0)
        tot += k*(2*mp.diff(lambda y: Fw(y, u), u)+mp.diff(lambda w: Fw(u, w), u))
    return -tot/4/2/eta12(T)
for T, u in ((9, 1.3), (4, .9), (2, .35)):
    T, u = mp.mpf(T), mp.mpf(u); assert abs(tad(u, T)/direct(u, T)-1) < 1e-10 and abs(tad(-u, T)+tad(u, T)) < 1e-25
u = mp.mpf('1.1'); ns = lambda u: -mp.coth(u/2)*(12-4*mp.cosh(u)-8/mp.cosh(u/2)**2)/4
assert abs(tad(u, mp.mpf(60))-ns(u)) < 1e-10
print('2  tadpole density = -(1/4) E(2u)/E(u)^2 sum_d (+-) theta_d(0)^6/theta_d(u)^2 (GSO, eta^-12): equals the direct correlator; odd in u')
T = 2*mp.pi; t0 = th0(T); B = {j: t0[j]**4 for j in SG}; v = {j: mp.diff(lambda x: jt(j, x, T), 0, 2)/t0[j] for j in SG}; Xh = B[2]*B[4]/B[3]*(v[2]-v[4])**2
u = mp.mpf('1e-4'); S4 = sum(SG[j]*t0[j]**5/jt(j, 2*u, T) for j in SG)/u**4/Xh; w3 = tad(u, T)*eta12(T)/u**3/Xh
assert abs(S4+6) < 1e-6 and abs(w3-.25) < 1e-6
print('   D400 spin sum: u^4 coefficient = -6 B2 B4 (v2-v4)^2/B3 reproduced; the full density starts as +(1/4) B2 B4 (v2-v4)^2/B3 u^3/eta^12')
leg = lambda T, f=.25, n=48: mp.re(sum(tad(min(mp.mpf(1), f*T)+2j*mp.pi*k/n, T) for k in range(n))/n)
assert abs(leg(mp.mpf(30))+2) < 1e-10
print('   changer as X_0 on the legs, density at T = 12, 6, 3, 2, 1, .7:', *[mp.nstr(leg(mp.mpf(x)), 6) for x in (12, 6, 3, 2, 1, .7)], '(diverges at the closed end)')
print('   changer at u = T/10, density at T = .5, 1, 3, 12, 30, 60:', *[mp.nstr(mp.re(tad(mp.mpf(x)/10, mp.mpf(x))), 4) for x in (.5, 1, 3, 12, 30, 60)], '(grows at the open end)')
assert abs(leg(mp.mpf(.7))) > 1e6 and abs(tad(mp.mpf('.05'), mp.mpf('.5'))) < 1e-4 and abs(tad(mp.mpf(6), mp.mpf(60))) > 50
mp.mp.dps = 15; heavy = mp.quad(lambda T: -leg(T)-2, [2, 3, 5, 9, 20, 40]); mp.mp.dps = 30
print('   legs for T>2, canonical below: a T = -16(P-1/2)^2 [2(L-2) + %.5f]; the first part is the light strip, 32 (P-1/2)^2 per unit length' % heavy)

# ------------------------------------------------ 3. collision wall of the two-phi annulus = a x tadpole, without using either to fix the other
def coll(P, T, w):
    """finite part of (xi_j - xi_P) eta e^phi psi(k) c e^-phi psi(j) as k -> j, odd part under exchange"""
    f = lambda k, j: sum(x*jt(d, P-k, T)/(jt(d, P-j, T)*jt(d, 0, T)**2)*jt(d, k-j, T) for d, x in w.items())*E1(j-P, T)/(E1(j-k, T)*E1(P-k, T))
    g = lambda x: (f(x/2, -x/2)+f(-x/2, x/2))/2; h = mp.mpf('5e-7'); return (4*g(h)-g(2*h))/3
for nd in (0, 1):
    for T, P in ((3, '.8'), (6, '1.7'), (1, '.2')):
        T, P = mp.mpf(T), mp.mpf(P); w = pref(T, nd)
        for ww in [w]+[{d: x} for d, x in w.items()]: assert abs(coll(P, T, ww)/omega(P, T, ww)+2) < 1e-9
# two collisions: W_coll = -2(P-Q) coll = 4(P-Q) omega = a T: then W - a T does not move
print('3  moving the second changer off the phi phi node adds W_coll = 4(P-Q) x tadpole = a T, per spin structure, D(-1)/D(-1) and D(-1)/D3')

# ------------------------------------------------ 4. four rows with changers at arbitrary points
N = load('check_pure_d1_measure.py', '# path independence of the phi walls', {'__name__': 'x'}); sp = N['sp']; fz, R = N['fz'], sp.Rational
a1, a2, c4, c1, ws, ss = (N[k] for k in ('a1', 'a2', 'c4', 'c1', 'w', 's')); p, qq, Y, W_, u, v, z1, z2, z3 = sp.symbols('p qq Y W_ u v z1 z2 z3')
swp = lambda e: sp.sympify(e).subs({p: qq, qq: p}, simultaneous=True); D2 = lambda f, P: fz((2*sp.diff(f, Y)+sp.diff(f, W_)).subs({Y: P, W_: P}))
second, first = N['second'], N['first']; av = lambda e, c, d: N['avg_in'](N['avg_out'](e, p, c), qq, d)
TPQ = fz(-first(a1, a2, p)+second(a1, qq, p, N['bcT'])); XPQ = fz(-second(a1, qq, p, N['one']))
assert fz(TPQ-first(a2, a1, p)-second(a2, qq, p, N['bcT'])) == 0 and fz(TPQ-swp(TPQ)) == 0 and fz(XPQ-swp(XPQ)) == 0
assert fz(av(TPQ, c4, c1)-N['gT']['AB']) == 0 and fz(av(XPQ, c4, c1)-N['gx']['AB']) == 0
FPQ = [N['form']((0, 0), [p, qq], k) for k in range(4)]; assert all(fz(x-swp(x)) == 0 for x in FPQ)
# gauge parameter at 0, phi at u, v
xi2 = lambda a, P, y: 1/(a-y)-1/(P-y)+(a-P)/y**2; zg = (u, v)
def g1(i, P): a, b = zg[i], zg[1-i]; return fz(xi2(b, P, a)*a**2/b**2)
def g2(i, k):
    n = zg[1-k]; return D2(xi2(zg[i], qq, Y)*n/((W_-n)*W_)*W_**4*(W_-u)**2*(W_-v)**2/((u-v)*(u*v)**2)/(u-v), p)
GPQ = [fz((2*g1(0, p) if m else 0)-2*(-1)**m*g2(0, m)) for m in (0, 1)]; GPb = [fz((0 if m else -2*g1(1, p))-2*(-1)**m*g2(1, m)) for m in (0, 1)]
assert all(fz(x-y) == 0 and fz(x-swp(x)) == 0 for x, y in zip(GPQ, GPb))
du, dv, d1, d2, d3 = sp.symbols('du dv d1 d2 d3'); og = N['om_gauge'](u, v, c4, du, dv)
assert fz(N['avg_out'](2*g1(0, p), p, c4)*dv-og['u4']) == 0 and fz(N['avg_out'](-2*g1(1, p), p, c4)*du-og['v4']) == 0
# three phi at z1, z2, z3, retained phi at infinity
zz = (z1, z2, z3); pf = lambda a, b, c: 1/(a-b)-1/(a-c)+1/(b-c)
omp = N['om_phi'](z2-z1, z3-z2, d2-d1, d3-d2); cp = lambda e: [fz(sp.expand(e).coeff(x)) for x in (d1, d2, d3)]; add = lambda *a: [fz(sum(x)) for x in zip(*a)]
def k1(i, j, P):
    k = 3-i-j; I, J, Kz = zz[i], zz[j], zz[k]; sg = (j-i)*(k-i)*(k-j)//2; x = 2*sg*(1/(J-I)-1/(P-I))*(I-J)*(I-Kz)/(J-Kz)*pf(I, J, Kz)
    r = [0, 0, 0]; r[j], r[k] = x, -x; return add(cp(omp[tuple(sorted((i+1, j+1)))]), r)
def k2(i):
    o = []
    for m in range(3):
        a, b = [zz[n] for n in range(3) if n != m]
        o.append(-2*(-1)**m*D2((1/(zz[i]-Y)-1/(qq-Y))*(a-b)/((W_-a)*(W_-b))*sp.prod([(W_-z)**2 for z in zz])/((z1-z2)*(z1-z3)*(z2-z3))*pf(*zz), p))
    return o
KPQ = add(k1(0, 1, p), k2(0)); assert all(x == 0 for x in add(k1(0, 1, p), [-x for x in k1(0, 2, p)]))
KPb = add(k1(2, 0, p), k2(2)); assert all(fz(x-y) == 0 and fz(x-swp(x)) == 0 for x, y in zip(KPQ, KPb))
assert all(fz(N['avg_out'](x, p, c4)-y) == 0 for x, y in zip(k1(0, 1, p), cp(omp[1, 4])))
print('4  forms with both changers at arbitrary points: independent of the order of moves, symmetric, averages reproduce the leg forms (W, z, g, kappa)')
lam = lambda a, e: sp.lambdify(a, e, 'numpy', cse=True)
fT, fX, fF, fG, fK = lam((a1, a2, p, qq), TPQ), lam((a1, a2, p, qq), XPQ), lam((a1, a2, p, qq), FPQ), lam((u, v, p, qq), GPQ), lam((z1, z2, z3, p, qq), KPQ)
body = open(os.path.join(HERE, 'check_pure_d1_measure.py')).read().split('# ------------------------------------------------ 4.')[1].split('q4 = R(1, 4)')[0]; exec('#'+body, N)
t, Lq, dLq, c, dc = (N[k] for k in ('t', 'Lq', 'dLq', 'c', 'dc')); PP = sp.symbols('PP'); QQ = 1-PP
LIT = [{(1, 3): PP*PP, (1, 4): PP*QQ, (2, 3): PP*QQ, (2, 4): QQ*QQ}, {(2, 4): PP*PP, (1, 2): PP*QQ, (3, 4): PP*QQ, (1, 3): QQ*QQ}]
rL = [lam((t, Lq, dLq, c, dc, PP), N['rows'](x)) for x in LIT]; lit = lambda T, sec, P, half: np.array(rL[half](T, *sec(T), P), float)[:4]
def gen(T, sec, P, Q):
    """dt-integrands of W, z/2, kappa, g with changers at the points P, Q of the four-leg vertex (legs 0, t, 1, infinity)"""
    lq, d1_, cc, d2_ = sec(T); ps, dps = {1: 0., 2: T, 3: 1.}, {1: 0., 2: 1., 3: 0.}; W = Z = 0.; r = np.exp(-lq)
    X, Yy = r*T, r*(1-T); dX, dY = r*(1-d1_*T), r*(-1-d1_*(1-T)); beta = (2/Yy+1/(X+Yy))*dX-(2/X+1/(X+Yy))*dY
    k = fK(0., X, X+Yy, r*P, r*Q); G = beta
    for i in (1, 2, 3):
        o = [j for j in (1, 2, 3) if j != i]; hi, lw = (o[0], o[1]) if i == 3 else (o[1], o[0]); A, Bb = ps[hi]-ps[i], ps[lw]-ps[i]; dA, dB = dps[hi]-dps[i], dps[lw]-dps[i]
        g0, dg = {1: (T, 1.), 2: (T*(1-T), 1-2*T), 3: (1-T, -1.)}[i]; l0, l4, dl0, dl4 = np.log(g0)-lq, -lq, dg/g0-d1_, -d1_
        sg = (-1 if i == 2 else 1)*(1 if i == 3 else -1); dx = dA/A-dB/Bb; a_, b_ = P-ps[i], Q-ps[i]
        W += sg*(8*A*Bb/(A-Bb)**2*(-l0-l4)*dx+fT(A, Bb, a_, b_)*(-dl0-dl4)+fX(A, Bb, a_, b_)*dx)
        f = fF(A, Bb, a_, b_); Z += sg*.5*(f[0]*dA+f[1]*dB+f[2]*dl0+f[3]*dl4)
        uu, vv = r*(ps[o[1]]-ps[i]), r*(ps[o[0]]-ps[i]); g = fG(uu, vv, r*a_, r*b_)
        G += (1 if i != 2 else -1)*(g[0]*(r*(dps[o[1]]-dps[i])-d1_*uu)+g[1]*(r*(dps[o[0]]-dps[i])-d1_*vv))
    return np.array([W, Z, -(k[1]*dX+k[2]*(dX+dY)-beta), G])

# ------------------------------------------------ 5. a cyclic cubic vertex that does source xi^1
# legs 0, 1, infinity; the changer sits with weight 1/3 at p0, 1/(1-p0), (p0-1)/p0.  With phi at 0, 1 and xi^1 at infinity the coupling is 1-2P times that of leg 1
coup = lambda P: fz(sp.diff((W_-z1)*(W_-z2), W_).subs({W_: P})/(z1-z2)).subs({z1: 0, z2: 1}); assert fz(coup(p)-(1-2*p)) == 0
images = lambda p0: (p0, 1/(1-p0), (p0-1)/p0); alpha = lambda p0: sum(1-2*x for x in images(p0))/3
def solve(P):
    lo, hi = .13, .5
    for _ in range(80):
        m = (lo+hi)/2; lo, hi = (m, hi) if alpha(m) > 2*P-1 else (lo, m)
    return lo
def legal(T, sec, p0, end):
    """product of two such cubics, for legs (1,2)(3,4) near t=0 and its cyclic image near t=1"""
    T0 = 1-T if end else T; s1 = [T0*p0, T0/(1-p0), T0*(p0-1)/p0]; s2 = [T0*(s-1)/(s-T0) for s in s1]
    if end: s1, s2 = [T/(1-s) for s in s1], [T/(1-s) for s in s2]
    return sum(gen(T, sec, a, b) for a in s1 for b in s2)/9
def mk(q, cen): return sp.lambdify(t, [sp.log(q), sp.diff(sp.log(q), t), cen, sp.diff(cen, t)], 'numpy')
q0, k0 = sp.sqrt(1-t+t**2), R(1, 2)+R(1, 4)*t*(1-t)*(1-2*t)
SEC = {'I ': mk(q0, k0), 'II': mk(q0*(1+R(17, 10)*(t*(1-t))**2), k0+R(23, 10)*(t*(1-t))**2*(1-2*t))}
comb = np.array([1, -1, -12, 1.]); GL = np.polynomial.legendre.leggauss(36)
def integ(f, top, logc):
    """int_eps^top, returned without  logc*log(1/eps)"""
    return sum(w*top*y*(f(top*y*y)-logc/(top*y*y)) for y, w in ((.5*(x+1), w) for x, w in zip(*GL)))+logc*np.log(top)   # T = top y^2
two = np.array([0, 0, 2., 2.]); worst = 0
print('5  rows W, z/2, kappa, g (l = 0) ; finite parts, with the coefficient of log(1/eps) in W and z/2')
for n, sec in SEC.items():
    half = lambda T: lit(T, sec, .5, 0)+lit(1-T, sec, .5, 1); H = integ(half, .5, two); print('   %s P=0.5   ' % n, H.round(5), ' W-z/2-12k+g = %.1e' % (comb@H)); assert abs(comb@H) < 5e-5
    for P in (1., .75, .6):
        d = P-.5; L = integ(lambda T: lit(T, sec, P, 0)+lit(1-T, sec, P, 1)-half(T), .5, 2*d*d*np.array([1, 1, 0, 0])); p0 = solve(P)
        f = lambda T: legal(T, sec, p0, 0)+legal(1-T, sec, p0, 1)-half(T); C = [integ(f, top, 8*d*d*np.array([1, 1, 0, 0])) for top in (.05, .08)]
        worst = max([worst]+[abs(comb@f(T)) for T in (.003, .01, .04, .08)]); w1 = 1e-3*f(1e-3)[1]
        print('   %s P=%-5s leg weights P,1-P:' % (n, P), (H+L).round(4), 'log %.3f, sum %.0e' % (2*d*d, comb@(H+L)), '| cyclic, p0=%.4f:' % p0, (H+C[1]).round(4), 'log %.2f, sum %.0e' % (8*d*d, comb@(H+C[1])))
        assert abs(comb@(H+L)) < 5e-5 and abs(comb@(H+C[0])) < 5e-5 and abs(comb@(H+C[1])) < 5e-5 and abs(w1-8*d*d) < .05
assert worst < 1e-7
print('   cyclic vertex: W - z/2 - 12 kappa + g does not move, point by point in t (+ image 1-t): %.0e; log of z/2 = 2(2P-1)^2 is the phi exchange with the same coupling' % worst)
# the same coupling read in two channels from leg weights (P, 1-P, 0 on the retained leg), both orders, in units of the coupling with the changer on the first phi
for P in (1., .75, .6): assert abs(2*(P-(1-P))-(-2)*((1-P)-P)) < 1e-12 and abs(((1-P)*1+P*(-1))-(-(2*P-1))) < 1e-12
print('   leg weights P,1-P,0: phi phi -> xi gives 2(2P-1), phi xi -> phi gives -(2P-1). One cubic vertex cannot do both unless P=1/2')

# ------------------------------------------------ 6. mixed brane pair
T = mp.mpf(3); w = pref(T, 1); assert abs(omega(mp.mpf('.7'), T, w)+omega(mp.mpf('-.7'), T, w)) < 1e-25 and abs(omega(mp.mpf('.7'), T, w)) > 1e-3
M = load('check_bi_lambda.py', 'SEC = [', {'__name__': 'x'}); om, cf, quad, logp = M['om'], M['cfun'], M['quad'], M['logp']; cm, dcm = cf(7., 0.); odd = []
for e in (1e-3, 1e-4, 1e-5):                      # Yukawa disc {mu-bar, w, lambda, phi, phi}: wall where the pair reaches the mu strip, weights P, Q
    def cur(x):
        Dm = (cm(x)-x)/2+7.; a, b = np.exp(Dm), np.exp(Dm+x); d = (dcm(x)-1)/2; return -(om(1, a, b, 'strip')*d-om(2, b, a, 'strip')*(d+1))
    odd.append(quad(cur, logp(e, 14., 16)))
slope = (odd[2]-odd[0])/np.log(1e-2); assert abs(slope+2) < 1e-3 and abs((odd[1]-odd[0])/np.log(.1)-slope) < 1e-3
print('6  D(-1)/D3: canonical tadpole 0, separated one not. Yukawa disc: odd part (P-1/2)[%.4f log eps + ...]; the disc {mu, w-bar} has P and 1-P exchanged, so the sum has none' % slope)
print('all checks passed')
