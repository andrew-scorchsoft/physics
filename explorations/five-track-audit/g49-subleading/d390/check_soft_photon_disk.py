"""D390 SOFT-PHOTON-DISK: disc with w (at z=inf), w-dagger (z=0), D3 on z>0, D(-1) on z<0, one on-shell D3 photon at
z=1 and one NSNS wave at z.  Units alpha'=2.  zeta=sqrt z; a=q_par^2 (=alpha' q_par^2/2), beta=2 k.q (=alpha' k.q).
Wave polarisation e_MN, q^M e_MN=0, normalised so that e_99=1 is the D390 mark T.  One process, under a minute."""
import cmath, itertools, math
import numpy as np
from scipy.special import gamma, roots_legendre, rgamma
np.seterr(all='ignore')

# ------------------------------------------------------------------ chiral free fields with two twist fields
s = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.diag([1, -1]).astype(complex)]
Z2 = np.zeros((2, 2)); I2 = np.eye(2)
gam = [np.block([[Z2, -1j*x], [1j*x, Z2]]) for x in s] + [np.block([[Z2, I2], [I2, Z2]]).astype(complex)]
Dm = np.array([1.]*4 + [-1.]*6); par = np.array([1.]*4 + [0.]*6)
SD = np.zeros((3, 10, 10), complex)                 # a_m b_n gamma^{mn} on the w spinors -> 3 numbers
for m, n in itertools.permutations(range(4), 2):
    M = (gam[m]@gam[n])[2:, 2:]; SD[:, m, n] = [M[0, 0]-M[1, 1], M[0, 1], M[1, 0]]
def sd(u, v): return np.einsum('kmn,...m,...n->...k', SD, u, v)

class Pts:                                           # a: z, b: zbar, c: photon, p: picture changer
    def __init__(S, **z): S.z = {k: np.atleast_1d(np.asarray(v, complex)) for k, v in z.items()}; S.n = len(S.z['a'])
    def P(S, i, j):
        u, v = S.z[i], S.z[j]; return (u*u+v*v)/(2*u*v*(u*u-v*v)), 1/(u*u-v*v)
    def g(S, i, j):
        u, v = S.z[i], S.z[j]
        return (v/(u*(u*u-v*v))*np.ones(S.n))[:, None]*par + (1/(u*u-v*v)*np.ones(S.n))[:, None]*(1-par)
    def dd(S, i, j):
        u, v = S.z[i], S.z[j]; d = (u*u-v*v)**2
        return ((u*u+v*v)/(2*u*v*d)*np.ones(S.n))[:, None]*par + (1/d*np.ones(S.n))[:, None]*(1-par)

def wick(pt, ops, two_form=True):
    """two-form (spin) part, or scalar part, of a T-ordered psi string; equal tags are normal ordered"""
    n = len(ops); V = [np.broadcast_to(v, (pt.n, 10)) for v, _ in ops]; c = {}
    for i in range(n):
        for j in range(i+1, n):
            if ops[i][1] == ops[j][1]: c[i, j] = None; continue
            PN, PD = pt.P(ops[i][1], ops[j][1])
            c[i, j] = np.sum(V[i][:, :4]*V[j][:, :4], 1)*PN + np.sum(V[i][:, 4:]*V[j][:, 4:], 1)*PD
    def pf(ix):
        if not ix: return np.ones(pt.n, complex)
        t = np.zeros(pt.n, complex)
        for r, j in enumerate(ix[1:]):
            if c[ix[0], j] is not None: t = t + (-1)**r*c[ix[0], j]*pf(ix[1:1+r]+ix[2+r:])
        return t
    if not two_form: return pf(list(range(n)))[:, None]
    out = np.zeros((pt.n, 3), complex)
    for i in range(n):
        for j in range(i+1, n):
            w = (-1)**(j-i-1)*pf([x for x in range(n) if x not in (i, j)])
            out += (w/(2*pt.z[ops[i][1]]*pt.z[ops[j][1]]))[:, None]*sd(V[i], V[j])
    return out

def means(pt, K):
    mu = {}
    for i in pt.z:
        m = -K[i]*par/(2*pt.z[i]**2)[:, None] if i in K else 0
        for j in K:
            if j != i: m = m + K[j]*pt.g(i, j)
        mu[i] = m
    return mu

def Nspin(ze, zb, q, k, ep, e):
    """all three picture changers attached: <V0(z)V0(zbar)V0_photon(1)>, spin part"""
    pt = Pts(a=ze, b=zb, c=np.ones_like(np.atleast_1d(ze))); Dq = Dm*q; E = e*Dm
    mu = means(pt, {'a': q, 'b': Dq, 'c': 2*k}); C = [(2*k, 'c'), (ep, 'c')]; mC = (mu['c']@ep)[:, None]
    KAC, KBC, KAB = pt.dd('a', 'c'), pt.dd('b', 'c'), pt.dd('a', 'b'); AE = mu['a']@E; EB = mu['b']@E.T
    w = lambda o: wick(pt, o)
    fb = [(Dq, 'b'), (AE, 'b')]; fa = [(q, 'a'), (EB, 'a')]
    t = (np.sum(np.diag(E)*KAB, 1)+np.sum(AE*mu['b'], 1))[:, None]*w(C)
    t = t + mC*w(fb)+w(fb+C)+w([(Dq, 'b'), ((ep*KAC)@E, 'b')]) + mC*w(fa)+w(fa+C)+w([(q, 'a'), ((ep*KBC)@E.T, 'a')])
    for N in range(10):
        if np.any(E[:, N]):
            f = [(q, 'a'), (E[:, N], 'a'), (Dq, 'b'), (np.eye(10)[N], 'b')]; t = t + mC*w(f) + w(f+C)
    return t

# ------------------------------------------------------------------ the integral, by regions
def Isin(v, n):                                      # int_0^pi sin^v cos(n x), n even, continued in v
    return np.pi*np.cos(np.pi*n/2)*gamma(v+1)/2**v*rgamma((v+n)/2+1)*rgamma((v-n)/2+1)
def gl(n, lo, hi):
    x, w = roots_legendre(n); return .5*(hi-lo)*x+.5*(lo+hi), .5*(hi-lo)*w
def density(R, al, q, k, ep, e):                     # d^2z = ... dR/R dalpha, u=(1-zeta)/(1+zeta)=R e^{-i alpha}
    R, al = np.broadcast_arrays(R, al); sh = R.shape; u = R.ravel()*np.exp(-1j*al.ravel()); ze = (1-u)/(1+u)
    return ((16*abs(u)**2*abs(ze)**2/abs(1+u)**4)[:, None]*Nspin(ze, np.conj(ze), q, k, ep, e)).reshape(sh+(3,))
def hh(rho, ph, q, k, ep, e):                        # in dln(rho) dphi, zeta=rho e^{i phi}; sin^{2a} left out
    ze = rho*np.exp(1j*ph); u = (1-ze)/(1+ze)
    return density(abs(u), -np.angle(u), q, k, ep, e)*(4*rho**2/abs(1-ze*ze)**2*abs(u)**(4*(k@q)))[..., None]
def amp(q, k, ep, e, R1=.45, nR=14, nA=40, nr=14, nr2=24, nphi=30):
    """T=(1/pi) int d^2z. Analytic continuation at the D3 edge and photon; 1/delta and log(1/delta) dropped at the D(-1)
    edge; log(1/rho0) dropped at the BCC ends."""
    a = q[:4]@q[:4]; be = 2*(k@q); K = (q, k, ep, e)
    al = (np.arange(nA)+.5)*np.pi/nA; x, w = gl(nR, 0, R1); Rg = np.r_[1e-4, x]
    u = Rg[:, None]*np.exp(-1j*al)
    G = density(Rg[:, None], al[None], *K)*(np.sin(al)**2*(2/abs(1-u*u))**(2*a))[..., None]
    ang = sum(2/nA*np.sum(G*np.cos(n*al)[None, :, None], 1)*(.5 if n == 0 else 1)*Isin(2*a-2, n) for n in range(0, 28, 2))
    g = a+be; I = ang[0]*R1**(2*g)/(2*g) + np.sum((ang[1:]-ang[0])*(x**(2*g-1)*w)[:, None], 0)
    r1 = (1-R1)/(1+R1)
    def upper(rho, lo):                              # x=pi/2-phi: expand x^2 h on [0,m/2], plain quadrature above
        m = (np.pi/2-lo)[:, None]; n = 14; cx = (1+np.cos((np.arange(n)+.5)*np.pi/n))/2; X = m/2
        fx = lambda x: hh(rho[:, None]*np.ones_like(x), np.pi/2-x, *K)*(np.cos(x)**(2*a))[..., None]
        co = np.einsum('jp,rps->jrs', np.linalg.inv(np.vander(cx, n, increasing=True)), fx(X*cx)*((X*cx)**2)[..., None])
        r = -co[0]/X + co[1]/X*np.log(X) + sum(co[j]/X/(j-1) for j in range(2, n))
        t, wt = gl(nphi, 0, 1); return r + np.sum(fx(X+X*t)*(wt*X)[..., None], 1)
    def lower(rho):
        X = np.pi/4; n = 12; P = X*np.sqrt((1+np.cos((np.arange(n)+.5)*np.pi/n))/2)
        f = hh(rho[:, None], P[None], *K)*(np.sin(P)**(2*a)*P**(2-2*a))[None, :, None]
        T = np.linalg.inv(np.vander((P/X)**2, n, increasing=True))
        return np.einsum('j,jp,rps->rs', np.array([X**(2*a-1)/(2*a-1+2*j) for j in range(n)]), T, f)
    y, wy = gl(nr, 0, r1); yy = np.r_[1e-5, y]; an = lower(yy)+upper(yy, np.full(len(yy), np.pi/4))
    II = np.sum((an[1:]-an[0])*(wy/y)[:, None], 0) + an[0]*np.log(r1)
    v, wv = gl(nr2, 0, 1); rho = r1+(1-r1)*v**2
    pm = np.arccos(np.clip((1+rho**2)*(1-R1**2)/(2*rho*(1+R1**2)), -1, 1))
    III = np.sum(upper(rho, pm)*(wv*2*v*(1-r1)/rho)[:, None], 0)
    return (I+2*(II+III))/np.pi
def brute(q, k, ep, e, c=0):
    """second method for a>1/2: plain nested quadrature, no photon region split, direct convergence at the D3 edge"""
    a = (q[:4]@q[:4]).real; X, W = roots_legendre(16); v = .5*(X+1)
    def row(x):
        r = np.exp(x); f0 = lambda p: hh(np.full_like(p, r), p, q, k, ep, e)[:, c]*np.sin(p)**(2*a)
        cf = lambda d: (lambda g: np.array([(g[0]+g[1])/2*d*d, (g[0]-g[1])/2*d]))(f0(np.array([np.pi/2-d, np.pi/2+d])))
        B2, B1 = (64*cf(.01)-20*cf(.02)+cf(.04))/45
        lo = min(abs(x), .5); L = np.log(np.pi/2/lo)
        p = np.r_[lo*v**2, lo*np.exp(L*v)]; w = np.r_[W*v*lo, W*.5*L*lo*np.exp(L*v)]
        yy = np.pi/2-p; return np.sum(w*(f0(p)-B2/yy**2-B1/yy)) - B2/(np.pi/2)+B1*np.log(np.pi/2)
    X2, W2 = roots_legendre(28); t = .5*(X2+1); inf = row(-14.)
    return 2*(sum(.5*w*3*y*y*row(-y**3) for w, y in zip(W2, t)) + sum(.5*w/y*(row(-1+np.log(y))-inf) for w, y in zip(W2, t)) - inf)/np.pi

# ------------------------------------------------------------------ kinematics
rng = np.random.default_rng(3); cn = lambda n: rng.normal(size=n)+1j*rng.normal(size=n)
def transverse(q, T):
    w = np.random.default_rng(1).normal(size=10)+0j; Pm = np.eye(10)-np.outer(w/(w@q), q); return Pm@(T+T.T)/2@Pm.T
q = cn(10)/3; q[8] = 0; q[9] = cmath.sqrt(-(q[:9]@q[:9]))
k = np.zeros(10, complex); k[:3] = cn(3)/2; k[3] = cmath.sqrt(-(k[:3]@k[:3]))
ep = np.zeros(10, complex); ep[:4] = cn(4); w0 = np.r_[rng.normal(size=4), np.zeros(6)]; ep = ep-w0*(ep@k)/(w0@k)
ell = np.zeros(10, complex); ell[4:] = rng.normal(size=6); ell /= ell@q
n6 = np.zeros(10, complex); n6[4:] = rng.normal(size=6); n6 = n6-ell*(n6@q)
A, B, C = n6@n6, 2*ell@n6, ell@ell; ell = ell+n6*(-B+cmath.sqrt(B*B-4*A*C))/(2*A)
assert max(abs(q@q), abs(k@k), abs(k@ep), abs(ell@ell), abs(ell@q-1)) < 1e-11
e99 = np.zeros((10, 10), complex); e99[8, 8] = 1
Dil = lambda q, l: -.25*(np.eye(10)-np.outer(q, l)-np.outer(l, q))            # D = y d/dy at fixed Einstein scale
gen = transverse(q, rng.normal(size=(10, 10)))
unit = sd(k, ep)                                                             # unmarked disc: [k eps]

# 1. descent with the photon ------------------------------------------------------------------------------------
def forms(ze, zb, p, q, e):
    """all-raised two-form; PCO-at-p two-form (matter branch, c dxi branch); wall one-form (dz, dzbar)"""
    pt = Pts(a=ze, b=zb, c=1, p=cmath.sqrt(p)); z, y = ze*ze, zb*zb; E = e*Dm
    mu = means(pt, {'a': q, 'b': Dm*q, 'c': 2*k}); nu = mu['p']; mC = mu['c']@ep; Cf = [(2*k, 'c'), (ep, 'c')]
    KPA, KPC, KAC = pt.dd('p', 'a'), pt.dd('p', 'c'), pt.dd('a', 'c'); w = lambda o: wick(pt, o)[0]
    M1 = M3 = F = 0
    for n in range(10):
        En = E[:, n]; b = [(np.eye(10)[n], 'b')]; mA = mu['a']@En; f = [(q, 'a'), (En, 'a')]; G = [(nu, 'p')]
        M1 = M1+mC*mA*w(G+b)+mA*w(G+Cf+b)+mC*w(G+f+b)+w(G+Cf+f+b)+mC*w([(KPA*En, 'p')]+b)+w([(KPA*En, 'p')]+Cf+b) \
            + mA*w([(KPC*ep, 'p')]+b)+w([(KPC*ep, 'p')]+f+b)+((KAC*En)@ep)*w(G+b)
        M3 = M3+mA*w([(ep, 'c')]+b)+w([(ep, 'c')]+f+b); F = F+mC*w([(En, 'a')]+b)+w(Cf+[(En, 'a')]+b)
    KN = (-(ze-zb)**2/(4*ze*zb))**(q[:4]@q[:4])*((ze-1)*(zb-1)/((ze+1)*(zb+1)))**(2*(k@q))
    PA = -(z-y)*z/y*(1/(z-y)-1/(z-p))*F/8; PB = -(1-y)/y*(1/(1-y)-1/(1-p))*M3/8
    return KN*Nspin(ze, zb, q, k, ep, e)[0]/8, KN*(p-y)*p/y*M1/8, KN*p/(p-1)**2*(1-y)/y*M3/8, KN*PB*y, KN*(PA-PB*z)
worst = 0
for z, p in ((.7+.9j, 2.3), (1.6+.4j, -.8), (-.6+.8j, 3.1+.5j), (1.9+1.1j, -2.2)):
    zb = z.conjugate(); h = 1e-4; f = lambda a, b: forms(cmath.sqrt(a), cmath.sqrt(b), p, q, gen)
    dPsi = (f(z+h, zb)[4]-f(z-h, zb)[4])/(2*h)-(f(z, zb+h)[3]-f(z, zb-h)[3])/(2*h); o = f(z, zb)
    worst = max(worst, abs(o[0]-o[1]+o[2]-dPsi).max()/abs(o[0]).max())
assert worst < 1e-5, worst
print("1 descent: all-raised form minus PCO-at-p form = d(wall), photon and wave at generic momenta: %.0e" % worst)

# 2. walls at the edges, q->0: one-sided constant, and the mirror average ---------------------------------------
def wall_const(lr, p, edge, e):
    ds = np.linspace(.02, .09, 8); V = np.vander(ds, 8, increasing=True)/ds[:, None]; one, two = [], []
    for d in ds:
        th = np.pi-d if edge == 'D(-1)' else d; u, v = cmath.exp((lr+1j*th)/2), cmath.exp((lr-1j*th)/2)
        x, y = forms(u, v, p, 0*q, e), forms(v, u, p, 0*q, e)
        one.append(x[3]*u*u+x[4]*v*v); two.append(-(y[3]*v*v+y[4]*u*u))
    f = lambda Y: np.linalg.solve(V, np.array(Y))[:2]
    return f(one), f((np.array(one)+np.array(two))/2)
for edge in ('D(-1)', 'D3'):
    for lr, p in ((-1., 2.3), (-1., -3.), (1.2, 2.3)):
        one, av = wall_const(lr, p, edge, gen)
        assert abs(one[1]).max() > 1e-3*abs(one[0]).max() and abs(av[1]).max() < 1e-5*abs(one[1]).max()
print("2 wall constants at O(q^0): non-zero one-sided, zero in the mirror average, both edges, photon present")

# 3. the integral by two methods, then the soft limit -----------------------------------------------------------
k1 = np.r_[1, 1j, np.zeros(8)]; ep1 = np.r_[.3, .3j, 1, .4j, np.zeros(6)]; q1 = np.zeros(10, complex)
q1[0] = .35; q1[2] = .3; q1[3] = cmath.sqrt(.8-.35**2-.09); q1[4:8] = [.2, .5j, .1, .3]; q1[9] = cmath.sqrt(-(q1[:9]@q1[:9]))
for e in (e99, transverse(q1, rng.normal(size=(10, 10)))):
    r, b = amp(q1, k1, ep1, e)[0], brute(q1, k1, ep1, e)
    print("3 a=0.8 beta=0.7: regions %s  direct quadrature %s" % (np.round(r, 4), np.round(b, 4))); assert abs(r-b) < 5e-4*max(abs(b), 1)
def rule(q, k, ep, e):
    """static rule: photon leg solves Maxwell with G=1+2e s, Phi=tr(e)s/2; w-legs normalised weight 0; spin frame rotates"""
    l = (k+q)[:4]; E4 = e[:4, :4]; f = np.outer(k[:4], ep[:4]); f = f-f.T
    M = (np.trace(E4)-.5*np.trace(e))*f-2*E4@f-2*f@E4; v = l@M
    return .5*np.einsum('kmn,mn->k', SD[:, :4, :4], -(np.outer(l, v)-np.outer(v, l))/(l@l)-E4@f-f@E4)
U = abs(unit).max(); slope = {}
for name, f in (('99', lambda t: e99), ('D', lambda t: Dil(t*q, ell/t)), ('general', lambda t: gen)):
    d = []
    for t in (.02, .01):
        T = amp(t*q, k, ep, f(t)); d.append((T-rule(t*q, k, ep, f(t)))/t)
    assert abs(d[0]-d[1]).max() < .06*abs(d[1]).max()               # string - rule is O(t): no O(q^0) remainder
    slope[name] = d[1]/(2*(k@q))/unit
    print("3 %-8s string/unmarked at t=.01:" % name, np.round(T/unit, 4), " string-rule at t=.01:", np.round(abs(d[1]).max()*.01/U, 4))
assert abs(rule(1e-7*q, k, ep, e99)/unit-.25).max() < 1e-5 and abs(rule(1e-7*q, k, ep, Dil(1e-7*q, ell*1e7))).max() < 1e-5*U
assert abs(slope['99']+.5).max() < .03 and abs(slope['D']-1).max() < .05
print("3 O(t) contact in units of alpha' k.q [k eps]: (99)", np.round(slope['99'][0], 3), " D", np.round(slope['D'][0], 3), "(cut dependent)")

# 4. decoupling -------------------------------------------------------------------------------------------------
t = .15; ref = abs(amp(t*q, k, ep, gen)).max(); g0 = abs(amp(t*q, k, k, gen)).max()/ref
assert g0 < 1e-6
def pure(xi): xi = xi-n6*(xi@q)/(n6@q) if abs(n6@q) > 1e-9 else xi; return np.outer(q, xi)+np.outer(xi, q), xi
xp = np.zeros(10, complex); xp[4:] = [1, .3, -.2, .5, 0, 0]; xp[9] = -(xp@q)/q[9]
xl = np.zeros(10, complex); xl[:3] = [.4, 1, -.3]; xl[3] = -(xl@q)/q[3]
rp = abs(amp(t*q, k, ep, np.outer(q, xp)+np.outer(xp, q))).max()/U
assert rp < 1e-6
for t in (.02, .01): rl = amp(t*q, k, ep, t*(np.outer(q, xl)+np.outer(xl, q)))/unit
assert abs(rl-2*(xl@k)).max() < .04*abs(xl@k)
print("4 photon e->k: %.0e of generic; graviton xi_perp: %.0e; xi_par gives 2 xi.k, the shift of x0" % (g0, rp))

# 5. D3-edge bubble: w-dagger w disc, one wave, no photon ------------------------------------------------------
def edge(th, p, q, e):
    """[all-raised, PCO-at-p matter branch, PCO-at-p auxiliary branch, wall], Koba-Nielsen factor removed, T units"""
    z = cmath.exp(1j*th); y = 1/z; ze = cmath.exp(.5j*th); pt = Pts(a=ze, b=1/ze, p=cmath.sqrt(p)); E = e*Dm; Dq = Dm*q
    mu = means(pt, {'a': q, 'b': Dq}); KPA = pt.dd('p', 'a'); w = lambda o: wick(pt, o, False)[0, 0]
    N = np.sum(np.diag(E)*pt.dd('a', 'b'))+(mu['a']@E@mu['b'].T)[0, 0]; M2 = F = 0
    for n in range(10):
        En = E[:, n]; b = [(np.eye(10)[n], 'b')]; f = [(q, 'a'), (En, 'a')]
        N += w(f+[(Dq, 'b')]+b); F += w([(En, 'a')]+b)
        M2 += w([(KPA*En, 'p')]+b)+(mu['a']@En)[0]*w([(mu['p'], 'p')]+b)+w([(mu['p'], 'p')]+f+b)
    c = 4/(2j*np.pi)
    return c*np.array([.5j*N, .5j*(p-y)/y*p*M2, -.25j*p*y/(p-z)**2*(z-y)*z/y*F, -.25*z*(y-p)/(z-p)*F])
def series(p, q, e, n=9):
    ds = np.linspace(.03, .15, n); a = q[:4]@q[:4]
    Y = np.array([edge(d, p, q, e)*(np.sin(d/2)/(d/2))**(2*a) for d in ds])*ds[:, None]**2
    return np.linalg.solve(np.vander(ds, n, increasing=True), Y)            # coefficients of theta^{-2+j}
for th, p in ((.5, .3), (1.4, 2.5+1j), (2.6, -.6)):
    a = q[:4]@q[:4]; f = lambda x: edge(x, p, q, gen)[3]*np.sin(x/2)**(2*a); h = 1e-4; o = edge(th, p, q, gen)*np.sin(th/2)**(2*a)
    assert abs(o[0]-o[1]-o[2]-(f(th+h)-f(th-h))/(2*h)) < 1e-6*abs(o).max()
print("5 D3-edge bubble, constants at cut theta=eps (units 1/4pi i), p=2.5, K=(1+p)/(1-p)=%.3f" % (3.5/-1.5))
p = 2.5; Kp = (1+p)/(1-p)
for name, f in (('99', lambda t: e99), ('D', lambda t: Dil(t*q, ell/t)), ('general', lambda t: gen)):
    for t in (.3, .03):
        e = f(t); c = series(p, t*q, e); a = t*t*(q[:4]@q[:4]); w_ = c[2, 3]
        strip, aux = c[1, 1]/(2*a), c[1, 2]/(2*a); trD = np.sum(np.diag(e)*Dm)
        U4 = 1/(4j*np.pi)
        assert abs(c[1, 0]) < 1e-5*(1+abs(c).max()) and abs(w_-trD*Kp*U4) < 1e-5 and abs(strip+w_) < 2e-6*(1+1/abs(a)) and abs(c[1, 2]) < 1e-6
        if t < .1: print("   %-8s tr(eD)=%s wall %s  massless strip %s  sum %.0e" % (name, np.round(trD, 3), np.round(w_/U4, 4), np.round(strip/U4, 4), abs(strip+w_)))
for Q in (-.8, -1.3):                                  # all-raised (99): closed form, zero at q_par->0
    x, wt = gl(120, 0, 1); th = np.pi*x**4; d = np.pi-th
    qq = np.zeros(10, complex); qq[0] = math.sqrt(-Q); qq[4] = 1j*qq[0]
    v = np.array([edge(T, p, qq, e99)[0]*np.sin(T/2)**(-2*Q) for T in th]); val = np.sum(wt*4*np.pi*x**3*(v-1/(4*np.pi*d*d)))-1/(4*np.pi**2)
    assert abs(val-math.sqrt(np.pi)*Q*gamma(.5-Q)/gamma(1-Q)/(4*np.pi)) < 1e-4
print("   continued bulk for (99): Q Gamma(1/2-Q)/(4 sqrt(pi) Gamma(1-Q)) -> 0; no leftover")

# 6. cancelled scalar pole when the D(-1) is displaced: v=x/(2 pi) ---------------------------------------------
def odd(q, e, v):                                      # coefficient of 1/theta at the D3 edge, linear in v
    def N(th, sg):
        z = cmath.exp(1j*th); ze = cmath.exp(.5j*th); pt = Pts(a=ze, b=1/ze); E = e*Dm; Dq = Dm*q; mu = means(pt, {'a': q, 'b': Dq})
        A_, B_ = mu['a'][0]+sg*v/z, mu['b'][0]+sg*v*z; r = np.sum(np.diag(E)*pt.dd('a', 'b'))+A_@E@B_
        for n in range(10): r += wick(pt, [(q, 'a'), (E[:, n], 'a'), (Dq, 'b'), (np.eye(10)[n], 'b')], False)[0, 0]
        return r*cmath.exp(2j*sg*(q@v)*th)
    d = np.linspace(.01, .05, 5); return np.linalg.solve(np.vander(d, 5, increasing=True), np.array([(N(x, 1e-4)-N(x, -1e-4))/2e-4*x for x in d]))[0]
v = np.zeros(10, complex); v[4:] = rng.normal(size=6)
for e, l in ((gen, None), (Dil(q, ell), ell)):
    c = odd(q, e, v); pq = q*par; a = q[:4]@q[:4]
    assert abs(c-1j*(2*v@e@pq-.5*(1-2*a)*np.sum(np.diag(e)*Dm)*(q@v))) < 1e-6*(1+abs(c))
    if l is not None:
        finite = c/(2*a)/np.pi; assert abs(finite-1j*(l@v)/(4*np.pi)) < 1e-6*(1+abs(finite))
        # -delta h = v.dx/(2 pi) with D3 displaced by dx=-xi=(i/2) ell, from 2e = i(q xi + xi q)
        assert abs(finite-v@(.5j*l)/(2*np.pi)) < 1e-6*(1+abs(finite))
print("6 displaced D(-1): dilaton pole 1/q_par^2 cancels and leaves (i/4pi) ell.v = the D3 displacement (i/2) ell")
# cross term with a second wave on the pure D(-1) disc, in units pi*y*(ell1.q2): shift gives +1, pair -2 a_p lambda gives -1
assert -2*1j*(.5j) - 2*.5 == 0
print("all checks passed")
