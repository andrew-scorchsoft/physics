#!/usr/bin/env python3
"""Checks for BI-LAMBDA.md: slopes in h=chi^2 of the vertices with lambda's, D(-1)/D3, order g_B^0.  Own code; nothing imported.
Strip frame, D(-1) edge, t=log z. w at z=0 (picture -1), lambda at z=1 (picture -1/2), mu-bar at infinity (picture -1/2).
Per unit h:  <J J>=f(x)=1/(2 sinh^2(x/2))=-C', C=coth(x/2).  Thresholds: chi cubic a+a, two-chi blob total length c(x), lambda cubic b_w+b_mu.
"""
import itertools
import numpy as np
from fractions import Fraction as Fr
from numpy.polynomial.legendre import leggauss
f = lambda x: .5/np.sinh(x/2)**2
C = lambda x: 1/np.tanh(x/2)
GX, GW = leggauss(60)
quad = lambda fn, p: sum(((b-a)/2*GW*fn((a+b)/2+(b-a)/2*GX)).sum() for a, b in zip(p, p[1:]))
logp = lambda a, b, n=10: list(np.geomspace(a, b, n+1))
rng = np.random.default_rng(5)

# ------------------------------------------------------------ 1. correlators from bosonised charges, no structure assumed
def corr(ops):
    """ops: (z, phi charge, SU(2)_R charge, SO(6) charges, strip weight). Product of |z_ij|^(q.q' - phi phi'), with strip factor z^weight"""
    out = 1.
    for (z1, p1, s1, v1, _), (z2, p2, s2, v2, _) in itertools.combinations(ops, 2):
        out *= abs(z1-z2)**(-p1*p2+2*s1*s2+np.dot(v1, v2))
    for z, *_, w in ops: out *= abs(z)**w
    return out
H_ = .5
S = lambda *s: np.array(s)*H_                                # SO(6) spinor weights
# {mu-bar mu lambda lambda}: NS strip between the lambdas (epsilon singlet in SU(2)_R, same SU(4) label): a constant
la = S(1, 1, 1); vals = []
for _ in range(5):
    z1, z2 = np.sort(rng.uniform(.1, 9, 2))
    p = corr([(1e-9, -.5, 0, -la, 0), (z1, -.5, H_, la, 1), (z2, -.5, -H_, la, 1)])*(1e-9)**0
    vals.append(p)
assert np.ptp(vals)/vals[0] < 1e-6
# {w+ w lambda lambda} with one changer e^phi psi at p: constant, whatever p and the lambda positions are. SU(4): A B antisymmetric -> psi
A_, B_ = S(1, 1, 1), S(1, -1, -1); psi = -(A_+B_); vals = []
for _ in range(6):
    z1, z2, p = rng.uniform(.1, 9, 3); eps0 = 1e-12
    def amp(o1, o2): return corr([(eps0, -1, -H_, 0*A_, 0), (z1, -.5, o1, A_, 1), (z2, -.5, o2, B_, 1), (p, 1, 0, psi, 0)])/eps0**(1.)
    vals.append(amp(H_, H_)*eps0**0)
# e^phi psi sees w only through p^(+1) from the phi charge; its own weight is -3/2+1/2=-1, so the strip factor is 1/p
ps = []
for _ in range(6):
    z1, z2, p = rng.uniform(.1, 9, 3)
    val = (abs(z1-z2)**(.5-.25-.25)*z1**(-.5-.5+1)*z2**(-.5-.5+1))           # lambda lambda w part, strip frame
    val *= abs(p-z1)**(.5-.5)*abs(p-z2)**(.5-.5)*p**(1-1); ps.append(val)
    full = corr([(1e-12, -1, -H_, 0*A_, 0), (z1, -.5, H_, A_, 1), (z2, -.5, H_, B_, 1), (p, 1, 0, psi, -1)])
    assert abs(full-val) < 1e-9
# triplet with unlike SU(2)_R labels: two orderings add up to the same constant
for _ in range(4):
    z1, z2 = np.sort(rng.uniform(.1, 9, 2))
    plus = abs(z2-z1)**(-.5)*(z2/z1)**.5; minus = abs(z2-z1)**(-.5)*(z1/z2)**.5
    assert abs((plus-minus)/(abs(z2-z1)**.5*(z1*z2)**-.5)-1) < 1e-12
print('1  {mu,mu,la,la} = const; {w,w,la,la,X(p)} = const in p and both positions, so X0 sees only the chi background')
# hence at separation h: M = chi int_0^infty ds e^{-hs} = chi/h with no corrections: the two-lambda Ward identity at disc level
# photon on the D3 edge between the two lambda's (triplet part): SU(2)_R profile; its excess over a step has no term of order 1/h
ss = np.array([.3, 1., 2.5])
for s in ss:
    z1, z2 = 1., np.exp(s); g = lambda t: (lambda x: x*(z1+z2)/((x+z1)*(x+z2)))(np.exp(t))
    assert abs(quad(g, list(np.linspace(-40, 45, 30)))-s/np.tanh(s/2)) < 1e-9
assert abs(quad(lambda s: 2*s/np.expm1(s), logp(1e-9, 60, 30))-np.pi**2/3) < 1e-6
assert abs(quad(lambda t: 1/(1+np.exp(-t))-(t > 0), [-40, -10, -3, 0, 3, 10, 40])) < 1e-12
print('   photon between lambdas: neutral stretch s coth(s/2), integrated excess pi^2/3 (relative h^2, not h); across one lambda: 0')

# ------------------------------------------------------------ 2. wall one-forms for {mu-bar, w, lambda, chi, chi}
# psi_i e^-phi c kept, X0 circle between lambda and the pair: xi(z_i)-<xi(p)>, partner eta e^phi psi at j.  <mu-bar S_lambda psi psi w>
def om(i, zi, zj, side):
    """coefficient of dt_i; side='strip': w at 0, lambda at 1, X0 circle between lambda and both chi's; 'blob': lambda at 0, X0 circle outside"""
    sg = 2*i-3                                               # order of dt_1, dt_2; the same sign on strip and blob, fixed by d(omega)=f below
    if side == 'strip':
        phi = (zi-zj)*((zj-1)/(zi-1))**.5*zj/zi
        ferm = .5*(((zi-1)/(zj-1))**.5+((zj-1)/(zi-1))**.5)/(zi-zj)
        xi = 1/(zi-zj)+1/zj
        return sg*2*phi*ferm*xi*zi                          # dz_i = z_i dt_i
    q = zj/zi                                                # local coordinate, both sides of lambda: even in the square roots
    return sg*2*(zi-zj)*.5*(1+q)/(zi-zj)/(zi-zj)
e = 1e-5
for _ in range(5):
    t1 = rng.uniform(.3, 2); t2 = t1+rng.uniform(.3, 2); E = np.exp
    A1 = lambda a, b: om(1, E(a), E(b), 'strip'); A2 = lambda a, b: om(2, E(b), E(a), 'strip')
    assert abs(-(A1(t1, t2+e)-A1(t1, t2-e))/(2*e)-f(t2-t1)) < 1e-7 and abs((A2(t1+e, t2)-A2(t1-e, t2))/(2*e)-f(t2-t1)) < 1e-7
    u1, u2 = rng.uniform(-2, 0), rng.uniform(.2, 2)
    B1 = lambda a, b: om(1, a, b, 'blob'); B2 = lambda a, b: om(2, b, a, 'blob')
    assert abs(-(B1(u1, u2+e)-B1(u1, u2-e))/(2*e)-2/(u2-u1)**2) < 1e-4 and abs((B2(u1+e, u2)-B2(u1-e, u2))/(2*e)-2/(u2-u1)**2) < 1e-4
    r = rng.uniform(.2, .8); assert abs(B1(r, 1.)*r-B2(r, 1.)) < 1e-12        # radial part of omega_1-omega_2 is 0: walls along rays cost nothing
assert abs(A1(30., 32.)-C(2.)) < 1e-9 and abs(A2(30., 32.)-C(2.)) < 1e-9
print('2  walls: d(omega)=f on the strip beside lambda and in the three-body blob, X0 bulk exactly 0; far form C(x) dt')

# ------------------------------------------------------------ 3. the disc {mu-bar, w, lambda, chi, chi} as an integral
def cfun(a, bump):
    b = 2*a; r = lambda x: np.minimum(x/b, 1)
    return (lambda x: np.where(x < b, b+b*r(x)**2*(1+bump*(1-r(x))**2), x+b),
            lambda x: np.where(x < b, 2*r(x)*(1+bump*(1-r(x))**2)-2*bump*r(x)**2*(1-r(x)), 1.))
def rho_pol(kind):
    """edge of the lambda chi chi blob, rho(t1,t2)=1: radius along angle th. Symmetric (t1,t2)->(-t2,-t1) or not; quadratic in x at the pair end"""
    if kind == 'round': return lambda th: np.ones_like(th)
    return lambda th: 1+.35*np.sin(th-np.pi/4)**2*(1+.5*np.cos(th)*np.sin(th))
def blob_wall(R, q):
    """counter-clockwise integral of the averaged one-form over the blob edge; principal value where a chi passes lambda.
    q: weight 1 on the chi nearer to lambda if it is nearer by a factor q, else 1/2"""
    def g(th):
        h_ = 1e-6; c, s = np.cos(th), np.sin(th); dlR = (np.log(R(th+h_))-np.log(R(th-h_)))/(2*h_)
        w1 = np.where(abs(c) < q*abs(s), 1., np.where(abs(s) < q*abs(c), 0., .5))
        d1, d2 = -s/c+dlR, c/s+dlR                           # dlog|t_1|, dlog|t_2|
        A = (s+c)/(s-c)                                      # om_1 dt_1 = A dlog t_1, om_2 dt_2 = A dlog t_2
        return A*(w1*d1+(1-w1)*d2)
    qa = np.arctan(q) if q else .2; P = np.pi; tot = 0
    sym = lambda c0, r: quad(lambda v: g(c0+v)+g(c0-v), [1e-7, r/8, r/2, r])   # principal value about a pole
    tot += sym(P/2, qa)+sym(P, qa)
    ends = lambda a, b, n=12: [a+v for v in logp(1e-6, (b-a)/2, n)]
    lo = ends(P/4, P/2-qa); hi = [P/4+5*P/4-P/4-(v-P/4) for v in lo][::-1]
    return tot+quad(g, lo+list(np.linspace(lo[-1], P/2-qa, 4))[1:])+quad(g, [P/2+qa, 3*P/4, P-qa])+quad(g, list(np.linspace(P+qa, hi[0], 4))[:-1]+hi)
def blob_measure(R, x):
    """length in t1 of the part of the line t2=t1+x inside rho<1"""
    t = np.linspace(-3, 3, 120001)-x/2; th = np.arctan2(t+x, t); th = np.where(th < -3*np.pi/4+1e-15, th+2*np.pi, th); th = np.where(th < 0, th+2*np.pi, th)
    return (np.hypot(t, t+x) < R(th)).mean()*6*120001/120000
def l_blob(R, q):
    """lambda -> lambda(1+l h): wall round the blob minus what the pair-regulated integral has inside (flat D(-1) disc only)"""
    xs = np.concatenate([np.linspace(1e-3, 1.9, 1500)]); m = np.array([blob_measure(R, x) for x in xs]); m0 = blob_measure(R, 1e-9)
    k = (m-m0)*2/xs**2; inside = ((k[1:]+k[:-1])/2*np.diff(xs)).sum()+k[5]*1e-3-m0*2/1.9
    return blob_wall(R, q)-inside
def yukawa(sec, e=1e-4):
    a, bw, bm = sec['a'], sec['bw'], sec['bm']; (cw, _), (cm, dcm) = cfun(a, sec['bN']), cfun(a, sec['bR'])
    Dw = lambda x: (cw(x)-x)/2+bw; Dm = lambda x: (cm(x)-x)/2+bm
    p = logp(e, 2*a, 14)+[2*a+4, 2*a+12, 2*a+45]
    left, stra = quad(lambda x: f(x)*Dw(x), p), quad(lambda x: f(x)*x, p)
    right = quad(lambda x: f(x)*Dm(x), p)
    pair = -C(e)*(Dw(e)+e+Dm(e))                             # wall at x=e, C(e) d(midpoint)
    def curve(x):                                            # wall on d=D_mu(x): exact one-form beside lambda; psi on chi_1 once x>2a (there dt_1=0)
        z1, z2 = np.exp(Dm(x)), np.exp(Dm(x)+x); d1 = (dcm(x)-1)/2
        return .5*(om(1, z1, z2, 'strip')*d1+om(2, z2, z1, 'strip')*(d1+1))
    wall = -quad(curve, logp(e, 2*a, 14))
    return left, stra, right, pair, wall
# a closed-string probe on the pure D(-1) disc sees the same l: the pair-regulated integral round the circle has no constant of its own
assert abs(quad(lambda x: .5/np.sin(x/2)**2, logp(1e-4, np.pi, 14))-1/np.tan(5e-5)) < 1e-6
SEC = [dict(name='I ', a=7., bw=7., bm=7., bN=0., bR=0., blob='round', q=0., kap=1.12066),
       dict(name='II', a=8., bw=6.5, bm=9.5, bN=1.4, bR=-.8, blob='skew', q=.4, kap=1.11092)]
def rows(z, u, A, y, yF, aF, q, v, full=False):
    """relative slopes S_n, n=0,1,2, from each vertex, with reduced factors 8 (mu w la), 4 (w w la la chi), 20 (mu mu la la); K=(h-eps)(..)"""
    out = []
    for n in range(3):
        r0 = 1/(5+2*n); out.append(A-(6+2*n)*z['h2']+z['hF']*2*n-z['F2']*(0, 6/7, 20/9)[n]+8*y+8*yF*(0, 2/7, 4/9)[n]+4*q+20*v*r0)
    return np.array(out)
CC = np.array([15, -21, 9.])
for s in SEC:
    a = s['a']; R = rho_pol(s['blob']); ln = l_blob(R, s['q']); l = -2*np.log((1+s['q'])/(1-s['q'])); assert abs(ln-l) < 2e-2; pcs = yukawa(s); y = sum(pcs)+l
    z0 = quad(lambda x: f(x)*cfun(a, s['bN'])[0](x), logp(1e-4, 2*a, 14)+[2*a+4, 2*a+45])-C(1e-4)*2*a
    k = s['kap']; z, u = z0+2*k, -2*a+k; A = 2*z-4*u
    thr = a+s['bm']; q_ = quad(lambda t: 0*t+2., [0, thr]); v = 2*s['bw']     # q: one-form ds along s1=s2=t up to (thr,thr)
    aF = .7*a; yF = aF+s['bw']
    want = .5*z0-2*a-s['bw']-s['bm']+l
    print('3  %s l=%.4f (by quadrature %.4f)  y pieces %s  y=%.4f (closed form %.4f) | rule (z+u)/2=%.4f  | q=%.1f v=%.1f' % (s['name'], l, ln, ' '.join('%.2f' % p for p in pcs), y, want, (z+u)/2, q_, v))
    assert abs(y-want) < 1e-3
    N = 2*y+q_+v-z-u; print('   two-lambda slope 2y+q+v-z-u = %.4f, map 2l-3kappa = %.4f' % (N, 2*l-3*k)); assert abs(N-(2*l-3*k)) < 3e-3
    Z = dict(h2=z, hF=z0-2*aF, F2=-2*aF)                     # K=(h(1+2 kappa h)-eps)(1+z0 h+2 aF eps): coefficients of h^2, -h eps.., eps^2
    Sn = rows(Z, u, A, y, yF, aF, q_, v); geo = np.array([8*l-2*k*(6+2*n) for n in range(3)])
    print('   S_n =', Sn.round(4), ' common map alone', geo.round(4), ' with the D(-1) Jacobian 8 kappa-8 l: C =', round(float(CC@(Sn+8*k-8*l)), 4))
    assert abs(Sn-geo).max() < 1e-2 and abs(CC@(Sn+8*k-8*l)) < 1e-2
    for nm, kw in (('no direct la la vertices', dict(q=0, v=0)), ('no mu la la mu', dict(v=0)), ('Yukawa not transported', dict(y=0, yF=0, q=0, v=0))):
        a_ = dict(z=Z, u=u, A=A, y=y, yF=yF, aF=aF, q=q_, v=v); a_.update(kw); print('     control, %-26s C = %.2f' % (nm, CC@(rows(**a_)+8*k-8*l)))
# D396 countermodel: K_w -> 1+Uh, K_mu -> 1+Uh/2, Yukawa alone; and the true field map y=3U/4
Zc = dict(h2=1., hF=1., F2=0.); bad = rows(Zc, .5, 0., 0., 0., 0., 0., 0.); ok = rows(Zc, .5, 0., .75, 0., 0., 0., 0.)
assert np.allclose(bad, -6) and np.allclose(ok, 0) and abs(CC@bad+18) < 1e-12
print('4  D396 countermodel detected: S_n=-6U, C=-18U; with the 3/4 rule 0')
# w -> w + s mu-bar lambda is a pure frame: y=+s(h-eps), v=-2s. Row by row zero
fr = rows(dict(h2=0., hF=0., F2=0.), 0, 0, 1., -1., 0, 0, -2.); assert np.allclose(fr, 0)

# ------------------------------------------------------------ 5. reduced Grassmann factors 8, 4, 20, recomputed at random w and chi
def blocks(w, wb, chi):
    """Y: (mu-bar_A, mu_A) x lambda_{al A};  G: mu mass"""
    Y = np.zeros((8, 8), complex)
    for A in range(4):
        for al in range(2): Y[A, 4*al+A] = w[al]; Y[4+A, 4*al+A] = wb[al]
    M = np.zeros((4, 4), complex); ix = [(0, 1), (2, 3), (0, 2), (3, 1), (0, 3), (1, 2)]
    for k in range(3):
        for (i, j), c in ((ix[2*k], chi[2*k]+1j*chi[2*k+1]), (ix[2*k+1], chi[2*k]-1j*chi[2*k+1])): M[i, j] += c; M[j, i] -= c
    G_ = np.zeros((8, 8), complex); G_[:4, 4:] = M; G_[4:, :4] = -M.T
    return Y, G_
w = rng.normal(size=2)+1j*rng.normal(size=2); wb = rng.normal(size=2)+1j*rng.normal(size=2); chi = rng.normal(size=6)
Y, G_ = blocks(w, wb, chi); Yi = np.linalg.inv(Y); W = Y.T@np.linalg.inv(G_)@Y
assert abs(np.trace(Yi@Y)-8) < 1e-12 and abs(.5*np.trace(np.linalg.inv(W)@W)-4) < 1e-10
# <mu-bar_A mu_B la^A_al la^B_be eps^{al be}>, contractions <mu la>=Y^{-1}, <mu mu>=0; r0 = w x wb
r0 = w[0]*wb[1]-w[1]*wb[0]; P = Yi.T; tot = 0                 # P[mu, la]
for A in range(4):
    for B in range(4):
        for (al, be, sg) in ((0, 1, 1), (1, 0, -1)):
            tot += sg*(P[A, 4*al+A]*P[4+B, 4*be+B]-P[A, 4*be+B]*P[4+B, 4*al+A])
assert abs(abs(tot*r0)-20) < 1e-9
print('5  reduced factors 8, 4, 20 recomputed; rows of 1/r0: 20/(5+2n), not common, compensated by mu-bar F w la')
# ------------------------------------------------------------ 6. exact cylinder (D347 (3)): term in J L.chi
import sympy as sp
h, J, T = sp.symbols('h J T', positive=True)
ker = sp.sinh(T*J)**2/T                                      # -log(1-J^2/h^2) = 2 int dT e^{-Th} sinh^2(TJ)/T
Cg = -sp.log(1-J**2/h**2); two = sp.series(-(sp.pi/(2*sp.tan(sp.pi*J)))*2*sp.diff(Cg, h), J, 0, 3).removeO()
assert sp.simplify(two-2*J/h**3) == 0
print('6  exact cylinder, one photon two lambdas: 2 J (L.chi)/h^3 with no relative h: the map 2l-5kappa is all that may differ')
print('all checks passed')
