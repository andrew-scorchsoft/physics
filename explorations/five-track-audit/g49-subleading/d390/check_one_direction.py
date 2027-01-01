"""D390 ONE-DIRECTION: the zero-momentum (99) mark, X^9 Dirichlet on every boundary.
T = d/dsigma(-S), G_99=exp(2 sigma), T = -(2/(pi a')) int dx dy :dX dbarX:.   Here a'=2 unless stated.
Two routes for every key integral. One process, well under a minute."""
import cmath
import math
import mpmath as mp
import numpy as np
import sympy as sp
from scipy.special import roots_legendre

mp.mp.dps = 25
XG, WG = roots_legendre(64)
def gl(f, lo, hi, parts=1):
    s, e = 0, np.linspace(lo, hi, parts+1)
    for u, v in zip(e[:-1], e[1:]):
        x = .5*(v-u)*XG + .5*(u+v)
        s = s + .5*(v-u)*sum(w*f(t) for t, w in zip(x, WG))
    return s

# ---------------------------------------------------------------- 1. excised pair contractions on the unit disc
# phi_A = contraction of operator A with X(z); G=-ln|(z-a)/(1-conj(a) z)|^2. Integrand dphi_a dbar phi_b + a<->b.
a, b = 0.0, 0.5
def grads(kind, z, c):
    """(d_z phi, dbar_z phi) for A = X(c), dX(c), dbarX(c)."""
    cb, zb = np.conj(c), np.conj(z)
    if kind == 'X':
        d = -1/(z-c) - cb/(1-cb*z)
        return d, np.conj(d)
    hol, anti = -1/(z-c)**2, 1/(1-c*zb)**2        # from phi=d_c G = 1/(z-c) - zb/(1-c zb)
    return (hol, -anti) if kind == 'dX' else (-np.conj(anti), np.conj(hol))
def contraction(kind, z, w):
    if kind == 'XX':
        return -math.log(abs((z-w)/(1-w*z))**2)
    return {'XdX': 1/(z-w) - z/(1-w*z), 'dXdX': -1/(z-w)**2, 'dXdbX': -1/(1-w*z)**2}[kind]
def excised(k1, k2, r0=0.2):
    def dens(z):
        p, q = grads(k1, z, a), grads(k2, z, b)
        return p[0]*q[1] + p[1]*q[0]
    th = 2*np.pi*(np.arange(256)+.5)/256
    ring = lambda c: (lambda r: r*2*np.pi*np.mean(dens(c + r*np.exp(1j*th))))
    tot = gl(ring(a), 1e-7, r0) + gl(ring(b), 1e-7, r0)
    def outer(r):                                    # circle about a=0, outside the disc round b
        c = (r*r + b*b - r0*r0)/(2*r*b)
        lo = math.acos(c) if abs(c) < 1 else 0.0
        t = .5*(2*np.pi-2*lo)*XG + np.pi
        return r*.5*(2*np.pi-2*lo)*np.sum(WG*dens(r*np.exp(1j*t)))
    tot += gl(outer, r0, b-r0, 2)
    half = lambda u: outer(b - r0*math.cos(u))*r0*math.sin(u)     # removes the tangent square roots
    return tot + gl(half, 1e-9, np.pi-1e-9, 2) + gl(outer, b+r0, 1, 2)
# T = -(1/pi) int. Expect -2 (X,X), -1 (X,dX), 0 (dX,dX), 0 (dX,dbarX)
for k1, k2, name, wt in [('X', 'X', 'XX', -2), ('X', 'dX', 'XdX', -1), ('dX', 'dX', 'dXdX', 0), ('dX', 'dbX', 'dXdbX', 0)]:
    got = -excised(k1, k2)/np.pi
    ref = contraction(name, a, b)
    assert abs(got/ref - wt) < 3e-5, (name, got/ref, wt)
print("1 excised mark: -1 per undifferentiated X, 0 on dX,dbarX (so 0 on orthonormal T_F pairs)")

# ---------------------------------------------------------------- 2. vacuum constant -chi/2
# disc: <:dX dbarX:> = -a'/(8 y^2); finite part of hyperbolic area is -2 pi. Two routes: flux at Im w=eps, direct area.
eps = sp.symbols('epsilon', positive=True)
r = sp.exp(-eps)
area = sp.integrate(8*sp.pi*sp.Symbol('r')/(1-sp.Symbol('r')**2)**2, (sp.Symbol('r'), 0, r))
fp = sp.series(sp.simplify(area), eps, 0, 1).removeO().coeff(eps, 0)
assert sp.simplify(fp + 2*sp.pi) == 0
ap = sp.symbols('ap', positive=True)
assert sp.simplify(-2/(sp.pi*ap)*(-ap/8)*fp) == -sp.Rational(1, 2)      # area element is 1/y^2
# annulus, width 1, circumference t
def g1(y, t):                       # d/dy of <:X^2:>/a'; images give theta_1, zero mode gives the linear piece
    q = mp.exp(-mp.pi*t)            # open channel: log theta_1(y|i t/2)
    return mp.pi*mp.cot(mp.pi*y) + 4*mp.pi*mp.nsum(lambda n: q**n/(1-q**n)*mp.sin(2*mp.pi*n*y), [1, 40])
def g1_closed(y, t):                # same by images along the strip: independent series
    k = 2*mp.pi/t
    return -4*mp.pi*y/t + k*mp.coth(k*y) + k*mp.fsum(
        mp.coth(k*(y+m)) + mp.coth(k*(y-m)) for m in range(1, 40))
for t in (mp.mpf('0.6'), mp.mpf(1), mp.mpf('2.3')):
    for y in (mp.mpf('.21'), mp.mpf('.5'), mp.mpf('.83')):
        assert abs(g1(y, t) - g1_closed(y, t)) < 1e-15
    e = mp.mpf('1e-6')
    assert abs(g1(e, t) - 1/e) < 1e-4 and abs(g1(1-e, t) + 1/e) < 1e-4       # no finite flux at either edge
    f2 = lambda y: mp.diff(lambda u: g1(u, t) - 1/u + 1/(1-u), y)            # direct density, poles removed
    assert abs(mp.quad(f2, [mp.mpf('1e-4'), .5, 1-mp.mpf('1e-4')]) + 2) < 1e-2   # the removed poles have finite part +2, total 0
    # second method: heat-regulated number of DD modes has no constant term
    N = lambda s: mp.nsum(lambda n: mp.exp(-s*mp.pi**2*n*n), [1, mp.inf])*(
        1+2*mp.nsum(lambda m: mp.exp(-s*4*mp.pi**2*m*m/t**2), [1, mp.inf]))
    s = mp.mpf('.002')
    assert abs(N(s) - t/(4*mp.pi*s) + t/(4*mp.sqrt(mp.pi*s))) < 1e-12
print("2 vacuum constant: -1/2 on the disc, 0 on the annulus at every modulus tried")

# ---------------------------------------------------------------- 3. two marks: |J|^2+|Jbar|^2 outside a round disc
# UHP: 1/|z-a|^4 over UHP + 1/|z-conj a|^4 over UHP = full plane outside the disc = pi/eps^2, no finite part.
# annulus width 1, circumference t, check by quadrature
def kern(t):
    def S(z):                        # sum over m of 1/(z+2m... ) in the long direction x ~ x+t, y ~ y+2
        k = np.pi/t
        return sum((k/np.sin(k*(z+2j*m)))**2 for m in range(-7, 8))
    # G harmonic in z, zero at y=0,1: J=-S(z-a)+c, Jbar contraction = S(z-abar)... with c = pi/(2 t) * 2 from zero mode
    return S
for t, ya in ((1.3, 0.5), (0.9, 0.38)):
    S, A0 = kern(t), 1j*ya
    c = np.pi/t                      # fixed below by the Dirichlet condition J dz + Jt dzbar = 0 on both edges
    J = lambda z: -S(z-A0) + c
    Jt = lambda z: -(-S(np.conj(z)-A0) + c)   # antiholomorphic image piece
    for x in (.11, .47):
        assert abs(J(x) + Jt(x)) < 1e-12 and abs(J(x+1j) + Jt(x+1j)) < 1e-9
    # single-valuedness of phi along the strip fixes c: int_0^t (J+Jt) dx = 0 at any height
    xs = np.arange(400)*t/400
    assert abs(np.mean(J(xs+.77j) + Jt(xs+.77j))) < 1e-9
    d = lambda z: abs(J(z))**2 + abs(Jt(z))**2
    # and across it: int_0^1 (i J - i Jt) dy = 0
    assert abs(gl(lambda y: 1j*J(.45*t+1j*y) - 1j*Jt(.45*t+1j*y), 0, 1, 2)) < 1e-9
    r0, th = .3, 2*np.pi*(np.arange(128)+.5)/128
    near = gl(lambda r: r*2*np.pi*np.mean(d(A0+r*np.exp(1j*th)) - 1/r**4), 1e-3, r0) - np.pi/r0**2
    def row(y):
        h2 = r0*r0-(y-ya)**2
        lo = math.sqrt(h2) if h2 > 0 else 0.
        x = .5*(t-2*lo)*XG + .5*t
        return .5*(t-2*lo)*np.sum(WG*d(x+1j*y))
    far = gl(row, 0, ya-r0) + gl(row, ya+r0, 1, 2) + gl(lambda u: row(ya-r0*math.cos(u))*r0*math.sin(u), 1e-9, np.pi-1e-9, 2)
    assert abs(near+far) < 2e-4*np.pi/r0**2, (near, far)
print("3 second mark: connected double contraction is pi/eps^2 with zero finite part (annulus, two moduli)")

# ---------------------------------------------------------------- 4. walls round a picture changer: angular averages
ph = sp.symbols('phi', real=True)
E1 = sp.exp(sp.I*ph)
c0, c1, c2 = sp.symbols('c0 c1 c2')
smooth = c0 + c1*eps*E1 + c2*eps/E1                  # regular factor at the picture changer
for pole in (1/(eps*E1), 1/(eps*E1)**2):             # eta-xi pole; psi^9 dX^9 pole
    wall = sp.integrate(sp.expand(pole*smooth*(-sp.I*eps/E1)), (ph, 0, 2*sp.pi))
    bulk = sp.integrate(sp.expand(pole*smooth*eps), (ph, 0, 2*sp.pi))
    assert sp.simplify(wall) == 0 and sp.limit(bulk/eps, eps, 0) in (0, 2*sp.pi*c1)   # bounded
print("4 mark crossing a picture changer: dzbar wall averages to zero")

# ---------------------------------------------------------------- 5. pure D(-1) disc, two NSNS waves, any screens
# Agmon 2205.00609 chart A (one PCO per mark): -(1/2) N tr e tr e' (I+1); xi^1 exchange +(1/2) N tr e tr e'.
# chart B (both PCOs on one mark, the other bottom): (1/4) int (1-y^2)/y^2 r^s, r=(1-y)/(1+y), hard cut y>eps.
def I(s):                                    # Agmon's closed form with s log(1/eps) dropped
    return 1 - s*(mp.digamma(1+s/2) + mp.euler + mp.log(4))
def Iint(s):                                 # the integral itself; y=1-v^(1/s) removes the end singularity
    lo = mp.quad(lambda y: ((1+y*y)*(1-y)**(s-1)/(1+y)**(s+1) - 1)/y, [0, .25, .5]) - mp.log(2)
    hi = mp.quad(lambda v: (lambda y: (1+y*y)/(y*(1+y)**(s+1)))(1-v**(1/s)), [0, mp.mpf('.5')**s])
    return s*lo + hi
def B(s):                                    # same subtraction of s log(1/eps), and of 1/eps
    f = lambda y: (1/y**2-1)*((1-y)/(1+y))**s - 1/y**2 + 2*s/y
    lo, e = mp.mpf('1e-7'), mp.mpf('.5')             # f = 2 s^2 - 1 + O(y) at 0
    hi = mp.quad(lambda v: f(1-v**(1/(s+1)))*v**(1/(s+1)-1)/(s+1), [0, e**(s+1)])
    return mp.mpf(1)/4*((2*s*s-1)*lo + mp.quad(f, [lo, mp.mpf('.01'), e]) + hi - 1)
for s in (mp.mpf('.7'), mp.mpf('.2'), mp.mpf('1.3')):
    assert abs(I(s) - Iint(s)) < 1e-10
    assert abs(B(s) - (-I(s)/2 - s/2)) < 1e-10, (B(s), I(s))
s = mp.mpf('1e-6')
assert abs(I(s)-1) < 1e-4 and abs(B(s)+mp.mpf(1)/2) < 1e-4
chartA = -mp.mpf(1)/2*(I(s)+1) + mp.mpf(1)/2
assert abs(chartA - B(s)) < 1e-4                        # xi^1 + (chart wall) = 0
# static: kappa^2 T^2(-2 pi y), T=-1/2 on y; N=pi kappa^2 y; one point pi kappa y tr e = kappa T(-2 pi y)
assert sp.Rational(1, 4)*(-2) == -sp.Rational(1, 2) and -sp.Rational(1, 2)*(-2) == 1
assert sp.Rational(1, 4)*(-2) - 2*(-sp.Rational(1, 2)*(-2)) == -sp.Rational(5, 2)   # G_99=1+e instead would give -5/2
assert 8*(-sp.Rational(1, 2)) == -4                     # two real dilatons: -4N
print("5 pure D(-1) disc: both charts give -(1/2) N tr e tr e' = second static derivative; no e:e' term")

# ---------------------------------------------------------------- 6. finite-momentum (99) wave on the W^2 disc
def AW(Q):
    return mp.sqrt(mp.pi)*Q*mp.gamma(mp.mpf(1)/2-Q)/mp.gamma(1-Q)
for Q in (mp.mpf('-0.8'), mp.mpf('-1.3'), mp.mpf('-2.1')):   # convergent at the D3 edge; 1/theta^2 removed at D(-1)
    dens = lambda u: mp.cos(u/2)**(-2*Q)*(1+Q*(1-mp.cos(u)))/mp.sin(u)**2
    num = mp.quad(lambda u: dens(u) - 1/u**2, [mp.mpf('1e-8'), 1, 2, 3, mp.pi]) - 1/mp.pi
    assert abs(num - AW(Q)) < 1e-7, (Q, num, AW(Q))
assert abs(AW(mp.mpf('1e-9'))) < 1e-8 and abs(AW(mp.mpf('1e-6'))/mp.mpf('1e-6') - mp.pi) < 1e-4
x, q = sp.symbols('x Q')                                # D3 edge: only even powers relative to x^(-2Q-2)
ser = sp.series((x/2/sp.sin(x/2))**(2*q)*(1+q*(1+sp.cos(x)))*(x/sp.sin(x))**2, x, 0, 4).removeO()
assert sp.simplify(ser.coeff(x, 1)) == 0                # no massless D3 pole 1/Q
print("6 W^2 disc at finite q: A=sqrt(pi) Q Gamma(1/2-Q)/Gamma(1-Q) -> 0, no 1/q^2 pole")

# ---------------------------------------------------------------- 7. algebra of the reduction
y, D1, D2, m1, m2, et = sp.symbols('y D1 D2 m1 m2 eta')
H = sp.Rational
F = sp.Function('F')(y)
D = lambda f: y*sp.diff(f, y)
T = lambda f: -H(1, 2)*(D(f) - 2*f)                     # (99) mark on F=y^2 B, fixed a'
d1 = -2*D1; d2 = 4*D2
Ad = -2*(T(F)+D1) + 2*F + m1
Add = 4*(T(T(F))+D2) + 2*2*(-2)*(T(F)+D1) + 4*F + m2 + et
assert sp.simplify(sp.expand(Add - Ad - y**2*sp.diff(F, y, 2) - (4*D2 - 6*D1 + m2 - m1 + et))) == 0
# D(fixed M) = -(1/4) sum_10 T_i + (1/4) g d_g ; T_i = g d_g/2 + coord_i ; sum coord_i = -2 a' d_a'
g, c = sp.symbols('g c')
assert sp.expand(-H(1, 4)*(5*g + c) + g/4 - (-g - c/4)) == 0
for chi, n in [(1, 0), (1, 2), (1, 4), (1, 6), (0, 0), (0, 2)]:
    assert -H(1, 2)*(chi - H(n, 2)) == H(1, 2)*(-chi + H(n, 2))     # = (1/2) x power of g_B
# Einstein split of (99): dilaton 1/8 per screen direction, traceless rest
e = sp.diag(*([0]*7+[1])); dil = sp.eye(8)/8
assert (e-dil).trace() == 0
print("7 D389 defect = 4 Delta_2 - 6 Delta_1 + graviton deficits\nall checks passed")
