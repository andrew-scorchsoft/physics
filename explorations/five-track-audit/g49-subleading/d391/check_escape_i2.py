"""Checks for ESCAPE-I2.md.  Run: python3 -B check_escape_i2.py   (under a minute)

Nothing here computes the physical four-photon amplitude.
"""
import numpy as np
import sympy as sp
import mpmath as mp

# ---------------------------------------------------------------- 1. definition
w, eps, c, q, a = sp.symbols('w epsilon c q a')
i0, i1, i2, p0, p1, p2 = sp.symbols('i0 i1 i2 p0 p1 p2')
lead = sp.series(sp.exp(2*w), w, 0, 3).removeO()
den = sp.expand(lead*(1 + eps*(i0 + i1*w + i2*w**2)))
row = [sp.simplify((den.coeff(w, n)/lead.coeff(w, n)).expand().coeff(eps, 1)) for n in range(3)]
assert row == [i0, i0 + i1/2, i0 + i1 + i2/2]
assert sp.solve(row[:2], [i0, i1]) == {i0: 0, i1: 0}
# second difference; a field-independent closed-leg factor (2,1,0)*c drops out
assert sp.expand(row[2] - 2*(row[1] + c) + (row[0] + 2*c)) == i2/2

# polynomial class of D309: row_n = m_n (p0+n p1+n^2 p2)/(n+1)
m = [sp.gamma(n + 2)/sp.gamma(n + sp.Rational(3, 2)) for n in range(3)]
poly = [m[n]*(p0 + n*p1 + n**2*p2)/(n + 1) for n in range(3)]
to_i = lambda r: (sp.simplify(r[0]), sp.simplify(2*(r[1] - r[0])), sp.simplify(2*(r[2] - 2*r[1] + r[0])))
I = to_i(poly)
rp = sp.sqrt(sp.pi)
assert sp.simplify(I[0] - 2*p0/rp) == 0
assert sp.simplify(I[1] - (-4*p0 + 8*p1 + 8*p2)/(3*rp)) == 0
assert sp.simplify(I[2] - (12*p0 - 16*p1 + 48*p2)/(15*rp)) == 0
s = sp.solve(I[:2], [p0, p1], dict=True)[0]
assert sp.simplify(I[2].subs(s) - 64*p2/(15*rp)) == 0
# an operator-valued leg factor c*r on each closed leg does NOT drop out
legs = [(2 - n)*c*m[n] for n in range(3)]
sol = sp.solve([row[0] + legs[0], row[1] + legs[1]], [i0, i1], dict=True)[0]
assert sp.simplify(row[2].subs(sol) - (i2/2 - 4*c/(3*rp))) == 0
# same thing in p language with p2=0: c_half = -2c m2/3 (ONSHELL referee)
sol = sp.solve([poly[0].subs(p2, 0) + legs[0], poly[1].subs(p2, 0) + legs[1]], [p0, p1], dict=True)[0]
assert sp.simplify(poly[2].subs(p2, 0).subs(sol) + 2*c*m[2]/3) == 0
# overall weight c_w plus a leg factor (scalar or operator): the two protected rows kill both
cw = sp.symbols('c_w')
assert sp.solve([cw + 2*c, cw + c], [cw, c]) == {cw: 0, c: 0}
assert sp.solve([cw + legs[0], cw + legs[1]], [cw, c]) == {cw: 0, c: 0}
# charge-one mode of any Laplace equation y^2(f''-4pi^2 f)=A f: only integer powers of 1/y
z_, b1 = sp.symbols('z b1', positive=True)               # z = sqrt(Y)
Y = sp.symbols('Y', positive=True)
mode = sp.exp(-2*sp.pi*Y)*(1 + b1/sp.sqrt(Y))
res = sp.expand(sp.simplify((Y**2*(sp.diff(mode, Y, 2) - 4*sp.pi**2*mode)*sp.exp(2*sp.pi*Y)).subs(Y, z_**2)))
assert sp.simplify(res.coeff(z_, 1) - 2*sp.pi*b1) == 0   # nothing at order sqrt(Y) can cancel it: b1=0
print("1  c_half=i2/2; i2 = 64 p2/(15 sqrt(pi)) once i0=i1=0; leg operator c*r shifts c_half by -4c/(3 sqrt(pi))")

# ------------------------------------------------- 2. beta-independence lemma
# I depends on (beta, g_A, f) only through (g_A, f).  y = rho/(2 pi g_A), rho=beta/l_s.
rho, y, f = sp.symbols('rho y f', positive=True)
k = sp.symbols('k', positive=True)
# flow y d/dy of y^(-1/2) i(w), w = 2 pi y f^2
W = 2*sp.pi*y*f**2
corr = y**sp.Rational(-1, 2)*(i0 + i1*W + i2*W**2)
flow = sp.expand(sp.simplify(y*sp.diff(corr, y)*sp.sqrt(y)))
assert sp.simplify(flow - (-i0/2 + i1*W/2 + 3*i2*W**2/2)) == 0
# the only y-independent shape is sqrt(w), which is not smooth at f=0
shape = sp.Function('s')
ode = sp.dsolve(-shape(w)/2 + w*shape(w).diff(w), shape(w))
assert sp.simplify(ode.rhs/sp.sqrt(w)).free_symbols <= {sp.Symbol('C1')}
print("2  flow coefficients (-i0/2, i1/2, 3 i2/2); only y-independent half-order shape is sqrt(w)")

# ------------------------------------------------- 3. which tails carry flux
h, mm = sp.symbols('h m')
Lap = lambda F: 4*h*sp.diff(F, h, 2) + 12*sp.diff(F, h)
flux = lambda F: sp.simplify(4*h**3*sp.diff(Lap(F), h))
hp = sp.symbols('hp', positive=True)
assert sp.simplify(4*hp**3*sp.diff(4*hp*sp.diff(hp**mm, hp, 2) + 12*sp.diff(hp**mm, hp), hp)
                   - 16*mm*(mm + 2)*(mm - 1)*hp**(mm + 1)) == 0
# relative weight two: g^k h^(1-2k-2j) s^(2j), k>=0, j>=1
surv = [(K, j) for K in range(6) for j in range(1, 8)
        if (lambda M: M + 1 >= 0 and M*(M + 2)*(M - 1) != 0)(1 - 2*K - 2*j)]
assert surv == [(0, 1)] and flux(1/h) == 32
assert flux(1/h**2) == 0                              # a Coulomb monopole carries none
assert sp.simplify(flux(1/h**4) + 640/h**3) == 0
# response to that unique survivor: density ~ 1/|D-F|^2 ; rows 1 : 2/3 : 8/15
mp.mp.dps = 20
mom = lambda n: mp.quad(lambda x: mp.e**(-x*x/4)*x**(2*n), [0, 2, 6, 14, 30])/mp.factorial(2*n + 1)/4**n
ser = [(-1)**n*mom(n)/mom(0) for n in range(3)]       # in J^2 = 8w
ii = [ser[n]*8**n for n in range(3)]
assert max(abs(x - z) for x, z in zip(ii, [1, mp.mpf(-2)/3, mp.mpf(2)/5])) < 1e-12
rows = [ii[0], ii[0] + ii[1]/2, ii[0] + ii[1] + ii[2]/2]
assert max(abs(x - z) for x, z in zip(rows, [1, mp.mpf(2)/3, mp.mpf(8)/15])) < 1e-12
assert all(sp.simplify(m[n]/(n + 1)/m[0] - sp.Rational(*t)) == 0 for n, t in enumerate([(1, 1), (2, 3), (8, 15)]))
print("3  only s^2/h carries flux at relative sqrt(g); it gives rows 1 : 2/3 : 8/15, so R^2 alone forbids it")

# --------------------------------------- 4. the cylinder: signs, velocity, tower
rng = np.random.default_rng(3)
CH = -1                                                 # chirality matching the product formula
def chars(al):
    V = 2*np.sum(np.cos(al))
    S = sum(np.cos(0.5*(al[0] + e1*al[1] + e2*al[2] + e1*e2*al[3]*CH)) for e1 in (1, -1) for e2 in (1, -1))*2
    return V - S
def prod(al):
    A, B, C_, D = al
    return 16*np.sin((A+B+C_+D)/4)*np.sin((A+B-C_-D)/4)*np.sin((A-B+C_-D)/4)*np.sin((A-B-C_+D)/4)
ov = []
for _ in range(20):
    al = rng.uniform(-3, 3, 4) + 1j*rng.uniform(-.5, .5, 4)
    ov.append(chars(al)/prod(al))
ov = np.array(ov); assert np.allclose(ov, ov[0]) and abs(abs(ov[0]) - 1) < 1e-10
th, u = 0.37, 0.21
D0 = lambda t1, t2, r=0j: abs(chars(np.array([np.pi - 2*t1, np.pi - 2*t2, 2j*r, 0], complex)))
assert D0(th, th) < 1e-12                              # one duality: no force
assert abs(D0(th, -th) - 16*np.sin(th)**2) < 1e-12     # the binding one: order f^2 force
# velocity enters as sinh^2(u/2) polynomially: nothing non-analytic in f or v
x = np.sinh(u/2)**2
assert abs(D0(th, th, u) - 16*abs((np.cos(th)**2 + x)*x)) < 1e-12
print("4a massless cylinder: 0 for the no-force duality, 16 sin^2(theta) for the binding one")

# Exact annulus at relative angle J=i s (D345/D347).  C = -4 Int du/u Ehat^2 exp(-2 pi h u)
def Ehat2(ss, uu):
    aa = mp.mpc(0, 1)*mp.pi*ss
    if uu >= 1:                                        # open channel, nome exp(-pi u)
        n = mp.e**(-mp.pi*uu); z = mp.pi*ss*uu
        r = mp.jtheta(1, z, n)*mp.jtheta(4, 0, n)/(mp.jtheta(4, z, n)*mp.jtheta(1, 0, n, 1))
        return r*r
    n = mp.e**(-mp.pi/uu)                              # closed channel
    r = mp.jtheta(1, aa, n)*mp.jtheta(2, 0, n)/(mp.jtheta(2, aa, n)*mp.jtheta(1, 0, n, 1))
    return -r*r*uu*uu
mp.mp.dps = 20
z1, z2 = mp.mpf('.13'), mp.mpf(1)
assert abs(Ehat2(z1, z2) - Ehat2(z1, z2 - mp.mpf(10)**-12)) < 1e-10   # channels agree

NT, NS = 5, 16                                         # s^2 ... s^8
xg, wg = np.polynomial.legendre.leggauss(40)
edges = [0, .25, .5, 1, 1.5, 2, 3, 4.5, 7, 10.5]
U = np.concatenate([(b_-a_)/2*xg + (a_+b_)/2 for a_, b_ in zip(edges, edges[1:])])
WU = np.concatenate([(b_-a_)/2*wg for a_, b_ in zip(edges, edges[1:])])
mp.mp.dps = 30
tay = np.zeros((len(U), NT))
for iu, uu in enumerate(U):
    R = mp.mpf('.06')/max(1, uu)
    zs = [R*mp.expjpi(mp.mpf(2*kk)/NS) for kk in range(NS//2)]   # even function of s
    v = [Ehat2(zz, mp.mpf(float(uu))) for zz in zs]
    for j in range(1, NT):
        tay[iu, j] = float(mp.re(sum(v[kk]*mp.expjpi(-mp.mpf(4*j*kk)/NS) for kk in range(NS//2))/(NS//2))/R**(2*j))

def cj(j, hh, der):                                    # h-derivatives of the s^(2j) term of C
    return np.sum(WU*(-4/U)*tay[:, j]*(-2*np.pi*U)**der*np.exp(-2*np.pi*hh*U))
for hh in (1., 1.5, 2.):                               # s^2 term is exactly -1/h^2: no s^2/h, no massive piece
    assert abs(cj(1, hh, 0)*hh**2 + 1) < 1e-9
def K(hh, light=False):
    """(pi/b)^4 S/(16 pi^4) * s-expansion; light value -40/h^3+168 s^2/h^5-432 s^4/h^7"""
    d = sp.symbols('d'); S2 = sp.symbols('S2')
    Cs = 0
    for j in range(1, NT):
        if light: ser_ = sp.series(-sp.log(1 + S2/h**2), S2, 0, NT).removeO().coeff(S2, j); co = [float(sp.diff(ser_, h, r).subs(h, hh)) for r in range(4)]
        else: co = [cj(j, hh, r) for r in range(4)]
        Cs += S2**j*sum(co[r]*d**r/sp.factorial(r) for r in range(4))
    e, term = 0, sp.Integer(1)
    trunc = lambda ex: sum(cf*S2**pq[0]*d**pq[1] for pq, cf in sp.Poly(sp.expand(ex), S2, d).terms() if pq[0] < NT and pq[1] < 4)
    for r in range(1, NT):
        term = trunc(term*Cs)/r; e += term
    P = sp.Poly(sp.expand(e), S2, d); G = lambda j, r: float(P.coeff_monomial(S2**j*d**r))*[1, 1, 2, 6][r]
    # dh(4h F''+12F') = 4h F'''+16F''
    Sj = [4*hh**3*(4*hh*G(j, 3) + 16*G(j, 2)) for j in range(2, NT)]
    if light: pref = [1, 0, 0]
    else:
        t = sp.series((sp.pi*sp.Symbol('x')/sp.tanh(sp.pi*sp.Symbol('x')))**4, sp.Symbol('x'), 0, 6).removeO()
        pref = [float(t.coeff(sp.Symbol('x'), 2*r)) for r in range(3)]
    return [sum(pref[r]*Sj[n-r] for r in range(n + 1))/16 for n in range(3)]
Lg = K(1.3, True)
assert np.allclose(np.array(Lg)*np.array([1.3**3, 1.3**5, 1.3**7]), [-40, 168, -432], rtol=1e-8)
print("4b cut remainder K_n(h)*h^3, h^5, h^5 for the full tower (light: -40, 168, -432/h^2)")
for hh in (0.6, 1., 2., 4.):
    kk = K(hh); print("    h=%.1f  %10.4f %10.4f %10.4f" % (hh, kk[0]*hh**3, kk[1]*hh**5, kk[2]*hh**5))
kk = K(14.)
# far values: e^(-d/h^2), d=tanh^2(pi s)/pi^2  ->  -20/h^3 + 28 s^2/h^5 - (56 pi^2/3) s^4/h^5 - 18 s^4/h^7
assert abs(kk[0]*14**3 + 20) < 1e-3 and abs(kk[1]*14**5 - 28) < 1e-2
assert abs(kk[2]*14**5 + 56*np.pi**2/3 + 18/14**2) < 1e-1
print("   row 2 remainder is s^4 K_2: relative y^(-7/2) at fixed string-size cut, zero as the cut is removed")

# -------------------------------- 5. collapsed edge = D0 emitting neutral radiation
# a) dictionary: y*a0 = eps*M0^2/pi, v = L1 L2, y = L1/L2, M0 = 2pi/L2
L1, L2, ep = sp.symbols('L1 L2 epsilon_c', positive=True)
v_, y_ = L1*L2, L1/L2
assert sp.simplify(y_*4*sp.pi*ep/v_ - ep*(2*sp.pi/L2)**2/sp.pi) == 0
# b) static D0, linear coupling to the bound-state flux direction: <FF>(T) = d_T^2 G.  One-sided integral
#    at each neutral proper time B.
T, B = sp.symbols('T B', positive=True)
g5 = (4*sp.pi*B)**sp.Rational(-5, 2)*sp.exp(-T**2/(4*B))
xs = sp.symbols('x1:5', real=True)
g5x = (4*sp.pi*B)**sp.Rational(-5, 2)*sp.exp(-(T**2 + sum(z**2 for z in xs))/(4*B))
lap4 = sum(sp.diff(g5x, z, 2) for z in xs).subs({z: 0 for z in xs})
half = lambda F: sp.simplify(sp.integrate(F, (T, 0, sp.oo)))
# off shell at fixed B:  -lap4 G = d_T^2 G - d_B G ; the d_B part is a proper-time total derivative
assert sp.simplify(-lap4 - sp.diff(g5x, T, 2).subs({z: 0 for z in xs}) + sp.diff(g5, B)) == 0
assert half(sp.diff(g5, T, 2)) == 0
ends = sp.simplify(sp.integrate(half(-lap4), (B, ep, sp.oo)) - half(g5.subs(B, ep)))
assert ends == 0
val = sp.simplify(half(g5.subs(B, ep)))
assert sp.simplify(val - 1/(32*sp.pi**2*ep**2)) == 0   # integer power of eps: contact of 4 tangent dimensions
# c) first recoil term T*(d^4) leaves an odd power of the cut: a local mass term, to be killed by superpartners
rec = sp.simplify(sp.integrate(half(T*sum(sp.diff(sum(sp.diff(g5x, z, 2) for z in xs), zz, 2) for zz in xs).subs({z: 0 for z in xs})), (B, ep, sp.oo)))
assert rec != 0 and sp.simplify(sp.diff(rec*ep**sp.Rational(5, 2), ep)) == 0
print("5  one-sided face: static moment is 1/(32 pi^2 eps^2) from the B endpoint only; recoil leaves", rec)
print("ALL CHECKS PASS")
