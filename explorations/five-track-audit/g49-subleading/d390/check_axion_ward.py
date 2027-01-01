"""D390 axion Ward checks. Each block names the statement in AXION-WARD.md it tests."""
import itertools
import numpy as np, sympy as s, mpmath as mp
mp.mp.dps = 30
pi = s.pi
y, al, g = s.symbols('y alpha g', positive=True)      # y=1/g_B

# --- 1. Finite wave shift of the doubled action (finite-dimensional model, arbitrary V, j).
rng = np.random.default_rng(1)
n = 6
R = np.linalg.qr(rng.normal(size=(n, n)))[0]
Qm = R @ np.diag([0, 0, 1., 2, 3, 4]) @ R.T            # symmetric kinetic form with kernel
Gm = R @ np.diag([.3, 0, 1., 2, .5, .7]) @ R.T         # commutes with Qm
V = lambda P: np.sin(P @ np.arange(1, n+1)) + np.sum(P**4)
j = rng.normal(size=n)
S = lambda P, T: -.5*T@Qm@Gm@T + T@Qm@P + j@T + V(P)
for vec, charge_only in ((R[:, 0], False), (R[:, 1], True)):   # G T != 0; G T = 0
    P, T = rng.normal(size=(2, n))
    d = S(P+Gm@vec, T+vec) - S(P, T)
    assert abs(d - (j@vec + V(P+Gm@vec) - V(P))) < 1e-10
    if charge_only: assert abs(d - j@vec) < 1e-10
# A wave outside ker Q does not obey it.
v = R[:, 3]; assert abs(S(P+Gm@v, T+v)-S(P, T)-(j@v+V(P+Gm@v)-V(P))) > 1e-3

# --- 2. Page charge disk, Agmon (2.36),(2.42)-(2.46), in Einstein normalisation.
C, gc = 4*pi**3*y, 4*pi**s.Rational(5, 2)*al**2/y
kap = s.sqrt(s.Rational(1, 2)*(2*pi)**7*al**4/y**2)
one = s.sqrt(2)*gc*C/pi
assert s.simplify(one/(s.sqrt(2)*kap) - 2*pi*y) == 0   # axion: i*this = 2 pi i y
# (2.41)/(2.42) = (2.38)/(2.36): one common translation factor, so the phase is exp(iq.X)
assert s.simplify(2*gc*C/one - s.sqrt(2)*pi) == 0

# --- 3. Actual two-point disks against the connection, with the kappa^1 exchange.
x = s.symbols('x', real=True)
L = 2*pi*s.I*(x+s.I*y)
Haa = y**2*s.diff(L, x, 2)-y*s.diff(L, y)
Had = y**2*s.diff(L, x, y)+y*s.diff(L, x)
Hdd = y**2*s.diff(L, y, 2)+y*s.diff(L, y)
u = 4*gc**2*C; I0 = 1
assert s.simplify(u - 4*pi*kap**2*y) == 0
assert s.simplify(2*kap**2*Haa - u*I0) == 0
assert s.simplify(-2*kap**2*Had - (-s.I*u*I0)) == 0     # delta tau_2 = -d
A22k = 4*pi*kap**2*y               # from (6.9): -1/2 A22k = -2 pi kappa^2 y
assert s.simplify(2*kap**2*Hdd - (-u*(I0+1)+A22k)) == 0
# phase needed in (2.62) for (2.66): 1/2(A11+2i A12-A22) = u/2 (4I+1)
I = s.symbols('I')
assert s.expand((I + 2*s.I*(-s.I*I) + (I+1))/2 - (4*I+1)/2) == 0
def Ireg(z, eps):
    f = lambda t: (1+t*t)*(1-t)**(z-1)/(t*(1+t)**(z+1))
    # substitute 1-t=v^(1/z) near t=1
    a = mp.quad(f, [eps, mp.mpf(1)/4, mp.mpf(1)/2])
    b = mp.quad(lambda v: (1+(1-v**(1/z))**2)/((1-v**(1/z))*(2-v**(1/z))**(z+1))/z, [0, mp.mpf(1)/2**z])
    return z*(a+b)
for z in (mp.mpf('.3'), mp.mpf('.7')):
    e = mp.mpf(10)**-9
    assert abs(Ireg(z, e)-(1-z*(mp.digamma(1+z/2)+mp.euler+mp.log(4)+mp.log(e)))) < 1e-6

# --- 4. Clifford selection rules for a rank-one RR strength at the disk.
sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1., -1]).astype(complex); e2 = np.eye(2)
def kr(*a):
    r = np.eye(1)
    for b in a: r = np.kron(r, b)
    return r
Ga = []
for i in range(5):
    for m in (sx, sy): Ga.append(kr(*([sz]*i+[m]+[e2]*(4-i))))
G11 = kr(*[sz]*5); Pp = (np.eye(32)+G11)/2
sl = lambda v: sum(a*b for a, b in zip(v, Ga))
D3 = Ga[0]@Ga[1]@Ga[2]@Ga[3]
q = rng.normal(size=10)
tr = lambda *m: np.trace(np.linalg.multi_dot([Pp]+list(m)))
for M in range(10):
    assert abs(tr(sl(q), D3, Ga[M])) < 1e-10             # D3: no one-open conversion, either parity
    assert abs(tr(sl(q), Ga[M]) - 16*q[M]) < 1e-10       # D(-1): translation mode only
assert abs(np.trace(Pp@sl(q))) < 1e-10 and abs(tr(sl(q), D3)) < 1e-10  # kappa^1-type and no-open traces
def tang(): return np.r_[rng.normal(size=4), np.zeros(6)]
k, k2, e, ep = tang(), tang(), tang(), tang()
na, nb = np.r_[np.zeros(4), rng.normal(size=6)], np.r_[np.zeros(4), rng.normal(size=6)]
assert abs(tr(sl(q), sl(na), sl(k), sl(nb), D3)) < 1e-9  # scalar-scalar
assert abs(tr(sl(q), sl(na), sl(k), sl(e), D3)) < 1e-9   # scalar-photon
lc = np.zeros((4,)*4)
for p in itertools.permutations(range(4)): lc[p] = round(np.linalg.det(np.eye(4)[list(p)]))
t = tr(sl(q), sl(e), sl(k), sl(ep), D3)
assert abs(abs(t) - 16*abs(np.einsum('abcd,a,b,c,d', lc, q[:4], e[:4], k[:4], ep[:4]))) < 1e-9  # only F^F

# --- 5. Position phase with the SWY weights (3.12),(3.13),(2.24),(2.25).
a = g/(16*pi**3)
mW = lambda p: a**(-s.Rational(p)/2)*s.gamma(s.Rational(7+p, 2))/s.gamma(s.Rational(7, 2))
Minv2 = al*s.sqrt(g)
slopeD = s.simplify(-pi**2*al*mW(-1)/Minv2)
assert slopeD == -s.Rational(4, 15)
b = mp.mpf('.001'); aa = mp.mpf('.7')
J = lambda b: mp.quad(lambda t: t**6*mp.e**(-aa*t*t-(b/t if t else mp.inf)), [0, 1, 3, 12])
assert abs((J(b)-J(0))/J(0) + b*mp.sqrt(aa)*2/mp.gamma(3.5)) < 5e-7
firstD = s.simplify(2*pi*s.sqrt(al)*s.gamma(s.Rational(7, 2))/s.gamma(3)*mW(-s.Rational(1, 2))*s.sqrt(1/Minv2))
assert not firstD.has(g) and not firstD.has(al)
assert abs(float(firstD) - float(2*mp.pi*(16*mp.pi**3)**(-.25)*mp.gamma(3.25)/2)) < 1e-12

# --- 6. Mixed W^2 axion disk (D348 (4)) against the D3 harmonic function, per W before averaging.
W, q2 = s.symbols('W q2', positive=True)
open_ = -pi**2*al*q2*W/(8*pi**3/g)                        # C_D=pi^3/g, q2=q_parallel^2
T3 = s.sqrt(pi)/s.symbols('k', positive=True); kk = s.symbols('k', positive=True)
R4 = (2*kk**2*T3/(4*pi**3)).subs(kk, 8*pi**s.Rational(7, 2)*al**2*g)
assert s.simplify(R4 - 4*pi*g*al**2) == 0
r, c = s.symbols('r c', positive=True)
lap = lambda f: s.diff(f, r, 2)+5*s.diff(f, r)/r
f = -q2*R4/(4*r**2); assert s.simplify(lap(f)-q2*R4/r**4) == 0
h = s.symbols('h', positive=True)
invchi2 = s.integrate(h*s.exp(-W*h), (h, 0, s.oo))/s.integrate(h**2*s.exp(-W*h), (h, 0, s.oo))
closed = f.subs(r, 1)*invchi2/(4*pi**2*al)
assert s.simplify(closed-open_) == 0
slopeN = s.simplify(open_.subs(W, 1)*mW(1)/(q2*Minv2)); assert slopeN == -s.Rational(8, 5)
assert slopeD - slopeN == s.Rational(4, 3)               # on shell q_par^2=-q_D^2

# --- 7. D3 field of the mixed moduli: SWY (3.7) versus the ADHM dipole.
gs = 16*pi**s.Rational(5, 2)*al**2*g                     # SWY (A.35)
swy = 2**s.Rational(-3, 2)*pi**s.Rational(-3, 4)*s.sqrt(gs)
What = al*g/pi; gph = s.sqrt(2*pi*g)
assert s.simplify(swy - 2*pi**2*What/gph) == 0
X = s.symbols('x1:5', real=True); r2 = sum(z*z for z in X)
eta = np.zeros((3, 4, 4), int)
for c_ in range(3):
    for i in range(3):
        for k_ in range(3): eta[c_, i, k_] = int(s.LeviCivita(c_, i, k_))
        eta[c_, i, 3] = -(c_ == i); eta[c_, 3, i] = (c_ == i)
w3 = (2, -1, 3); pt = dict(zip(X, (s.Rational(1, 2), 1, -s.Rational(1, 3), 2)))
def dens(F):
    A = [sum(w3[c_]*int(eta[c_, m, n_])*X[n_] for c_ in range(3) for n_ in range(4))*F for m in range(4)]
    Fm = [[(s.diff(A[n_], X[m])-s.diff(A[m], X[n_])).subs(pt) for n_ in range(4)] for m in range(4)]
    return (Fm[0][1]*Fm[2][3]-Fm[0][2]*Fm[1][3]+Fm[0][3]*Fm[1][2])/(4*pi**2)
rv = r2.subs(pt); w2 = sum(z*z for z in w3)
tail = s.simplify(dens(1/r2**2)*pi**2*rv**4/w2); assert abs(tail) == 1; sg = tail
# for any profile f(r^2): density is the radial derivative -(1/8 pi^2) 2 ... of r^4 f^2, so the total is zero
t_ = s.symbols('t', positive=True)
def radial(fn): return -s.diff(t_**2*fn(t_)**2, t_)/(2*t_*pi**2)*1
for fn in (lambda t: 1/t**2, lambda t: 1/(t+1)**2, lambda t: s.exp(-t)):
    assert s.simplify(sg*dens(fn(r2)) - w2*radial(fn).subs(t_, rv)) == 0
assert s.limit(t_**2/(t_+1)**4, t_, 0) == 0 == s.limit(t_**2/(t_+1)**4, t_, s.oo)

# --- 8. Two-photon threshold: analytic log coefficient versus a direct Hankel transform.
d = s.symbols('d'); aexp = 4+d
ft = pi**2*2**(4-2*aexp)*s.gamma(2-aexp)/s.gamma(aexp)     # int d^4x e^{iqx} x^{-2a} = ft q^(2a-4)
logq2 = s.limit(ft*d, d, 0)/pi**2                          # coefficient of q^4 log q^2
assert s.simplify(logq2 + s.Rational(1, 192)) == 0
rho = lambda R: -2*R**2*(1-R**2)/(R**2+1)**5/(2*mp.pi**2*R**2)   # profile 1/(r^2+1)^2
# check rho against the symbolic radial density
assert abs(rho(mp.mpf(2)) - mp.mpf(str(s.N(radial(lambda t: 1/(t+1)**2).subs(t_, 4), 30)))) < 1e-20
def rr(q):   # exact via modified Bessel moments: int r^3 J1(qr)/(qr) (r^2+1)^(-n)
    M = lambda n: (q/2)**(n-2)*mp.besselk(n-2, q)/(2*mp.gamma(n))
    return 4*(M(4)-2*M(5))
chk = 4*mp.pi**2*mp.quad(lambda R: rho(R)*R**3*mp.besselj(1, R/2)/(R/2), [0, 1, 3, 10, 40, 400])
assert abs(rr(mp.mpf('.5'))-chk) < 1e-7 and abs(rr(mp.mpf('1e-6'))) < 1e-10
mp.mp.dps = 50
Lc = lambda q: rr(2*q)-4*rr(q)
qq = mp.mpf('1e-5'); co = (Lc(2*qq)-16*Lc(qq))/(192*qq**4*mp.log(4))
assert abs(co+mp.mpf(1)/192) < 1e-6
coef = s.simplify(-s.Rational(1, 192)*(What**2)*mW(2)/Minv2**2)
assert s.simplify(coef+7*pi/24) == 0

# --- 9. Half-order mark g_B R: soft response is exactly O(1)*sqrt(g) q_D^2/M^2.
m = lambda R_, H_: s.gamma(3+H_)/2*a**(-s.Rational(7+R_-H_, 2))*s.gamma(s.Rational(7+R_-H_, 2))/2/(a**(-s.Rational(7, 2))*s.gamma(s.Rational(7, 2))/2)
assert m(0, 0) == 1
half = s.simplify(-pi**2*al/3*g*(m(1, 1)-m(1, 0)*m(0, 1))/(Minv2*s.sqrt(g)))
assert half.free_symbols == set(); print('gR half-order slope', half, float(half))

# --- 10. Infrared degree of a connected soft region containing q, by direct enumeration.
# Open/closed soft line: +4/+10 momenta, -2 propagator.  Brane/bulk vertex: -4/-10 delta functions,
# derivative count at least (number of open ends)/2.  Lines either join soft vertices or end on the hard core.
best = {}
for Vb, VB in itertools.product(range(4), range(4)):
    V_ = Vb+VB
    if V_ == 0: continue
    for io, ic, no, nc in itertools.product(range(4), range(5), range(4), range(4)):
        if io+ic < V_-1 or no+nc == 0: continue
        if Vb == 0 and (io or no): continue
        if io > max(0, Vb-1)+2: continue
        if ic < VB-(Vb == 0): continue                        # bulk vertices are reached only by closed lines
        if 2*ic+nc+1 < 3*VB - (0 if Vb else 0): continue       # bulk valence, q counted once
        if VB == 0 and Vb > 1 and io+ic < Vb-1: continue
        deg = 4*(io+no)+10*(ic+nc)-2*(io+ic+no+nc)-4*Vb-10*VB+(2*io+no)+2*VB
        key = (no, nc); best[key] = min(best.get(key, 99), deg)
assert best[(1, 0)] == -1                                     # one-open conversion: the only possible 1/q
assert min(v_ for k_, v_ in best.items() if k_ != (1, 0)) >= 2
assert best[(0, 1)] == 4 and best[(2, 0)] == 2                # photon ends add one each: 4
print('All D390 axion Ward checks: PASS; slopes', slopeD, slopeN, 'log', coef)
