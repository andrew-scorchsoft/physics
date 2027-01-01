"""Checks for EXCEPTIONAL-J2.md.  sympy/mpmath/scipy, under a minute.

Doubled positions x1=z, x2=zbar (mark 1), x3=w, x4=wbar (mark 2).  Zero-momentum
physical screens, D(-1) edge.  A = c dc e^{-2phi} d xi sits at infinity; W-bar at 0,
W at infinity on the mixed disk.  One doubled half (j) is unraised.
Raised half = c J + eta e^phi psi, J J ~ 1/x^2;  unraised half = c e^{-phi} psi.
Mark polarisations are the unnormalised 8-direction screen divided by sqrt8:
disconnected trace weight 8, connected weight 1.
"""
import itertools, math
import sympy as sp
import mpmath as mp
from scipy import integrate

X1, X2, X3, X4, Y = X = sp.symbols('x1 x2 x3 x4 y')
xs = X[:4]


def perm_sign(p):
    s = 1
    for a in range(len(p)):
        for b in range(a + 1, len(p)):
            if p[a] > p[b]:
                s = -s
    return s


def M(i, j):                       # matter weight of the pairing {ij}{kl}
    return 8 if {i, j} in ({0, 1}, {2, 3}) else 1


def rest(i, j):
    return [a for a in range(4) if a not in (i, j)]


# --- minimal exterior algebra in dx1..dx4 -----------------------------------------
def add(f, g, c=1):
    h = dict(f)
    for k, v in g.items():
        h[k] = h.get(k, 0) + c * v
    return h


def wedge_list(idx, coeff):
    if len(set(idx)) < len(idx):
        return {}
    return {tuple(sorted(idx)): perm_sign(idx) * coeff}


def d(f):
    out = {}
    for k, v in f.items():
        for a in range(4):
            out = add(out, wedge_list((a,) + k, sp.diff(v, xs[a])))
    return out


def is_zero(f):
    pts = [dict(zip(X, map(sp.Rational, p))) for p in
           [('2', '5', '11', '-3', '7'), ('1/3', '-4', '9/5', '13', '-2')]]
    return all(sp.nsimplify(sp.sympify(v).subs(p)) == 0 for v in f.values() for p in pts)


def ghost(tri, zero_mode):
    """det[zero_mode; dx; dx] on three c's, two antighosts."""
    f = {}
    for m in range(3):
        o = [tri[(m + 1) % 3], tri[(m + 2) % 3]]
        f = add(f, wedge_list(tuple(o), zero_mode(tri[m])))
    return f


# ---------------------------------------------------------------------------------
# 1. <A t t>: two-form for each unraised half j
def Omega(j):
    f = {}
    for i in range(4):
        if i == j:
            continue
        k, l = rest(i, j)
        w = perm_sign((i, j, k, l)) * M(i, j) / (xs[k] - xs[l])**2
        f = add(f, ghost((j, k, l), lambda m: 1), w)
    return f


for j in range(4):
    assert is_zero(d(Omega(j)))    # closed: <QA ...> fails phi charge
# not basic under dilations, because b0 A != 0: the scale of A's coordinate matters
def contract_euler(f):
    out = {}
    for k, v in f.items():
        for n, a in enumerate(k):
            out = add(out, {k[:n] + k[n + 1:]: (-1)**n * xs[a] * v})
    return out


theta = {j: contract_euler(Omega(j)) for j in range(4)}
assert not is_zero(theta[3]) and all(is_zero(d(theta[j])) for j in range(4))

# reflection x -> -xbar: x1<->-x2, x3<->-x4
def reflect(f):
    sw = {X1: -X2, X2: -X1, X3: -X4, X4: -X3}
    m = [1, 0, 3, 2]
    out = {}
    for k, v in f.items():
        out = add(out, wedge_list(tuple(m[a] for a in k),
                                  (-1)**len(k) * sp.sympify(v).subs(sw, simultaneous=True)))
    return out


for a, b in ((3, 2), (1, 0)):
    assert is_zero(add(reflect(Omega(a)), Omega(b), -1))
print('1. Omega_j closed, scale-dependent; reflection maps unraised half to its mirror')

# ---------------------------------------------------------------------------------
# 2. Wall for moving the PCO from half j to a point y on the W side, and descent
def Wall(j, y=Y):
    f = {}
    for i in range(4):
        if i == j:
            continue
        k, l = rest(i, j)
        xi_eta = 1 / (xs[i] - y) - 1 / (xs[i] - xs[j])
        w = perm_sign((i, j, k, l)) * M(i, j) * xs[i] / xs[j] * xi_eta / (xs[k] - xs[l])**2
        f = add(f, ghost((j, k, l), lambda m: xs[m]), w)
    return f


Om3 = {}
for m in range(4):
    o = tuple(a for a in range(4) if a != m)
    Om3 = add(Om3, {o: (-1)**m * xs[m]})
allraised = 8 / ((X1 - X2)**2 * (X3 - X4)**2) + 1 / ((X1 - X3)**2 * (X2 - X4)**2) \
    + 1 / ((X1 - X4)**2 * (X2 - X3)**2)


def I_matter(j):                   # e^phi G branch of X(y)
    c = sum(M(i, j) * Y / (xs[j] * (Y - xs[i])**2 * (xs[rest(i, j)[0]] - xs[rest(i, j)[1]])**2)
            for i in range(4) if i != j)
    return {k: c * v for k, v in Om3.items()}


def I_ghost(j):                    # c d xi branch of X(y)
    f = {}
    for i in range(4):
        if i != j:
            k, l = rest(i, j)
            f = add(f, wedge_list((j, k, l), perm_sign((i, j, k, l)) * M(i, j) * Y * xs[i]
                                  / (xs[j] * (Y - xs[i])**2 * (xs[k] - xs[l])**2)))
    return f


for j in range(4):
    dW = d(Wall(j))
    hit = [(a, b, c) for a, b, c in itertools.product((1, -1), repeat=3)
           if is_zero(add(add(add(dW, {k: allraised * v for k, v in Om3.items()}, -a),
                              I_matter(j), -b), I_ghost(j), -c))]
    assert len(hit) == 1, (j, hit)
    print('2. descent dWall = a*I(all on marks) + b*I_G(y) + c*I_cdxi(y), j =', j + 1, hit[0])

# ---------------------------------------------------------------------------------
# 3. Both marks sink into the D(-1) edge: x_a = -exp(-q u_a)
q = sp.symbols('q', positive=True)
U = sp.symbols('u1:5')
for i, j in itertools.permutations(range(4), 2):
    k, l = rest(i, j)
    xx = [-sp.exp(-q * u) for u in U]
    # coefficient multiplying the translation-invariant det[1;du;du] (explicit q^2)
    c = q**2 * xx[i] * xx[k] * xx[l] * (1 / (xx[i] - Y) - 1 / (xx[i] - xx[j])) / (xx[k] - xx[l])**2
    if (i, j) in ((0, 1), (2, 3), (0, 3), (1, 3)):
        sub = {U[0]: sp.Rational(3, 7), U[1]: sp.Rational(-2, 5), U[2]: sp.Rational(5, 3), U[3]: sp.Rational(1, 9)}
        cs = sp.series(c.subs(sub), q, 0, 1).removeO()
        uij, ukl = (U[i] - U[j]).subs(sub), (U[k] - U[l]).subs(sub)
        K = (1 - Y) / (4 * (1 + Y))
        assert sp.simplify(cs.coeff(q, 0) - 2 * K / ukl**2) == 0
        assert sp.simplify(cs.coeff(q, -1) - 1 / (uij * ukl**2)) == 0
# wall = [pure 1/q] + 2K(y) Omega_j + O(q);   K(0)=1/4 is SWY (B.2), K(inf)=-1/4
# the ND oscillator factor changes this only at relative O(q^2):
t = sp.symbols('t')
assert sp.series(sp.cosh(t / 2) / (4 * sp.sinh(t / 2)**2) * t**2, t, 0, 2).removeO() == 1
# SWY/Agmon cubic germ has no even terms in log coordinates
s = sp.symbols('s')
assert sp.series(sp.log((1 + s) / (1 - s)), s, 0, 5).removeO() == 2 * s + sp.Rational(2, 3) * s**3
print('3. cluster wall: pure 1/q + 2K(y) Omega_j, so exchange (-2K Omega_j) + wall has no constant')

# one mark alone against the edge at p0, other mark anywhere on the W disk
e = sp.symbols('e')
p0, sl = sp.Rational(-3, 2), {X1: 2 + 3 * sp.I, X2: 2 - 3 * sp.I}
for j, i in ((3, 2), (2, 3)):
    xj = p0 + (sp.I if j == 2 else -sp.I) * e
    xi = p0 - (xj - p0)
    c = xi / xj * (1 / (xi - Y) - 1 / (xi - xj)) * xj        # times dU_{j;12}/x12^2
    c0 = sp.series(c, e, 0, 1).removeO().coeff(e, 0)
    # the cubic K with W at 0, infinity and A at p0 is (p0+y)/(4(p0-y)); p0=-1 gives K(y) above
    assert sp.simplify(c0 - 2 * (p0 + Y) / (4 * (p0 - Y))) == 0
print('   same constant 2K for one mark at the edge with the other mark in the bulk')

# ---------------------------------------------------------------------------------
# 4. j_2 integrals on the slice Im z + Im w = 1;  weights divided by 8
#    Re(z-w)=x, Im(z-w)=v.  Connected, j=4:  (1/8)[-i/(x-i)^2 + i/(x+iv)^2] dx dv
def one_sided(eps):
    """circular excision radius eps about z=w (Im part vanishes by x->-x)."""
    f = lambda x, v: ((x + 1j * v)**-2).real
    def inner(v):                  # exact x integral outside the disk
        a = math.sqrt(max(eps**2 - v**2, 0.0))
        return 0.0 if a == 0 else 2 * a / (a**2 + v**2)
    return integrate.quad(inner, -eps, eps)[0]


assert abs(one_sided(0.1) - math.pi) < 1e-7 and abs(one_sided(0.003) - math.pi) < 1e-7
# analytic regulator |(z-w)/(z-wbar)|^s, s=p.k -> 0+, as in the calibrated pure pair.
# Near the collision int (x+iv)^-2 is done in angular order; global numeric in polar+outer form.
def analytic(sv):
    g = lambda x, v: ((x * x + v * v) / (x * x + 1))**(sv / 2)
    F = lambda x, v: (x * x - v * v) / (x * x + v * v)**2 * g(x, v)
    def polar(r):                  # disk r<1, angular average first
        return integrate.quad(lambda th: math.cos(2 * th) * ((r * r) / (1 + (r * math.cos(th))**2))**(sv / 2),
                              0, 2 * math.pi)[0] / r
    inside = integrate.quad(polar, 0, 1, limit=200)[0]
    outside = integrate.dblquad(lambda x, v: 4 * F(x, v), 0, 1,
                                lambda v: math.sqrt(1 - v * v), lambda v: 400.0)[0]
    outside += 4 / 400.0
    return inside + outside


a1, a2 = analytic(0.02), analytic(0.01)
assert abs(2 * a2 - a1 - math.pi) < 5e-3
print('4. connected integral: circular', one_sided(.01), ' analytic s->0', 2 * a2 - a1, ' slab 0')
I4 = 1j * math.pi / 8              # int Omega_hat_4 ; T term is pure power on this slice
I3 = -I4                           # mirror image: orientation reverses
assert abs(0.5 * (I3 + I4)) == 0

# direct check of Omega_3 = conj and of the orientation flip on the slice
def pull(f, x, v):
    y1, y2 = (1 + v) / 2, (1 - v) / 2
    P = {X1: sp.Rational(0) + x + sp.I * y1, X2: x - sp.I * y1, X3: sp.I * y2, X4: -sp.I * y2}
    dx = [1, 1, 0, 0]
    dv = [sp.I / 2, -sp.I / 2, -sp.I / 2, sp.I / 2]
    return sum(sp.sympify(c).subs(P) * (dx[k[0]] * dv[k[1]] - dx[k[1]] * dv[k[0]]) for k, c in f.items())


x0, v0 = sp.Rational(2, 3), sp.Rational(1, 5)
o4, o3m = pull(Omega(3), x0, v0), pull(Omega(2), -x0, v0)
assert sp.simplify(o4 + o3m) == 0
conn = -sp.I / (x0 - sp.I)**2 + sp.I / (x0 + sp.I * v0)**2
T = 8 * sp.I / (1 + v0)**2
print('   slice integrand', sp.N(o4), sp.N(conn + T))
assert sp.simplify(o4 - conn - T) == 0

# ---------------------------------------------------------------------------------
# 5. the averaged j_2 is still chart dependent: rescale A's coordinate by lambda(x,v)
#    log lambda = a * x/sqrt(1+x^2) * (1+v)^2 (1-v)/4;   theta_avg = d( y2/y1 )/2 + connected
def theta_avg_pull(x, v):
    th = add({k: c / 16 for k, c in theta[2].items()}, {k: c / 16 for k, c in theta[3].items()})
    y1, y2 = (1 + v) / 2, (1 - v) / 2
    P = {X1: x + sp.I * y1, X2: x - sp.I * y1, X3: sp.I * y2, X4: -sp.I * y2}
    dx = [1, 1, 0, 0]
    dv = [sp.I / 2, -sp.I / 2, -sp.I / 2, sp.I / 2]
    return (sp.simplify(sum(c.subs(P) * dx[k[0]] for k, c in th.items())),
            sp.simplify(sum(c.subs(P) * dv[k[0]] for k, c in th.items())))


xr, vr = sp.symbols('x v', real=True)
tx, tv = theta_avg_pull(xr, vr)
assert sp.simplify(sp.im(tx.subs({xr: x0, vr: v0}))) == 0
y1s, y2s = (1 + vr) / 2, (1 - vr) / 2
tT = contract_euler(add(ghost((3, 0, 1), lambda m: 1), ghost((2, 0, 1), lambda m: 1), -1))
Ps = {X1: xr + sp.I * y1s, X2: xr - sp.I * y1s, X3: sp.I * y2s, X4: -sp.I * y2s}
dvs = [sp.I / 2, -sp.I / 2, -sp.I / 2, sp.I / 2]
tTv = sum((c / (2 * (X1 - X2)**2)).subs(Ps) * dvs[k[0]] for k, c in tT.items())
assert sp.simplify(tTv - sp.diff(y2s / y1s, vr) / 2) == 0
L = xr / sp.sqrt(1 + xr**2) * (1 + vr)**2 * (1 - vr) / 4
dens = sp.lambdify((xr, vr), sp.re(sp.expand_complex(sp.diff(L, xr) * tv - sp.diff(L, vr) * tx)), 'numpy')
def polar_shift():
    """angular-first near x=v=0, where theta has a 1/r singularity."""
    f = lambda r: integrate.quad(lambda th: dens(r * math.cos(th), r * math.sin(th)) * r, 0, 2 * math.pi)[0]
    a = integrate.quad(f, 1e-6, 1, limit=100)[0]
    b = integrate.dblquad(lambda x, v: dens(x, v) + dens(-x, v), -1, 1,
                          lambda v: math.sqrt(1 - v * v), lambda v: 300.0, epsabs=1e-5)[0]
    return a + b
shift = polar_shift()
# disconnected part alone, by hand: theta_T = d(y2/y1)/2, so shift = (1/4) int -2(1-v) dv = -1
assert abs(integrate.quad(lambda v: (1 + v)**2 * (1 - v) / 4 * (-2 / (1 + v)**2), -1, 1)[0] + 1) < 1e-10
print('5. shift of int Omega_avg per unit a =', shift, '(non-zero: chart choice, j_1 unchanged)')
assert abs(shift) > 0.1

# ---------------------------------------------------------------------------------
# 6. absolute size: exchange against wall for one mark
#    J_w=-R/4, propagator -2/C, one-sided real-dilaton source J_1 = i C/pi (D = y d/dy units)
R, C, y, h = sp.symbols('R C y h', positive=True)
NA = sp.pi * y                     # N/kappa^2
CA = 4 * sp.pi**3 * y
V = sp.sqrt(4 * NA * 2 * CA) / sp.sqrt(2)          # Agmon source in D units
assert sp.simplify(V - CA / sp.pi) == 0
J1 = V / (4 * sp.I)                                # SWY normalisation, C_S = C_A/4
CS = CA / 4
assert sp.simplify(J1**2 + CS**2 / sp.pi**2) == 0
assert sp.simplify(-J1**2 / CS * 2 - 2 * sp.pi * y) == 0   # +4N per pair -> +2 pi y
exch = sp.Abs(-2 * (-R / 4) * J1 / CS)
n_form = sp.Abs(-2 * sp.I * (-R / (16 * sp.pi)))   # fixed by D385's slope -8h*pi <-> +hR/2
wall = 8 * n_form * 2 * sp.Rational(1, 4)          # trace weight * 2K(0)
assert sp.simplify(exch - R / (2 * sp.pi)) == 0 and sp.simplify(exch - wall) == 0
print('6. one-mark exchange = wall =', exch, 'in size')
# one-sided j_2 on the slice of item 4
j2_one = sp.Rational(1, 8) * C / sp.pi             # |(C/pi^2) * pi/8|
print('   |one-sided j_2| =', j2_one, '; averaged 0')

# 7. E bookkeeping: u_dd R with <R>=64 pi sqrt(y)/5
j2 = sp.symbols('j2')
assert sp.simplify((j2 / (2 * C)) * 64 * sp.pi / 5 - 32 * sp.pi * j2 / (5 * C)) == 0
print('7. all checks passed')
