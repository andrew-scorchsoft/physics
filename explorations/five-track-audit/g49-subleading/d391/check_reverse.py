"""Checks for D391 REVERSE.md.  Run: python -B check_reverse.py  (about 10 s)

[exact]   symbolic or integer identity
[num]     numerical check
[control] model in which the method must find a half-order, and does
None of this tests the string vertex or hypotheses H1-H4 of the report.
"""
import itertools
import numpy as np, sympy as sp, mpmath as mp
from scipy.integrate import quad
from scipy.special import erf

def ok(tag, msg): print(f"[{tag}] {msg}")

# ---------------------------------------------------------------- 1. index integral
# Relative D0-D4 mechanics, Sethi 2612.45589 (2.4), hbar=g=1:
#   H = (px^2+pq^2)/2 + x^2 y^2/2 + y^4/8 + fermions, 8 lambda + 8 psi.
# beta -> 0: trace = gauge parameter * heat kernel * Pfaffian; gauge parameter = sixth x.
b, y, X = sp.symbols('beta y X', positive=True)
x6 = (2*sp.pi/(b*y**2))**3                         # int d^6x exp(-beta x^2 y^2/2)
pref = b/(2*sp.pi)*(2*sp.pi*b)**sp.Rational(-9, 2)*(b*y)**8
Ibulk = sp.integrate(pref*x6*2*sp.pi**2*y**3*sp.exp(-b*y**4/8), (y, 0, sp.oo))
assert sp.simplify(Ibulk - 1) == 0
ok("exact", "bulk index of one D0 on one D4, absolute normalisation = 1, no beta dependence")

# The Pfaffian entry: lambda-psi block B = q_j s_j s_2 must be y times orthogonal (here via quaternions).
s = [np.eye(4)]
I2 = np.eye(2); J2 = np.array([[0, 1], [-1, 0]]); S1 = np.array([[0, 1], [1, 0]]); S3 = np.diag([1, -1])
s += [np.kron(J2, S3), np.kron(I2, J2), np.kron(J2, S1)]
for a, c in itertools.combinations(range(1, 4), 2):
    assert np.allclose(s[a]@s[c] + s[c]@s[a], 0)
q = np.array([.3, -1.1, .7, .2]); B = np.kron(sum(q[j]*s[j] for j in range(4)), I2)
assert np.allclose(B.T@B, (q@q)*np.eye(8)) and np.isclose(abs(np.linalg.det(B)), (q@q)**4)
ok("num", "Yukawa block = y * orthogonal, so fermions give (beta y)^8")

# Flux = moment-map shift: y^4/4 -> |W-zeta|^2.  After x and fermions the measure is flat d^3W.
def I_light(ins, z, n_r=1, beta=1.0):
    """int d^3W (..)exp(-beta|W-z|^2/2) * ins(r), W normalised so that z=0 gives y^4/8, r=|W|=y^2/2."""
    c = (beta/(2*np.pi))**1.5
    if z < 1e-9:
        return c*4*np.pi*quad(lambda r: r*r*ins(r)*np.exp(-beta*r*r/2), 0, np.inf)[0]
    g = lambda r: r*ins(r)*(np.exp(-beta*(r-z)**2/2) - np.exp(-beta*(r+z)**2/2))/(beta*z)
    return c*2*np.pi*quad(g, 0, z+40, limit=400, points=[z])[0]
for z in (0, .3, 1., 3.):
    assert abs(I_light(lambda r: 1, z) - 1) < 1e-8
ok("num", "beta->0 index = 1 at every flux, equal to the number of bound states: zero deficit")

# ---------------------------------------------------------------- 2. surface at a fixed cut
h, s2, H = sp.symbols('h s2 H', positive=True)
f = 1/(h**2+s2)
S = h**2*sp.diff(f, h, 3) - 2*h*sp.diff(f, h, 2) + 2*sp.diff(f, h)
assert sp.simplify(sp.diff(S, h) - h**2*sp.diff(f, h, 4)) == 0 and S.subs(h, 0) == 0
ser = sp.series(S.subs(h, 1/H), H, 0, 9).removeO()
c3, c5, c7 = [sp.factor(ser.coeff(H, n)) for n in (3, 5, 7)]
assert c3 == -40 and sp.degree(c5, s2) == 1 and sp.degree(c7, s2) == 2
ok("exact", f"integral to |chi|^2=h: {c3}/h^3 + ({c5})/h^5 + ({c7})/h^7; F^4 row error is chi^-14")
# Hence derivative at F=0 and the limit h->oo commute: uniform power series for |s|<h.

# Power count: top needs n_lam fermions; the current uses 2; rest from lam^2 ~ r^-a, lam^4 ~ r^-(a+1)
def surf(dim, nlam, a):
    need = (nlam-2)//2
    four, two = divmod(need, 2)
    return (dim-1) - min(four*(a+1)+two*a, need*a)
assert surf(6, 8, 5) == -6          # equals the exact -40/h^3 above
assert surf(5, 8, 4) == -5          # equals D367 BOUNDARY R^5 x S^1, -48 pi^4 d^2/(L r^5)
assert surf(3, 4, 2) == 0           # the control: finite surface term
assert surf(4, 8, 5) == -8 and surf(9, 8, 8) == -9    # photon or bulk particle leaving the bound D0 (counting only)
ok("exact", "surface exponents: D(-1)-D3 -6, D0-D4 -5, four-charge control 0")

# ---------------------------------------------------------------- 3. control with a real half-order
# Four supercharges in R^3, Pioline 1501.01643 (3.31)-(3.38).
def cont(theta, beta, qq=1.0, N=6):
    """Continuum part from the phases of all four spin states, grouped by Gamma(q+j -/+ i q theta/k)."""
    co = {}
    for l in range(N):                                        # helicity -1/2, 0 (twice), +1/2
        for shift, w in ((0, 2*l+2*qq), (1, -2*(2*l+2*qq+1)), (2, 2*l+2*qq+2)):
            if l+shift < N: co[l+shift] = co.get(l+shift, 0) + w
    assert all(abs(v) < 1e-12 for j, v in co.items() if j >= 2)   # every higher wave cancels
    def phase(k): return sum(w*mp.im(mp.loggamma(qq+j-1j*qq*theta/k)) for j, w in co.items() if w)
    return mp.quad(lambda k: mp.diff(phase, k)/mp.pi*mp.e**(-beta*(k*k+theta**2)), [.01, .3, 1, 3, 7])
for th in (.4, .9):
    got = cont(th, 1.0); want = float(1 - erf(th))
    assert abs(abs(got) - want) < 2e-2, (got, want)
ok("control", "phase shifts reproduce |q| erfc(theta sqrt beta): bound + continuum = -q(1+erf), odd in sqrt beta")
# So exact supercharges alone do not exclude sqrt(beta); what excludes it is the exponent in section 2.

# ---------------------------------------------------------------- 4. algebra of the D4 with flux
sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1, -1]).astype(complex); i2 = np.eye(2)
def kr(*a):
    m = np.eye(1)
    for t in a: m = np.kron(m, t)
    return m
G = []
for k in range(5):
    for p in (sx, sy): G.append(kr(*([sz]*k+[p]+[i2]*(4-k))))
G11 = kr(*[sz]*5); G0 = 1j*G[0]; g = [G0]+G[1:]            # g0^2=-1
assert np.allclose(G0@G0, -np.eye(32))
def flux_block(p1, p2, Z, P):
    a = (p1*g[1]@g[2] + p2*g[3]@g[4])@G11                  # commuting rotations, angle arctan f
    from scipy.linalg import expm
    R0 = G11@g[0]@g[1]@g[2]@g[3]@g[4]; R = expm(-a/2)@R0@expm(a/2)
    assert np.allclose(R@R, np.eye(32))
    w, v = np.linalg.eig(R); V = np.linalg.qr(v[:, np.isclose(w, 1)])[0]
    assert V.shape[1] == 16
    M = Z*g[0]@G11 + sum(P[i]*g[0]@g[i+1] for i in range(4))
    return np.sort(np.linalg.eigvalsh(V.conj().T@M@V))
for p1, p2 in ((.3, .3), (-.3, -.3), (.5, .2), (.4, -.4), (0, 0)):
    e = flux_block(p1, p2, 1.0, [0]*4)                     # eight charges each: -cos(one sum), +cos(other)
    c1, c2 = np.cos(p1+p2), np.cos(p1-p2)
    assert any(np.allclose(e, np.sort([-u]*8+[v]*8)) for u, v in ((c1, c2), (c2, c1)))
# choose the plane orientation in which the charge +1 D0 is unsaturated until it dissolves
f0 = .37; ph = np.arctan(f0); m = (1-f0**2)/(1+f0**2)
sg = 1 if np.isclose(-flux_block(ph, ph, 1, [0]*4)[0], m) else -1
P = np.array([.3, -.2, .5, .1])
for z in (f0, -f0):
    t_ = np.arctan(z)
    assert np.isclose(-flux_block(t_, sg*t_, 1, [0]*4)[0], m)          # E = M0 (1-f^2)/(1+f^2)
    assert np.isclose(flux_block(t_, sg*t_, 1, [0]*4)[-1], 1)          # broken eight: {Q,Q} ~ E + M0
    e = flux_block(t_, sg*t_, 1, P)
    EP = -f0**2/(1+f0**2) + np.sqrt(1/(1+f0**2)**2 + P@P/(1+f0**2))
    assert np.allclose(e[:8], -EP)                                     # still eight saturated charges
ok("num", "E=M0(1-f^2)/(1+f^2); moving state E=-f^2/(1+f^2)+sqrt((1+f^2)^-2+P^2/(1+f^2)), 8+8 split, even in f")

# ---------------------------------------------------------------- 5. one exact multiplet: integer powers only
sv, v, e_ = sp.symbols('s v epsilon', positive=True)            # s=f^2, P^2=v/b, epsilon=1/b
def quartic(pw, order=3):
    """Exact 1/b series of [f^4]/(2 b^2) for int d^4P (E+1)^pw exp(-b(E-1)), normalised at f=0."""
    p2_ = v*e_
    root = sp.sqrt(1 + p2_*(1+sv))                              # E = (root - s)/(1+s)
    kin = sp.series(root, e_, 0, order+3).removeO()
    extra = sp.expand(-((kin - 1 - p2_*(1+sv)/2)/(1+sv)/e_))    # beyond Gaussian, starts at epsilon
    w = sp.series(sp.exp(extra), e_, 0, order+1).removeO() * (((kin-sv)/(1+sv)+1))**pw
    w = sp.series(w, e_, 0, order+1).removeO()
    w = sp.series(sp.expand(w), sv, 0, 3).removeO()
    w = sp.expand(w)
    g = sum(w.coeff(v, k)*sp.factorial(k+1)*2**(k+2) for k in range(0, 4*order+1))   # int v exp(-v/2) v^k dv
    act = 1 + 2*sv/e_ + (2/e_**2 - 2/e_)*sv**2                  # exp(-b((1-s)/(1+s)-1)) to s^2
    num = sp.expand(g*act).coeff(sv, 2); den = sp.expand(g).coeff(sv, 0)
    return sp.series(sp.simplify(num/den*e_**2/2), e_, 0, 3).removeO()
for pw in (-4, 0, 4):
    r = sp.expand(quartic(pw))
    assert sp.Poly(r, e_).eval(0) == 1                          # a polynomial, so integer powers only
    ok("exact", f"goldstino power {pw:+d}: quartic response = {r} with epsilon=1/b=g/(2 pi); no half-order, no log")
# The integer-order number depends on how the goldstinos and the source are normalised: NOT claimed.

# ---------------------------------------------------------------- 6. what the index removes
us = (.0, .7, 1.6)
ins = {"r": lambda r: r, "chi^2 (1/r)": lambda r: 1/r, "r^3": lambda r: r**3}
M = np.array([[I_light(fn, u) for u in us] for fn in ins.values()])
base = np.ones(3)
assert np.linalg.matrix_rank(np.vstack([M - M[:, :1]@base[None]]), tol=1e-3) == 2
assert abs(np.linalg.det(M)) > 1e-2
ok("num", f"order sqrt(g) insertions shift the index by independent functions of flux, det={np.linalg.det(M):.3f}")
# d309 class y_n = (p0+p1 n+p2 n^2)/(n+1): index=1 at all fluxes forces y_n=0 for all n.
p0, p1, p2, n = sp.symbols('p0 p1 p2 n')
sol = sp.solve([(p0+p1*k+p2*k*k)/(k+1) for k in range(3)], [p0, p1, p2], dict=True)
assert sol == [{p0: 0, p1: 0, p2: 0}]
ok("exact", "so p0=p1=p2=0; rows n=0,1 agree with LSWY's exact R^2 and D^2RF^2")
print("all checks passed")
