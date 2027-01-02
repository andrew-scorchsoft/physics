"""Checks for D431 MICRO-CURVATURE.md.  Run: python -B check_micro_curvature.py  (well under 2 min)

[exact]   symbolic / rational identity      [num] numerical check
[control] something that must fail or survive, and does
None of this constructs the dissolved boundary state or proves that the string vertices are polynomial.
"""
import itertools
from fractions import Fraction as Fr
import numpy as np, sympy as sp, mpmath as mp

def ok(tag, msg): print(f"[{tag}] {msg}")
mp.mp.dps = 30

# ---------------------------------------------------------------- 1. which vertices can be half order
# weights: g 4, r=wbar w -2, h=chi^2 +2.  Relative half order = weight 2.
# Genus bound: a surface with n mixed pairs carries g^k with k>=n-1 (disc k=n-1, annulus k=n ...).
# n=0 discs are flat in chi (isolated D(-1) translations), so k=-1 needs n>=1 and is then impossible.
allowed = [(k, n, m) for n in range(0, 12) for m in range(0, 12) for k in range(-1, 12)
           if 4*k - 2*n + 2*m == 2 and k >= n-1 and not (n == 0 and k == -1)]
assert set(allowed) == {(0, 0, 1), (1, 1, 0), (0, 1, 2), (1, 2, 1), (2, 3, 0)}
ok("exact", f"bosonic half-order monomials g^k r^n h^m: {allowed}; finite list from the genus bound")
# closed legs: two closed vertices on one surface cost a-1=1 whole power of g relative to two discs
assert all((a-1) >= 1 for a in range(2, 6))

# ---------------------------------------------------------------- 2. flux response and the three-number formula
# a=1, W^c flux source f=2u.  Insertion into  int r^2 exp(-r^2) sinh(2ur)/(2ur) dr.
u, r = sp.symbols('u r', positive=True)
def response(pw):
    num = sp.integrate(r**(1+pw)*sp.exp(-r**2)*sp.sinh(2*u*r), (r, 0, sp.oo))
    den = sp.integrate(r*sp.exp(-r**2)*sp.sinh(2*u*r), (r, 0, sp.oo))
    return sp.simplify(sp.expand((num/den).rewrite(sp.erf)))
def num_response(ins, uu):
    w = lambda x: x*mp.e**(-x*x)*mp.sinh(2*uu*x)
    pts = [0, max(uu-3, .5), uu+1, uu+4, uu+12]
    return mp.quad(lambda x: w(x)*ins(x), pts)/mp.quad(w, pts)
# large-u coefficients k3,k1,k-1 versus P(n)=p0+n p1+n^2 p2 in y_n=m_n P(n)/(n+1)
def taylor_y(pw, n): return sp.gamma(n+sp.Rational(3+pw, 2))/sp.gamma(n+sp.Rational(3, 2))
def P_of(pw):
    m = lambda n: taylor_y(1, n)
    vals = [sp.simplify(taylor_y(pw, n)/m(n)*(n+1)) for n in range(4)]
    n = sp.symbols('n'); pol = sp.Poly(sp.interpolate([(i, v) for i, v in enumerate(vals)], n), n)
    assert pol.degree() <= 2
    return [pol.coeff_monomial(n**i) for i in range(3)]
U = mp.mpf(9)
for pw in (-1, 1, 3):
    p0, p1, p2 = P_of(pw)
    k3, k1, km = p2, p1, p0 - p1/sp.Integer(2) + p2/sp.Integer(4)
    got = num_response(lambda x: x**pw, U)
    want = k3*U**3 + k1*U + km/U
    assert abs(got-mp.mpf(sp.N(want, 30))) < mp.mpf(10)**-18          # no further powers, only exp(-u^2)
    L = p0 - p1 + p2
    assert sp.simplify(p0 - (L + k1 - k3)) == 0
    ok("exact", f"r^{pw}: (p0,p1,p2)=({p0},{p1},{p2}), large flux k3={k3}, k1={k1}, k-1={km}, L={L}; rho0=L+k1-k3")
# general statement and the other rows
p = sp.symbols('p0:3'); k3_, k1_, L_ = p[2], p[1], p[0]-p[1]+p[2]
assert sp.expand(p[0] - (L_+k1_-k3_)) == 0
assert sp.expand(sum(p) - (L_+2*k1_)) == 0                                   # 2 rho_1
assert sp.expand(p[0]+2*p[1]+4*p[2] - (L_+3*k1_+3*k3_)) == 0                 # 3 c_half/m2
ok("exact", "rho0=L+k1-k3, 2 rho1=L+2k1, 3c_half/m2=L+3k1+3k3: three numbers, three separate regimes")
# L really is the fixed-separation number: insert into int r^(2n+5) exp(-r h)
for pw in (-1,):
    S = [sp.gamma(2*n+6+pw)/sp.gamma(2*n+6) for n in range(3)]               # coefficient of h^1
    p0, p1, p2 = P_of(pw)
    assert 3*(5*S[0]-7*S[1]+3*S[2]) == p0-p1+p2
ok("exact", "L = 3(5S0-7S1+3S2) from slopes at fixed separation, for the one visible radial class 1/r")

# ---------------------------------------------------------------- 3. absolute norm of the dissolved state
# SWY (2.6),(2.7),(2.11),(2.13),(2.18): C=pi^3 y, S=C(h xt^2/2 + g tt/2), g^2=4h, xt=(sqrt2/pi)x, tt=theta/(2 pi i), alpha'=1
y, h = sp.symbols('y h', positive=True); C = sp.pi**3*y; jx = sp.sqrt(2)/sp.pi; jth = 2*sp.pi
iso_ann = 2**-8*C**-4 * (C*h)**-5 * (C*h) * C**8*(4*h)**4                    # 10 x, ghosts, 16 theta
assert sp.simplify(iso_ann-1) == 0
iso = 2**-8*C**-4*(2*sp.pi)**-5 * C/(8*sp.pi) * sp.sqrt(4*sp.pi/C) * jx**10*jth**16
assert sp.simplify(iso - 2**6*sp.pi**-10*y**sp.Rational(-7, 2)) == 0
ok("exact", "isolated D(-1): SWY (2.13) measure 2^6 pi^-10 y^(-7/2) reproduced")
# Dissolved state: 4 x and 8 theta are its only zero modes; vanishing annulus fixes their weight.
norm4 = 1/((C*h)**-2 * C**4*(4*h)**2)
assert sp.simplify(norm4 - 1/(16*C**2)) == 0                                 # no regulator left
dissolved = norm4*(2*sp.pi)**-2*jx**4*jth**8
assert sp.simplify(dissolved - 16/(sp.pi**4*y**2)) == 0
# SWY light integral (2.26) at any constant flux, divided by exp(F^2/4a)
a = 1/(16*sp.pi**3*y)
light = sp.Rational(1, 4)*sp.pi**-14*y**sp.Rational(-7, 2) * sp.pi**3*sp.pi*(sp.pi/a)**sp.Rational(3, 2)
assert sp.simplify(light - dissolved) == 0
ok("exact", "dissolved state (annulus=0, tree norms only) = SWY light integral = 16/(pi^4 y^2), no free constant")
# wrong zero-mode content fails
bad = norm4*(2*sp.pi)**-2*jx**4*jth**8*C/(8*sp.pi)*sp.sqrt(4*sp.pi/C)        # with an unbroken U(1) ghost pair
assert sp.simplify(bad/dissolved-1) != 0
# same numbers from a D0 trace: x gives M/(2 pi beta), goldstinos kappa*M, kappa fixed by the isolated case
b = 2*sp.pi*y; kap = sp.Symbol('kappa', positive=True)
isoD0 = b**sp.Rational(9, 2)/(2*sp.pi)**sp.Rational(9, 2)*(kap*b)**-8/(4*sp.pi**2)
assert abs(float((isoD0/iso*(4*kap)**8).subs({kap: sp.Rational(3, 10), y: 2}))-1) < 1e-12 and sp.simplify(sp.diff(isoD0/iso, y)) == 0                                  # so kappa=1/4
def N(k): return sum(Fr(1, d)*Fr(1, (k//d)**2*d**2) for d in range(1, k+1) if k % d == 0)   # D0 charge k/d wound d times
assert sp.simplify((b/(2*sp.pi))**2*(b/4)**-4 - dissolved) == 0
for k in range(1, 30):
    assert N(k) == sum(Fr(1, d) for d in range(1, k+1) if k % d == 0)/k**2
ok("exact", "D0 form gives kappa=1/4 once and then 16 sigma_-1(k)/(pi^4 y^2 k^2) for k<30, one bound state per charge")

# ---------------------------------------------------------------- 4. tree norms at finite flux
# Supercharge algebra of D0 on a D4 with flux: {Q,Q} = E + P_i a_i + Z0 b + D2_ij a_i a_j G0 + D4 a_1234 b,
# with ten symmetric anticommuting 32x32 matrices a_1..a_9, b and G0 their (antisymmetric) product.
e1 = np.array([[0, 1], [1, 0]]); e2 = np.array([[0, 1], [-1, 0]]); e3 = np.diag([1, -1]); I = np.eye(2)
def K(*m):
    out = np.eye(1)
    for q in m: out = np.kron(out, q)
    return out
o7 = [K(e2, e1, I), K(e2, e3, I), K(I, e2, e1), K(I, e2, e3), K(e1, I, e2), K(e3, I, e2), K(e2, e2, e2)]
g8 = [K(e2, x) for x in o7] + [K(e1, np.eye(8))]; g8.append(K(e3, np.eye(8)))   # nine 16x16
al = [K(e1, x) for x in g8]; B0 = K(e3, np.eye(16))
for i, j in itertools.combinations_with_replacement(range(10), 2):
    q = al + [B0]; assert np.allclose(q[i]@q[j]+q[j]@q[i], 2*(i == j)*np.eye(32)) and np.allclose(q[i], q[i].T)
G0 = np.linalg.multi_dot(al+[B0]); assert np.allclose(G0.T, -G0) and np.allclose(G0@G0, -np.eye(32))
T2 = {c: al[c[0]]@al[c[1]]@G0 for c in ((0, 1), (2, 3))}; T4 = al[0]@al[1]@al[2]@al[3]@B0
def half_bps(f, s):
    """D4 with flux f, s f in the two planes; signs fixed by demanding a half-BPS state (square one)."""
    for s1, s2 in itertools.product((1, -1), repeat=2):
        m = (T4 + s1*f*T2[(0, 1)] + s2*f*T2[(2, 3)] + s*f*f*B0)/(1+f*f)
        if np.allclose(m@m, np.eye(32)): return m
def analyse(f, s, P):
    D = half_bps(f, s); assert D is not None
    w, v = np.linalg.eigh(D); V = v[:, np.isclose(w, -1)]                       # E4 + D4 = 0 : charges the D4 keeps
    assert V.shape[1] == 16
    return np.sort(np.linalg.eigvalsh(V.T@(B0 + sum(P[i]*al[i] for i in range(4)))@V))
f0 = .37; res = {s: analyse(f0, s, [0]*4) for s in (1, -1)}
m0 = (1-f0**2)/(1+f0**2)
sgn = [s for s in res if np.isclose(-res[s][0], m0)]
assert len(sgn) == 1; sgn = sgn[0]                                              # orientation that dissolves
Ms, mkin, gold = [], [], []
fl = np.array([.02, .05, .1, .2, .37, .6])
for f in fl:
    e0 = analyse(f, sgn, [0]*4); M = -e0[0]; pp = 1e-2
    eP = analyse(f, sgn, [pp*.6, 0, -pp*.8, 0]); E = -eP[0]
    assert np.allclose(eP[:8], eP[0])                                          # still eight saturated charges
    exact = -f*f/(1+f*f) + np.sqrt(1/(1+f*f)**2 + pp**2/(1+f*f))
    assert abs(E-exact) < 1e-12
    Ms.append(M); mkin.append(pp**2/2/(E-M)); gold.append((M+e0[-1])/2)
Ms, mkin, gold = map(np.array, (Ms, mkin, gold))
assert np.allclose(Ms, (1-fl**2)/(1+fl**2)) and np.allclose(mkin, 1, atol=1e-4) and np.allclose(gold, 1/(1+fl**2))
ok("num", "supercharge algebra at six fluxes: M=M0(1-f^2)/(1+f^2), kinetic mass M0, goldstino norm 2M0/(1+f^2)")
D1 = mkin**2*gold**-4
assert np.allclose(D1, (1+fl**2)**4, rtol=3e-4)
slope = np.polyfit(fl[:5], (gold[:5]**-4-1)/fl[:5], 3)[-1]
assert abs(slope) < 1e-2
ok("num", f"one-loop factor about the dissolved state = (1+f^2)^4; fitted |f| term {slope:.1e}, so k1=0")
ctrl = np.polyfit(fl[:5], ((1+.5*fl[:5])**2*gold[:5]**-4-1)/fl[:5], 3)[-1]
assert abs(ctrl-1) < 2e-2
ok("control", f"a kinetic mass M0(1+|f|/2) would have shown up as an |f| term {ctrl:.3f}")
# closed legs: bottom scalar one-point = derivative of the on-shell action; even
fs = sp.symbols('f', positive=True)
tot = (1+fs**2)**4*((1-fs**2)/(1+fs**2))**2
assert sp.series(tot, fs, 0, 6).removeO().coeff(fs, 1) == 0 and tot.subs(fs, -fs).equals(tot)
ok("exact", "two closed legs on the dissolved state keep the response even: total |f| and |f|^3/g terms absent")

# ---------------------------------------------------------------- 5. what the argument cannot see
# phi = sqrt(a) r exp(-a r^2): integer genus powers at fixed separation AND at fixed flux, yet half order at f=0
phi = lambda x: x*mp.e**(-x*x)
y0 = num_response(phi, mp.mpf('1e-6'))
tail = [num_response(phi, mp.mpf(q))*mp.e**(mp.mpf(q)**2/2) for q in (6, 8)]
assert abs(y0 - 1/(2*mp.sqrt(mp.pi))) < 1e-8
assert all(0 < t < 10 for t in tail)
k_est = num_response(phi, 9)*9
assert abs(k_est) < 1e-12
ok("control", f"phi=sqrt(a) r exp(-a r^2): zero to all powers at large flux, no slope at fixed separation, but rho0={mp.nstr(y0,6)}")
# it contains g^3 r^5, which would need a surface below disc order
assert (3, 5, 0) not in allowed and 3 < 5-1
ok("exact", "its g^3 r^5 term violates the genus bound k>=n-1, so polynomial string vertices exclude it")
print("all checks passed")
