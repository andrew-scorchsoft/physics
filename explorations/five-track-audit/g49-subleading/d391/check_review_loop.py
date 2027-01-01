"""Checks for D391 REVIEW-LOOP.md.  Run: python3 -B check_review_loop.py  (a few seconds)
Shares no code with check_one_over_y.py.  b=2 pi y, M0=1, p=E+1.
[exact] symbolic  [num] numerical  [count] power counting only, not a calculation of a coefficient.
"""
from fractions import Fraction as Fr
import numpy as np, sympy as sp, mpmath as mp
mp.mp.dps = 25
def ok(t, m): print(f"[{t}] {m}")
rng = np.random.default_rng(7)

# 1. Blind route: sew two delta^8(Q)/(2 T3) four-point amplitudes, sum over the 16-state KK multiplets ---------
def null(l, lt): return np.outer(l, lt)
def dot(A, B): return .5*(A[0, 0]*B[1, 1]+A[1, 1]*B[0, 0]-A[0, 1]*B[1, 0]-A[1, 0]*B[0, 1])
an = lambda p, q: p[0]*q[1]-p[1]*q[0]
cx = lambda: rng.normal(size=2)+1j*rng.normal(size=2)
la = [cx() for _ in range(4)]; lt = [cx(), cx()]
lt += list(np.linalg.solve(np.array([la[2], la[3]]).T, -sum(np.outer(la[i], lt[i]) for i in range(2))))
k = [null(la[i], lt[i]) for i in range(4)]
e = []
for i in range(4):                                    # legs 0,1 one helicity, legs 2,3 the other
    r = cx()
    e.append(np.sqrt(2)*np.outer(r, lt[i])/an(la[i], r) if i < 2 else np.sqrt(2)*np.outer(la[i], r)/an(lt[i], r))
basis = []
for a in range(2):
    for b_ in range(2): m = np.zeros((2, 2), complex); m[a, b_] = 1; basis.append(m)
eta = np.array([[dot(x, y) for y in basis] for x in basis]); vec = lambda A: A.reshape(4)
F = [np.outer(vec(k[i]), vec(e[i]))-np.outer(vec(e[i]), vec(k[i])) for i in range(4)]
Fm = [f@eta for f in F]; tr = lambda *o: np.trace(np.linalg.multi_dot([Fm[i] for i in o]))
t2 = lambda i, j: np.trace(Fm[i]@Fm[j])
# GSW/SWY convention: K = t8 (e k)^4 with t8 M^4 = 16 tr M^4-4 (tr M^2)^2 for M=(antisymmetric part)=F/2
t8 = 8*(tr(0, 1, 2, 3)+tr(0, 2, 1, 3)+tr(0, 1, 3, 2))-2*(t2(0, 1)*t2(2, 3)+t2(0, 2)*t2(1, 3)+t2(0, 3)*t2(1, 2))
K = t8/16
S = an(lt[0], lt[1])**2*an(la[2], la[3])**2
assert np.isclose(abs(S/K), 4)
T3 = 1/(8*mp.pi**3)                                   # M_pl=1: T3=y/((2pi)^3 alpha'^2)
c = 1/(2*T3)                                          # DBI: A = c S
assert mp.almosteq(4*c, 16*mp.pi**3)                  # SWY (5.3): 2^5 pi * pi^2/2, a check on K and T3
def kk(y):                                            # charge-one part of sum_{KK} int dT/T exp(-pi T|m+n tau|^2/y)
    f = lambda r: mp.exp(-r/2-mp.pi*y*(mp.exp(r)+mp.exp(-r)))
    return 2*mp.sqrt(y)*mp.quad(f, [-6, -2, -1, -.3, 0, .3, 1, 2, 6])   # n=d=+-1
for y in (1, 3, 7):
    assert mp.almosteq(kk(y)*mp.exp(2*mp.pi*y), 2, 1e-10)
F1 = 4*c**2*mp.mpf(1)/2/(16*mp.pi**2)*2               # S=4K, bubble symmetry factor 1/2, charge-one weight 2
assert mp.almosteq(F1, 4*mp.pi**4, 1e-12)
ok("num", "blind sewing: 1/(2T3) twice, symmetry 1/2, KK sum => 4 pi^4 e^(-2 pi y) with no 1/y; no fitted number")

# 2. What replaces the bubble if a same-time contact is present ------------------------------------------------
b = sp.symbols('b', positive=True)
Kh = {1: sp.Integer(1), 3: 1+1/b, 5: 1+3/b+3/b**2}   # K_{n/2} without sqrt(pi/2b) e^{-b}
ins = lambda a: Kh[abs(5-2*a)]
assert ins(2) == 1 and sp.expand(ins(1)-1-1/b) == 0 and sp.expand(ins(4)-1-1/b) == 0
ratio = sp.simplify((4*(b/2)*ins(1))/((b/2)**2*16/2))  # contact c U4 p^2 t against t^2 p^4/2 at t=b/2, p=2
assert sp.expand(ratio-1/b-1/b**2) == 0
ok("exact", "a contact c*f^4 (or c*h^2) adds c(1/b+1/b^2): 1/sqrt(b) if and only if c carries sqrt(b)")

# 3. Mass shell and the exact covariant integral at finite flux ------------------------------------------------
E, v = sp.symbols('E v', positive=True)
X = (E+1)*((E-1)+v*(E+1))                             # P^2 on shell, v=f^2
assert sp.simplify(X.subs(E, (1-v)/(1+v))) == 0
assert sp.expand(sp.diff(X**2, v, 2)-2*(E+1)**4) == 0
def Fv(vv, bb):
    M = (1-vv)/(1+vv)
    return mp.quad(lambda q: ((q+1)*((q-1)+vv*(q+1)))**2/(q+1)**4*mp.exp(-bb*q), [M, M+1/bb, M+5/bb, M+60/bb])
for bb, vv in ((4, .1), (9, .3)):
    d2 = mp.diff(lambda q: Fv(q, bb), vv, 2, h=mp.mpf('1e-5'))
    assert mp.almosteq(d2, 2*mp.exp(-bb*(1-vv)/mp.mpf(1+vv))/bb, 1e-5)
ok("num", "P^2+1-E^2=f^2(E+1)^2 and p^-4 inside the proper-time integral give d^2F/d(f^2)^2 = e^{-bM(f)} exactly")

# 4. The closed leg: h is the Kahler normal coordinate -----------------------------------------------------------
y0, dt, eps = sp.symbols('y0 dt eps')
h = sp.symbols('h'); sol = sp.solve(sp.Eq(sp.I*dt/(2*y0), h/(1+h)), h)[0]
cay = dt/(2*sp.I*y0+dt)                               # (tau-tau0)/(tau-bar tau0)
assert sp.simplify(sol+cay) == 0
ser = sp.series(eps/(1-eps), eps, 0, 3).removeO(); assert sp.expand(ser-eps-eps**2) == 0
ok("exact", "h=-(tau-tau0)/(tau-taubar0); using linear dtau instead adds h^2 contact c=1, i.e. 1+1/b in the R^2 row")

# 5. What the two exact rows can constrain -------------------------------------------------------------------------
s, xi, chh, chf, cff = names = sp.symbols('s xi c_hh c_hf c_ff')
rows = [s/2+chh, s/2+xi+chf/2, s/2+2*xi+cff]
A = sp.Matrix([[r.coeff(n) for n in names] for r in rows]); known = A[:2, :]
assert A.rank() == 3 and known.rank() == 2
assert any((A[2, :]*n)[0] != 0 for n in known.nullspace())
ok("exact", "R^2 and D^2RF^2 rows leave the D^4F^4 1/b or 1/sqrt(b) coefficient free (c_hh was missing from the table)")

# 6. Light D0-D4 integral: supersymmetric versus arbitrary string-size correction -----------------------------------
def light(eps_, susy, z):                             # |W|=w; radial map N=w(1+eps w); fermions supply det dN
    def f(w):
        if susy: N = w*(1+eps_*w); jac = N**2*(1+2*eps_*w); return jac*ang(N, z)
        return w**2*(1+eps_*w)*ang(w, z)
    return mp.quad(f, [0, 1, 3, 6, 14+z])/mp.sqrt(2*mp.pi)**3
ang = lambda N, z: 4*mp.pi*mp.exp(-(N*N+z*z)/2)*(mp.sinh(N*z)/(N*z) if N*z else 1)
for z in (0, mp.mpf('.8'), mp.mpf(2)):
    assert mp.almosteq(light(.05, True, z), 1, 1e-10)
bad = (light(.05, False, mp.mpf('1e-9'))-1)/.05
assert mp.almosteq(bad, 4/mp.sqrt(2*mp.pi), 1e-6)
ok("num", f"Nicolai-map deformation of order |W| keeps the count 1 for every flux; the bare insertion gives 1+{mp.nstr(bad,4)} eps")

# 7. Scales.  lengths as (power of l_s, power of y, power of R) with R=string-frame IIB radius ------------------------
V = lambda ls, y_, R=0: np.array([Fr(ls), Fr(y_), Fr(R)], dtype=object)
ls = V(1, 0); lE = V(1, Fr(-1, 4)); R = V(0, 0, 1); beta = 2*ls-R; gA = V(1, -1, -1); M0 = -gA-ls
assert all(beta+M0 == V(0, 1))                        # b ~ y
l11 = ls+gA*Fr(1, 3); E0 = gA*Fr(1, 3)-ls
lam = 4*(lE-R)
assert all(3*(beta+E0) == lam)                        # (beta E0)^3=(l_E/R)^4 -> 0 in flat space
assert all(2*(lE-ls) == V(0, Fr(-1, 2)))              # alpha' expansion of an Einstein-size object: y^-1/2
assert all(2*(l11-ls)-lam*Fr(1, 6) == V(0, Fr(-1, 2)))  # g_A^{2/3} times crossover (beta E0)^{-1/2}
ok("count", "(beta E0)^3=(l_E/R)^4; size^2/alpha'=y^-1/2; g_A^{2/3}(beta E0)^{-1/2}=y^-1/2, independent of R")
T4 = -5*ls-gA; kap2 = 8*ls+2*gA
ph = -T4-5*beta                                       # one neutral D4 photon line, 1/(T4 beta^5)
assert all(ph == -lam+V(0, -2)) or all(ph == 4*(R-lE)+V(0, -2))
bk = kap2+2*M0-6*beta                                 # bulk line between two points of the D0
assert all(bk == 6*(R-lE)+V(0, Fr(-3, 2)))
ex = kap2+M0+T4-2*beta                                # bulk line from the D0 to the D4 photon stress
assert all(ex == 2*(R-lE)+V(0, Fr(-1, 2)))
a0 = 2*lE-(4*lE-2*R)                                   # cutoff^2=l_E^2 over torus area ~ l_E^4/R^2 in Einstein units
assert all(a0 == 2*(R-lE))                            # no y: so 1/sqrt(a0 y) is then a true y^-1/2
ok("count", "extra neutral line: D4 photon (R/l_E)^4 y^-2 b^m, bulk (R/l_E)^6 y^-3/2 b^m or (R/l_E)^2 y^-1/2 b^m")

# 8. Neutral line on the collapsed theta face: finite part versus cutoff part ------------------------------------------
def line(y, a0, j):                                   # sqrt(y) int_0^1 dc c^j int_{a0}^inf db b^-5/2 e^{-pi y c^2/b}
    g = lambda c: c**j*(mp.pi*y*c*c)**mp.mpf(-1.5)*mp.gammainc(1.5, 0, mp.pi*y*c*c/a0) if c else mp.mpf(0)
    w = mp.sqrt(a0/y); return mp.sqrt(y)*mp.quad(g, [0, w, 3*w, 8*w, 1])
fin = -mp.gamma(1.5)/mp.pi**1.5                       # predicted y^-1 coefficient for j=1
for y, a0 in ((30, .1), (80, .1), (80, .3)):
    div = mp.mpf(1)/(2*mp.pi)*2/mp.sqrt(y*a0)         # odd power divergence: cutoff^-1/2 y^-1/2
    assert mp.almosteq(line(y, a0, 1)-div, fin/y, 1e-8)
c2 = lambda y: y*line(y, .1, 2)                       # even term: y^-1 log y, no half-power
assert abs((c2(160)-c2(80))/(c2(80)-c2(40))-1) < 1e-6
q = sp.symbols('q', positive=True)
assert sp.integrate(q**3*sp.exp(-q), (q, 0, sp.oo)) == 6  # bulk b^-5 kernel: sqrt(y)*(y)^-4 = y^-7/2, half-odd
ok("num", "D4 photon line: y^-1/2 appears only with the cutoff, as 1/sqrt(a0 y); finite part is y^-1 (or y^-1 log y)")
print("all checks passed")
