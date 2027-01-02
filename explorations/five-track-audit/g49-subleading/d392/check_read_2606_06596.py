"""Translate arXiv:2606.06596 into the units of Agmon's thesis, chapter 2.

Every formula marked [P] is from 2606.06596v1, [T] from the thesis.  Nothing is
imported from the other scripts here.  One process, a few seconds.
"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import mpmath as mp
import sympy as sp

mp.mp.dps = 20
pi = mp.pi

# ---------------------------------------------------------------- 1. units
# S is the number multiplying N A^(N-1) in [T](2.34); a single mark adds S/(128 pi)
# to C1(N).  Fix what C1 means by S-duality, without using any annulus.
y = sp.symbols("y", positive=True)
# E_{3/2}: sqrt(y) K_1(2 pi y) -> e^{-2 pi y}(1 + a/y), a = 3/(16 pi).  C1(4) = 3/256 [T](1.97)
a = (4*1 - 1)/(8*2*sp.pi)
unit = a/sp.Rational(3, 256)                      # relative correction = C1 * unit / y
assert sp.simplify(unit - 16/sp.pi) == 0
# check the unit on C1(6), from the weight-1 covariant derivative y*d_tau - i/2
C1 = lambda N: sp.Rational(3, 256) - sp.Rational((N-4)*(N-5), 64)
rel6 = a + (-sp.I/2 - sp.I/2)/(2*sp.pi*sp.I)
assert sp.simplify(rel6 - C1(6)*unit) == 0
# [P]: annulus/disc for the dilaton = g_s g, K_0 = g_s T, T = 2 pi y.  Half of the disc
# of delta-tau is dilaton, half axion, so a dilaton-only entry g adds (1/2) g K0/(2 pi y).
S_over_gK0 = sp.simplify(sp.Rational(1, 2)/(2*sp.pi)/(unit/(128*sp.pi)))
assert sp.simplify(S_over_gK0 - 2*sp.pi) == 0
print("S = 2 pi K0 g, from S-duality normalisation alone")
U = 2*pi

# ---------------------------------------------------------------- 2. the three ghost entries
L = mp.mpf(2000)
b0 = 1/(2*L)
tau_int = mp.quad(lambda b: (1-b*b)**2/(b*b*(1+b*b)), [b0, 10*b0, 100*b0, 1])
g_tau = tau_int/(2*pi)                                      # [P](6.40)
assert abs(g_tau - (L/pi - mp.mpf(1)/2)) < 1e-3              # [P](6.41)
assert abs(U*g_tau - (2*L - pi)) < 6e-3                      # [T](2.115)
# gauge angle: f' drops out between the two steps [P](6.83),(6.86); what is left is the
# integrand of [T](2.143)
half = mp.quad(lambda b: (1 + 1/b**2)/2, [b0, 10*b0, 1, 2*L])
assert abs(half - 2*L) < 1e-2
g_gauge = half/(2*pi)                                        # [P](6.88)
assert abs(U*g_gauge - 2*L) < 1e-2                           # no constant; [T](2.51) has +2 pi

# one massless state in the loop, on the exact curve [P](4.20),(6.23)
def curve(al, L):
    b0 = 1/(2*L); u = al**-2*(1 + 1/(4*L*L))**-2
    f0 = (4*L*L-3)/(8*L*L)*(1+b0**2)/(1-b0**2)
    f = lambda b: f0*(1-b*b)/(1+b*b)
    br = lambda b: 1 - b*b - 2*b*L*f(b)
    x2pi = lambda b: 2*mp.atan(b) - u*br(b)/(b*L*L)
    v = lambda b: u*(1+b*b)**2/(4*b*b*L*L)*(1 + u*br(b)**2/(2*b*b*L*L))
    return b0, x2pi, v
Lc, al = mp.mpf(300), mp.mpf(10)**4
b0c, X, V = curve(al, Lc)
pts = [1, mp.mpf(1)/10, mp.mpf(1)/50, b0c]
per_state = mp.quad(lambda b: mp.diff(V, b)/V(b)*mp.cot(X(b)), pts)/(2*pi)
assert abs(per_state - (Lc/pi - mp.mpf(1)/2)) < 1e-2
# -2 states, tau loop, gauge angle: [P](6.89)
tot = -2*(L/pi - mp.mpf(1)/2) + g_tau + g_gauge
assert abs(tot - mp.mpf(1)/2) < 1e-2
print("ghost share of S:  -2(2L-pi) + (2L-pi) + 2L = pi  <->  g = 1/(2 K0)")

# ---------------------------------------------------------------- 3. the Ramond wall
# [P](B.26) is the picture-changing segment for the NS spin structure.  The formula it is
# taken from holds for any spin structure: put theta_2 for theta_3.  Matter: one fermion
# pair in place of the Liouville exponential.  Not in the paper; this step is ours.
def th(k, z, v):
    return mp.jtheta(k, pi*z, mp.sqrt(v))
def dth1(v):
    return pi*mp.jtheta(1, 0, mp.sqrt(v), 1)
def eta12(v):
    return (dth1(v)/(2*pi))**4
def seg(k, up, uc, v):
    return th(k, up-uc, v)*th(1, up+uc, v)/(th(k, up+uc, v)*th(1, up-uc, v))
def matter(k, uc, v):
    return th(k, 2*uc, v)*dth1(v)/(th(k, 0, v)*th(1, 2*uc, v))/pi
def Z(k, v):
    s = {3: .5, 4: -.5, 2: -.5}[k]
    return s*th(k, 0, v)**4/eta12(v)

v = mp.mpf("1e-12"); w = mp.mpf("0.7"); uc = w/(2*pi); t = -mp.log(v)/(2*pi)
assert abs(Z(3, v) + Z(4, v) - 8) < 1e-5 and abs(Z(2, v) + 8) < 1e-5
def neck(k, uc, v, n=8):
    t = -mp.log(v)/(2*pi)
    return sum(seg(k, mp.mpf(j)/n + 1j*t/2, uc, v) for j in range(n))/n
assert abs(neck(2, uc, v)*matter(2, uc, v) - mp.cot(w)) < 1e-5
# small w: wall and bulk boundary have the same size for every spin structure, as needed for
# the cancellation [P](6.21)+(6.56); this fixes the sign
for k in (2, 3, 4):
    eps = mp.mpf("1e-4")
    assert abs(seg(k, .2+.1j, eps/(2*pi), mp.mpf("0.1"))*matter(k, eps/(2*pi), mp.mpf("0.1"))*eps-1) < 1e-2

def wall(al, L, n=8):
    """-(1/2pi) int dv/v Z_R <segment> along the curve [P](4.20); K0 g units"""
    b0, X, V = curve(al, L)
    fn = lambda b: mp.diff(V, b)/V(b)*mp.re(Z(2, V(b))*neck(2, X(b)/(2*pi), V(b), 4)
                                            * matter(2, X(b)/(2*pi), V(b)))
    return -mp.quad(fn, [1, mp.mpf(1)/5, mp.mpf(1)/30, b0], maxdegree=5)/(2*pi)
mp.mp.dps = 15
for l_ in (20, 60):
    l_ = mp.mpf(l_)
    got = U*wall(mp.mpf(3000), l_)
    exact = 8*(2*mp.cot(1/l_) - (pi - 2/l_))                # 8 int cot^2 between 1/L and pi-1/L
    print("L = %d: wall from [P](B.26) with theta_2: %.4f ; 16L-8pi = %.4f ; 8 int cot^2 = %.4f"
          % (l_, got, 16*l_-8*pi, exact))
    assert abs(got - (16*l_ - 8*pi)) < 20/l_
# a flat wall (constant v) has dv = 0 and would give nothing; no wall at all gives 0.

# ---------------------------------------------------------------- 4. scaling of the measure
# [P](3.2),(6.89): a prefactor g_s^nu gives g = nu/K0, so S = 2 pi nu.
assert U*mp.mpf(1)/2 == pi               # one ghost pair, nu = 1/2
assert U*mp.mpf(7)/2 == 7*pi             # nu = 7/2, dilaton half of 15 pi (l vertex)
# ---------------------------------------------------------------- 5. the xi^1 tadpole of D390
# [P](B.21), annulus with the OSG mode at 0 and the changer at u, theta_3 -> theta_k, against
# (1) of d390/UNEQUAL-WEIGHTS.md, one spin structure at a time.  The mode carries no matter.
mp.mp.dps = 25
def tad_P(k, u, v):
    E = th(1, u, v)/dth1(v)
    d3 = mp.diff(lambda x: mp.log(th(1, x, v)), u, 3)
    return Z(k, v)*th(k, 0, v)**2*E**2/th(k, u, v)**2*d3
def tad_D390(k, u, v):
    E = lambda x: th(1, x, v)/dth1(v)
    s = {3: 1, 4: -1, 2: -1}[k]
    return s*mp.mpf(1)/2*th(k, 0, v)**6/th(k, u, v)**2/eta12(v)*E(2*u)/E(u)**2
ratios = []
for k in (2, 3, 4):
    for u, vv in ((.13, .2), (.31, .05), (.22, .5)):
        u, vv = mp.mpf(u), mp.mpf(vv)
        ratios.append(tad_P(k, u, vv)/tad_D390(k, u, vv))
        assert abs(tad_P(k, -u, vv) + tad_P(k, u, vv)) < 1e-9*abs(tad_P(k, u, vv))   # odd in u
assert max(abs(r - 1) for r in ratios) < 1e-9
# the wall's linear term is the same function: that is how (B.24) cancels in (B.29)
for k in (2, 3, 4):
    u, vv = mp.mpf("0.21"), mp.mpf("0.15")
    lin = mp.diff(lambda x: seg(k, u, x, vv), 0)
    assert abs(lin*Z(k, vv)/tad_P(k, u, vv) - 1) < 1e-9
print("xi^1 tadpole: [P](B.21) = d390 density, each spin structure; odd in u; wall carries the same function")
print("all checks passed")
