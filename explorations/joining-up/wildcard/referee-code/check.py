"""Referee's own checks of PROOF.md. Written from the formulas in the sources, not from scripts/verify.py.
Needs numpy, scipy, mpmath. Under a minute on one core."""
import numpy as np, mpmath as mp
from scipy.special import gammaincc, gamma, gammaln
from scipy.integrate import quad
bad = 0
def ck(name, cond, info=""):
    global bad
    bad += (not cond); print(("ok   " if cond else "BAD  ")+name, info)

# 1. E_{3/2} = sum' y^s/|m tau+n|^{2s}, by theta splitting (no Fourier series, no truncated tail).
#    Gamma(s) pi^-s E = 1/(s-1) - 1/s + sum' [ I(s) + I(1-s) ], unimodular form Q=|m tau+n|^2/y
G = np.arange(-9, 10); mm, nn = np.meshgrid(G, G); keep = (mm != 0) | (nn != 0); mm, nn = mm[keep], nn[keep]
def up(a, x):                       # upper incomplete gamma for a = 3/2 and a = -1/2
    if a > 0: return gammaincc(a, x)*gamma(a)
    return (up(a+1, x) - x**a*np.exp(-x))/a
def E(x, y, s=1.5):
    q = np.pi*((mm*x+nn)**2+(mm*y)**2)/y
    return np.pi**s/gamma(s)*(1/(s-1)-1/s+(up(s, q)*q**-s+up(1-s, q)*q**(s-1)).sum())
rho = E(.5, 3**.5/2)
ck("E_{3/2}(rho)/64 = 0.1389 (Table I of 2612.37743)", abs(rho/64-.1389) < 5e-5, rho/64)
m9 = min(n**(-3/7)*rho+2*np.pi**2/3*n**(4/7) for n in np.geomspace(.05, 50, 4000))/64
ck("9D minimum = 0.2418 (same table), minimising nu^(-3/7)E + 4zeta(2)nu^(4/7)", abs(m9-.2418) < 1e-4, m9)

# 2. Which operator does the nine-dimensional coefficient obey?
z3, f = 2*float(mp.zeta(3)), 2*np.pi**2/3
terms = [(-3/7, 3/2, "tree"), (-3/7, -1/2, "loop"), (4/7, 0, "11D loop")]
for a, b, nm in terms:
    print(f"     {nm:9s} metric Laplacian {1.75*a*a+b*(b-1):.5f}   operator (3.9) of 1001.2535 {1.75*a*a+.5*a+b*(b-1):.5f}")
ck("operator with the extra first-order term gives 6/7 on every piece", all(abs(1.75*a*a+.5*a+b*(b-1)-6/7) < 1e-12 for a, b, _ in terms))
ck("the true metric Laplacian does NOT have the string coefficient as an eigenfunction", len({round(1.75*a*a+b*(b-1), 9) for a, b, _ in terms}) > 1)

# 3. Algebra of Theorem 3 and the D=9 circle; rates
ck("(lam-Q)^2=Q has largest root 9/4 at lam=3/4", abs(max(np.roots([1, -2.5, 9/16]))-9/4) < 1e-12)
th = np.linspace(0, 2*np.pi, 400001); X = -1/14**.5+4/7**.5*np.cos(th); Y = 1/2**.5+4/7**.5*np.sin(th); w = Y >= 1/2**.5
R = np.hypot(X, Y)/6
ck("D=9: largest rate on the allowed arc = 1/sqrt7, reached at the tree term",
   abs(R[w].max()-7**-.5) < 1e-9 and abs(X[R.argmax()]/3.5**.5+3/7) < 1e-4 and abs(Y[R.argmax()]/2**.5-1.5) < 1e-4, R[w].max())
print(f"     smallest rate of a single extremal D=9 solution {R[w].min():.4f}; 1/sqrt(56) = {56**-.5:.4f}")
ck("1/sqrt72 = 1/sqrt((D-1)(D-2)) at D=10, the lower bound of 2306.16450", abs(2**.5/12-1/(9*8)**.5) < 1e-14)

# 4. Theorem 3 on random points away from the cusp, analytic-free finite differences of the theta form
rng = np.random.default_rng(11); worst = 0
for _ in range(400):
    x, y = rng.uniform(-.5, .5), np.exp(rng.uniform(-1.2, 1.2)); h = 1e-5
    g = y*np.hypot(E(x+h, y)-E(x-h, y), E(x, y+h)-E(x, y-h))/(2*h)/E(x, y); worst = max(worst, g)
ck("slope of log E below 3/2", worst < 1.5, worst)

# 5. Theorem 2 gives a point for each r. Is there ONE direction? Generic directions fail for SL(2,Z).
def red(x, y):
    while True:
        x -= round(x)
        if x*x+y*y >= 1-1e-15: return x, y
        x, y = -x/(x*x+y*y), y/(x*x+y*y)
gold = (5**.5-1)/2                              # end point with bounded continued fraction
v = []
for r in np.linspace(0, 22, 200): v.append(E(*red(gold, np.exp(-r))))   # vertical geodesic; exact to double precision here
ck("towards the golden ratio E stays bounded for ever: 'some direction' needs an argument", max(v) < 12, max(v))
# ... an extremal measure argument picks a good ray: E = int P^{3/2} dmu, E(r,w) >= c e^{3r/2} mu(arc e^{-r}).

# 6. Sum rule: forward cut of the D=10 and D=9 loops (B1-B3 of 2612.37743)
mp.mp.dps = 60
def B10(x, y):
    Q = (mp.log(-x)-mp.log(-y))**2+mp.pi**2
    return x*x*y*y/(2*(-x-y)**3)*Q+(x**3/(x+y)**2-3*x*x/(2*(x+y)))*mp.log(-x)+(y**3/(x+y)**2-3*y*y/(2*(x+y)))*mp.log(-y)-(x*x+y*y)/(4*(x+y))
def sq(z): return mp.sqrt(z)
def B9(x, y):
    L = mp.log((sq(-x-y)+sq(-x))*(sq(-x-y)+sq(-y))/sq(x*y))
    return 3*(x*y)**mp.mpf(1.5)/(-x-y)**mp.mpf(2.5)*L-(x*sq(-x)*(x+4*y)+y*sq(-y)*(4*x+y))/(x+y)**2
def loop(B, c, s, t):
    s = mp.mpc(s, mp.mpf(10)**-40); t = mp.mpf(t); u = -s-t
    return c*(B(s, t)+B(s, u)+B(u, t))
for D, B, c, p in ((10, B10, mp.pi**2/960, 1), (9, B9, mp.pi**3/768, mp.mpf(1)/2)):
    im = [mp.im(loop(B, c, s, -mp.mpf(10)**-9)) for s in (.25, 1, 4)]
    pw = [mp.log(im[i+1]/im[i])/mp.log(4) for i in range(2)]
    print(f"     D={D}: (2/pi) Im loop, forward, s=1: {mp.nstr(im[1]*2/mp.pi, 8)}, powers {mp.nstr(pw, 6)}; quoted in 2102.02847 for D=10: pi^2/576 = {mp.nstr(mp.pi**2/576, 8)}")
    ck(f"D={D}: forward loop cut positive, power {float(p)} > 0, so int ds Im f/s converges at s=0", im[1] > 0 and abs(pw[0]-p) < 1e-3)

# 7. Assumption 5 of Theorem 5 against string theory's own weak-coupling limit.
#    Units M_s: f = tree = G(-s)G(-t)G(-u)/(G(1+s)G(1+t)G(1+u)) = -(1/T^2) sum_n C(T,n)^2 [1/(s-n)+1/(u-n)], t=-T, u=T-s
mp.mp.dps = 40
def full(s, T): return -mp.gammaprod([-s, T, s-T], [1+s, 1-T, 1+T-s])
def coef(T, n): return mp.binomial(T, n)**2/T**2
print("     T=|t|/M_s^2   (part of the cut with 0<s'<|t|)/(graviton pole), smeared in s")
low = []
for T in (mp.mpf('0.5'), mp.mpf('2.5'), mp.mpf('10.5'), mp.mpf('40.5')):
    s = 20*T*(1+mp.mpc(0, .25)); u = T-s
    pole = -(1/s+1/u)/T**2
    L = -sum(coef(T, n)*(1/(s-n)+1/(u-n)) for n in range(1, int(mp.floor(T))+1))
    low.append(L/pole); print("    ", mp.nstr(T, 4), mp.nstr(L/pole, 6))
T, s = mp.mpf('2.5'), mp.mpc(7, 2); u = T-s        # test the pole expansion itself against the closed form
S = -(1/s+1/u)/T**2-mp.fsum(coef(T, n)*(1/(s-n)+1/(u-n)) for n in range(1, 3000))
ck("pole expansion = Virasoro-Shapiro closed form", abs(S/full(s, T)-1) < 1e-10, mp.nstr(S/full(s, T), 14))
ck("as M_s -> 0 at fixed delta the low cut cancels the pole: assumption 5 is false in string vacua", abs(low[-1]+1) < .05, mp.nstr(low[-1], 6))

# 8. Finite area: floor on E is the same as all c_i > 0. Gamma_0(2), cusps inf and 0.
def Einf(x, y): return (8*E(2*x, 2*y)/2**1.5-E(x, y))/7    # proportional to the Eisenstein series of cusp inf
Z = 2*float(mp.zeta(3))
r1 = [Einf(.3, y)/y**1.5 for y in (2, 4, 8)]; r0 = [Einf(*( (lambda t:(t.real, t.imag))(-1/complex(.3, y)))) for y in (2, 4, 8)]
ck("Gamma_0(2): cusp-inf series grows at inf, is positive and falls to 0 like y^(-1/2) at cusp 0",
   min(r0) > 0 and abs(r0[1]/r0[2]-2**.5) < .02, (r1, r0))
print("ALL OK" if not bad else f"{bad} BAD")
