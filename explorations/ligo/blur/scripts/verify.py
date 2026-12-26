"""Checks every key number here a second way. Under a minute. The force-test part needs THESIS and LEE_SRC (see force.py)
and is skipped without them; its saved output is in ../results."""
import csv, json, os
import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize
from scipy.special import erf
import blur as B, tables as T
from cosmo import E, RH
import modes
bad = []
def ok(name, a, b, tol):
    good = abs(a/b - 1) < tol; bad.extend([] if good else [name])
    print("%-4s %-86s %.4g  %.4g" % ("ok" if good else "FAIL", name, a, b))
def yes(name, good): bad.extend([] if good else [name]); print("%-4s %s" % ("ok" if good else "FAIL", name))
g = lambda l: B.SHAPES["gauss"](B.k*l)
one = np.ones_like(B.k)

# 1. Sodium. Ordinary space: overlap of two blurred points a distance s apart, averaged over the flight
for l in (1e-6, 37e-6):
    over = quad(lambda y: 1 - np.exp(-(y*B.si.SMAX)**2/(4*l*l)), 0, 1, epsabs=0, epsrel=1e-10)[0]/(8*np.pi**1.5*l**3)
    ok("sodium least noise, %g um blur, sum over k against ordinary space" % (l*1e6), B.least_D("sodium", g(l), g(l), False), 2*B.KA*B.si.T*B.si.M**2*over/B.EPS, 2e-3)
ok("unblurred ball against the earlier code (classical/scripts)", B.least_D("sodium", one*(B.k < 1e11), one, False), B.si.floor(B.si.ball(R=B.bound.radius(B.si.M)), B.EPS), 5e-3)

# 2. Pathfinder. Ordinary space: a cube with every face blurred, no assumption of flatness in k
def cube(l, L=B.LPF_L):
    edge = np.linspace(-9*l, 9*l, 2001); x = np.unique(np.concatenate([edge - L/2, edge + L/2])); f = .5*(erf((x + L/2)/(l*2**.5)) - erf((x - L/2)/(l*2**.5)))
    rho = B.LPF_M/L**3; return rho**2*np.trapezoid(np.gradient(f, x)**2, x)*np.trapezoid(f*f, x)**2
for l in (1e-6, 37e-6, 1e-3):
    ok("Pathfinder least noise, %g um blur, sum over k against a cube in space" % (l*1e6), B.least_D("pathfinder", g(l), g(l), False), 8*B.hbar**2*B.KA*cube(l)/B.LPF_M**2/B.LPF_S, .07)
r = 1e-7; kap = lambda lam: lam*(4*np.pi*r*r)**1.5/(2*B.u**2)              # the collapse model, whose Pathfinder limit is published
ok("published collapse limit from Pathfinder, 3e-8 per s at 0.1 um (1606.04581)", 2.7e-29/(8*B.hbar**2*kap(1.)*cube(r)/B.LPF_M**2), 3e-8, .02)
D = B.least_D("xray", g(1e-6), g(1e-6)); ok("X-ray edge at LIGO's limit against classical claim 9", T.lower_edge(True), B.si.blur_from_xrays(B.D_LIGO), .02)

# 3. Wave energy. Mode by mode through the real expansion, each mode fed only while its noise is on
l = 1e-3; S = 4.                                                             # units H0 = 1, wavenumbers in 1/H0
def today(NL):
    """Energy today for a Gaussian noise cut-off L (Hubble lengths): sum over modes k of 4 D * integral a dt N(k/a), over 4."""
    a = np.exp(np.linspace(np.log(1e-5), 0, 4001)); dt = 1/E(a)
    x = np.geomspace(1e-4, 40, 1500)/NL
    m = np.array([np.trapezoid(a*dt*np.exp(-(q/a*NL)**2), np.log(a)) for q in x])
    return np.trapezoid(x**3*m, np.log(x))/(6*np.pi**2)                      # rho/rho_c0 for D = 1
a = np.exp(np.linspace(np.log(1e-5), 0, 4001)); dil = np.trapezoid(a**4/E(a), np.log(a))
L = 1e-3; ok("wave energy today, mode by mode, against q times the dilution integral", today(L), dil*3*np.sqrt(np.pi)/4/L**3/(18*np.pi**2), 1e-3)
y, x = modes.moments_lcdm(300., 1e4); ok("one mode's energy from its equation of motion (classical/scripts/modes.py)", y, x, .03)

# 4. The bound for any noise function: a blind numerical search over N(k) doesn't beat it, and gets there
R = g(37e-6); w = B.weight("pathfinder", False); knots = np.geomspace(3e2, 3e5, 25)
use = np.where((B.k > 50) & (B.k < 3e5))[0][::20]; K, sw = B.k[use], (w*R*R)[use]; I = lambda f: np.trapezoid(f*K, np.log(K))
def energy(v):
    N = np.exp(np.interp(np.log(K), np.log(knots), v)); return np.log(I(sw/N)/B.LPF_S*B.RH**3/(6*np.pi**2)*I(K**2*N))
s = minimize(energy, np.zeros(len(knots)), method="L-BFGS-B", options=dict(maxiter=400, maxfun=20000)); lb = B.least_q("pathfinder", R, False)
ok("least energy over N(k): numerical search against Cauchy-Schwarz", np.exp(s.fun), lb, .02)
rng = np.random.default_rng(3); yes("none of 300 random N(k) beats it", min(energy(rng.normal(size=len(knots)).cumsum()) for _ in range(300)) > np.log(lb*.99))
np.seterr(over="ignore"); yes("planted failure: noise cut off at twice the blur length costs infinite loss", not np.isfinite(T.B.integ(w*np.exp(np.minimum((B.k*37e-6)**2*2, 1e300)))))

# 4b. Which parts of the action make the loss for still matter? alpha T.T - beta (trace T)^2, split at a still wave number along z
eta = np.diag([-1., 1, 1, 1]); dot = lambda X, Y: np.trace(eta @ X @ eta @ Y.T); tr = lambda X: np.trace(eta @ X)
still = np.diag([1., 0, 0, 0]); scalar = np.diag([-1., 1, 1, 0])*tr(still)/3; rest = still - scalar    # -1,1,1,0: everything across the wave number
for al, be in ((1., .1), (1., -.7)):
    ok("loss for still matter, alpha - beta against 2 alpha/3 + (alpha - 3 beta)/3", al*dot(still, still) - be*tr(still)**2,
       al*dot(rest, rest) + al*dot(scalar, scalar) - be*tr(scalar)**2, 1e-12)
    ok("       its scalar share against (alpha - 3 beta)/3", al*dot(scalar, scalar) - be*tr(scalar)**2, (al - 3*be)/3, 1e-12)
plus, cross = np.diag([0., 1, -1, 0]), np.array([[0., 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0], [0, 0, 0, 0]])
yes("still matter has no overlap with either gravitational wave, so their noise isn't tied to its loss", dot(still, plus) == dot(still, cross) == 0)

# 5. The headline: every blur shape at once, from the saved optimum
s = json.load(open(os.path.join(T.OUT, "anyshape.json")))
for t in ("pathfinder", "sodium"):
    R = np.interp(np.log(B.k), np.log(s[t]["k_per_m"]), s[t]["R"], left=1., right=0.)
    ok("any shape, any noise, %s: energy recomputed from the saved R(k)" % t, B.least_q(t, R, False), s[t]["least_q"], .01)
    print("       over the most the expansion allows: 10^%.1f" % np.log10(s[t]["least_q"]/B.QB))
f = list(csv.reader(open(os.path.join(T.OUT, "force.csv"))))[1:]
for n, _, l, *_ in f:
    if n in B.SHAPES:
        q = [B.least_q(t, B.SHAPES[n](B.k*float(l)*1e-6), False)/B.QB for t in ("sodium", "pathfinder")]
        print("       %-8s at its own force limit, %s um: 10^%.1f (sodium), 10^%.1f (Pathfinder)" % (n, l, *np.log10(q)))
        yes("       and no better than the any-shape bound", min(q[0]/s["sodium"]["least_q"], q[1]/s["pathfinder"]["least_q"])*B.QB > .99)

# 6. Force test, if the published files are to hand
if os.environ.get("THESIS") and os.environ.get("LEE_SRC"):
    import force as Fo
    ok("Yukawa limit against fat-graviton/results/cross_check.txt (um)", Fo.limit("yukawa", scan=np.array([.01, .02, .025, .03, .04]))[0][1], 30.8, .01)
    c = np.array(Fo.check())[:, 3:].astype(float); yes("two ways to get the torque agree to 1 part in 5000 at the nearest gaps (worst %.1e)" % abs(c[:, :2] - 1).max(), abs(c[:, :2] - 1).max() < 2e-4)
print("\nFAILED: " + ", ".join(bad) if bad else "\nAll checks passed.")
