"""Upper edge: how much blur do short-range force tests allow? Refit of the 2020 torsion balance (2002.11761) with the
rebuilt experiment in explorations/fat-graviton/scripts. Set THESIS and LEE_SRC as described there.

R(k) is what's left of Newton's pull between two POINT masses. If each body is blurred by g, then R = g^2.
Main method: sums over kz as well as the in-plane wave number, so any R(k) works, even a sharp cut.
Second method: fat.py's sum in ordinary space, straight from the force law (run with 'check'). 'plant' hides blur in fake data."""
import csv, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "../../../fat-graviton/scripts"))
import model as M, fit as F
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from scipy.special import erf, j0

NODES = np.concatenate([[0.004], np.geomspace(0.05, 260, 150)])        # in-plane wave numbers, 1/mm
KZ = np.concatenate([np.arange(0.0025, 40, .005), np.arange(40.01, 400, .02), np.arange(400.1, 3000, .2)])
WZ = np.gradient(KZ)
def thick(tp, ta):                                                     # both foils' thickness, as a complex factor of kz
    return (np.exp(1j*KZ*tp) - 1)*(np.exp(1j*KZ*ta) - 1)/(1j*KZ)**2*WZ*2/np.pi
E_S = np.exp(1j*np.outer(KZ, F.GRID)); TH = {N: thick(M.PAT[N]["tp"], M.PAT[N]["ta"]) for N in (120, 18)}
NOD2 = {}
def plane(R, N, near):
    """Change from Newton of the layered kernel, for each gap in GRID[near] and wave number in model.K."""
    q = np.sqrt(NODES[:, None]**2 + KZ**2)
    full = ((R(q)/q**2*TH[N]) @ E_S[:, near]).real                     # nodes x gaps
    tp, ta = M.PAT[N]["tp"], M.PAT[N]["ta"]; a = NODES[:, None]
    newton = np.exp(-a*F.GRID[near])*(1 - np.exp(-a*tp))*(1 - np.exp(-a*ta))/a**3
    return CubicSpline(np.log(NODES), (full - newton)*np.sqrt(a))(np.log(np.maximum(M.K, .004)))/np.sqrt(M.K)[:, None]

def change(R, reach):
    """Added torque for all runs, as fit.solve wants it. reach (mm): gaps beyond this get no change."""
    near = np.where(F.GRID < reach)[0]; tab = np.zeros((len(F.ERAS), 2, len(F.GRID), 3))
    for h, (N, m) in enumerate(M.HARM):
        B = (plane(R, N, near).T)*M.K*M.W*j0(M.K*F.RA)
        for i, d in enumerate(F.ERAS):
            for e, eps in enumerate((F.E0, F.E1)): tab[i, e][near, h] = B @ (M.geometry(m, N, eps)*j0(M.K*d))
    sp = [[CubicSpline(F.LG, t[e]) for e in (0, 1)] for t in tab]; era = np.searchsorted(F.ERAS, F.R)
    def extra(s, eps):
        x = np.log(s); out = np.empty((len(s), 3))
        for i, (a, b) in enumerate(sp):
            q = era == i; A = a(x[q]); out[q] = A + (b(x[q]) - A)*(eps - F.E0)/(F.E1 - F.E0)
        return out
    return extra

def ballft(x): return np.where(x < 1e-2, 1 - x*x/10, 3*(np.sin(x) - x*np.cos(x))/np.maximum(x, 1e-9)**3)
def parab(x): return np.where(x < .05, 1 - x*x/14, 15*((3 - x*x)*np.sin(x) - 3*x*np.cos(x))/np.maximum(x, 1e-9)**5)
SHAPES = {   # R(x = k l), reach in l, rms blur per body along one axis over l (None if R isn't g squared of a positive blur)
    "yukawa":  (lambda x: 1/(1 + x*x), 45, 1.0),
    "gauss":   (lambda x: np.exp(-x*x), 14, 1.0),
    "yukawa2": (lambda x: 1/(1 + x*x)**2, 45, 2**.5),
    "ball":    (lambda x: ballft(x)**2, 4, 5**-.5),            # each body blurred by a uniform ball of radius l
    "parab":   (lambda x: parab(x)**2, 4, 7**-.5),             # density 1 - r^2/l^2
    "sharp":   (lambda x: (x < 1)*1. + (x == 1)*.5, 1e9, None),
}
C0 = F.solve()[0]
def chi(name, l, sign=1):
    f, reach, _ = SHAPES[name]; e = change(lambda q: f(q*l), max(reach*l, .2))
    return F.solve(e)[0] - C0

def limit(name, rises=(3.84, 6.17), scan=None):
    ls = np.geomspace(.006, .25, 22) if scan is None else scan
    c = np.array([chi(name, l) for l in ls]); i = c.argmin(); best = min(c[i], 0); out = []
    for r in rises:
        j = next(j for j in range(i, len(ls)) if c[j] > best + r)
        out.append(brentq(lambda l: chi(name, l) - best - r, ls[j - 1], ls[j], xtol=1e-4)*1e3)
    return out, best, ls[i]*1e3

def check():
    """Second method: ordinary space (fat.py), for the Gaussian and for both Yukawa-type blurs."""
    import fat
    laws = {"gauss": (lambda x: erf(x/2) - x/np.sqrt(np.pi)*np.exp(-x*x/4), 11.),
            "yukawa": (lambda x: 1 - (1 + x)*np.exp(-x), 34.), "yukawa2": (lambda x: 1 - (1 + x + x*x/2)*np.exp(-x), 38.)}
    rows = []
    for name, (law, far) in laws.items():
        fat.pull, fat.FAR = law, far
        for l in (.02, .035):
            f, reach, _ = SHAPES[name]; near = np.array([8, 12, 16]); s = F.GRID[near]        # gaps of 52, 68 and 90 um
            for h, (N, m) in enumerate(M.HARM):
                a = plane(lambda q: f(q*l), N, near).T @ (M.geometry(m, N, .0002)*M.K*M.W)
                rows_ = []
                for x in s: rows_.append(direct_layers(fat, l, x, M.PAT[N]["tp"], M.PAT[N]["ta"]) @ (M.geometry(m, N, .0002)*M.K*M.W))
                rows.append((name, l*1e3, m, *(np.array(a)/np.array(rows_))))
    return rows

def direct_layers(fat, l, s, tp, ta):
    """Sum over ordinary space for one gap: potential change V(r) from the force law, then its plane-wave part."""
    x = np.linspace(np.log(.05), np.log(fat.FAR), 20001); r = np.exp(x)
    g = CubicSpline(x, (fat.pull(r) - 1)/r).antiderivative(); V = CubicSpline(r, g(x[-1]) - g(x))
    a, b = min(tp, ta), max(tp, ta); e = np.array([0, a/2, a, b, b + a/2, a + b]); hh = np.diff(e)/2
    z = ((e[1:] + e[:-1])[:, None]/2 + hh[:, None]*fat.GX).ravel(); w = (hh[:, None]*fat.GW).ravel()*np.minimum(np.minimum(z, a), a + b - z)
    X, W = np.polynomial.legendre.leggauss(400); out = np.zeros(len(NODES))
    for zz, ww in zip((s + z)/l, w):
        if zz >= fat.FAR: continue
        top = np.sqrt(fat.FAR**2 - zz**2); p = (X + 1)/2*top
        out += ww*l*(j0(np.outer(NODES*l, p)) @ (W/2*top*p*V(np.minimum(np.hypot(p, zz), fat.FAR))))
    return CubicSpline(np.log(NODES), out*np.sqrt(NODES))(np.log(np.maximum(M.K, .004)))/np.sqrt(M.K)

def plant(name, true, n, seed):
    """Fake data with a known blur (or none), with random noise and offsets. Returns the fitted l and the limit for each."""
    rng = np.random.default_rng(seed); f, reach, _ = SHAPES[name]; mk = lambda l: change(lambda q: f(q*l), max(reach*l, .2))
    ls = np.array([12, 18, 24, 28, 31, 34, 37, 40, 44, 49, 55, 65])/1e3*(1 if name == "gauss" else .75)
    ch = [mk(l) for l in ls]; add = mk(true) if true else None; out = []
    for _ in range(n):
        p = np.array([0, 1, .0002]) + rng.normal(size=3)*F.SIG; p[2] = max(p[2], -.0002)
        law = lambda s: p[1]*(F.NEWTON(s + p[0], p[2])*F.OFF_N + (add(s + p[0], p[2]) if true else 0))
        N = law(F.S + rng.normal(size=len(F.S))*F.dS) + rng.normal(size=F.D["N"].shape)*F.D["dN"]
        c0 = F.solve(N=N)[0]; c = np.array([F.solve(e, N=N)[0] for e in ch]); i = c.argmin(); hit = c[i] < c0
        i0, best = (i, c[i]) if hit else (0, c0)
        out.append((ls[i]*1e3 if hit else 0, c0 - c[i], np.interp(6.17, (c - best)[i0:], ls[i0:])*1e3))
    return np.array(out)

if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else "limits"
    if what == "check":
        for r in check(): print("%-8s l %3.0f um harmonic %3d  ratio of the two methods at three gaps: %.5f %.5f %.5f" % r)
    if what == "plant":
        for name, true in (("gauss", 0), ("gauss", .037), ("gauss", .045)):
            r = plant(name, true, 60, 11)
            print("%s planted %2.0f um: fitted, median %.0f um; preferred to Newton by more than 6.17 in %d%%; limit below the planted size in %d%%; median limit %.1f um" %
                  (name, true*1e3, np.median(r[:, 0]), 100*np.mean(r[:, 1] > 6.17), 100*np.mean(r[:, 2] < true*1e3), np.median(r[:, 2])), flush=True)
    if what == "limits":                                               # name shapes to do some; all six take about two minutes
        path = os.path.join(HERE, "../results/force.csv")
        rows = {r[0]: r for r in csv.reader(open(path))} if os.path.exists(path) else {}
        for n in (sys.argv[2:] or SHAPES):
            (a, b), best, at = limit(n); rms = SHAPES[n][2]
            rows[n] = [n, "%.1f" % a, "%.1f" % b, "%.2f" % best, "" if rms is None else "%.1f" % (rms*b)]
            print("%-8s limit on l: %.1f um (rise 3.84), %.1f um (rise 6.17); best chi2 change %.2f at %.0f um; rms blur per body at the weaker limit %s um" %
                  (n, a, b, best, at, rows[n][-1]), flush=True)
            with open(path, "w", newline="") as fh:
                w = csv.writer(fh); w.writerow(["shape of R(k l)", "limit_um_rise_3.84", "limit_um_rise_6.17", "best_chi2_change", "rms_blur_per_body_um_at_6.17"])
                w.writerows(rows[m] for m in SHAPES if m in rows)
