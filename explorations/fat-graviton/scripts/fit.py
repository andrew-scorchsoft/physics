"""Refit the 2020 torsion-balance data. Fitted offsets: gap shift, scale, edge cut, each held by its measured error."""
import os
import numpy as np, model as M, data
from scipy.interpolate import CubicSpline
from scipy.optimize import least_squares, brentq
# The table's gaps are 4.08 um (sd 0.04) smaller than the same points in the paper's figure 5. The likeliest reading: the
# table allows 10 um for foil and glue, and the figure uses the fitted 14.1. "case B": the figure uses the measured 13.1.
CASE = os.environ.get("CASE", "A"); TABLE = 0.0041 - (0.001 if CASE == "A" else 0)   # table gap -> measured gap
D = data.load(); S = D["s"] / 1e3 + TABLE; dS = D["ds"] / 1e3
GRID = np.geomspace(0.03, 3.6, 70); LG = np.log(GRID)
E0, E1 = 0.0002, 0.0012                                    # two edge-cut values, linear in between
# off-centre correction, thesis table 2.1; order 120, 18, 54
C = np.array([[.376, 5.046, .824, -1.216, -.212, -6.207, -7.860], [.961, 3.579, .979, -4.715, -.420, -3.080, -4.299],
              [.722, 2.717, .324, -2.862, -.428, -3.626, -7.469]]).T
RA = 0.0075

def off(r, s, lam=None):
    """Loss of torque when the pendulum hangs r mm off centre."""
    s = np.asarray(s)[:, None]; y = s if lam is None else (1 - np.exp(C[6] * lam)) * s + C[4] * np.exp(C[5] * lam)
    f = C[1] + C[2] * np.exp(C[3] * y); hi, lo = np.maximum(r, RA)[:, None], np.minimum(r, RA)[:, None]
    return C[0] + (1 - C[0]) * np.cos(f * hi) * (1 - (f * lo) ** 2 / 4)

class Template:
    """Torque against gap for one force law, splined, for two edge cuts."""
    def __init__(self, kind, size=0): self.a, self.b = (CubicSpline(LG, M.torque(kind, size, GRID, e)) for e in (E0, E1))
    def __call__(self, s, eps): x = np.log(s); a = self.a(x); return a + (self.b(x) - a) * (eps - E0) / (E1 - E0)

NEWTON = Template("newton")

def offsets():
    """How far off centre each run was, from the published 120-omega curve, whose shape carries that correction."""
    s, n = data.published_curves()[0]
    s18, n18 = data.published_curves()[1]
    q = (0.0 if CASE == "A" else 0.001, 1.0)             # figure gap -> fitted gap
    k = s18 < 1; q = (q[0], np.mean(n18[k] / (NEWTON(s18 + q[0], .0004)[:, 1] * off(np.full(len(s18), .045), s18)[:, 1])[k]))
    ratio = n / (q[1] * NEWTON(s + q[0], .0004)[:, 0])
    # The ratio is constant within four stretches of runs, which match the re-centrings the thesis describes (section 5.8).
    # Read each value from figure points that hold a single stretch, then apply it to every run in that stretch.
    era = np.digitize(D["run"], [6500, 6722, 6795]); tab = D["s"] / 1e3 + .0041; rr = np.zeros(4)
    for i in range(4):
        pts = [j for j in range(len(s)) if .075 < s[j] < .8 and set(era[np.abs(tab - s[j]) < .0016]) == {i}]
        rr[i] = np.median([brentq(lambda r: off(np.array([r]), s[j:j+1])[0, 0] - ratio[j], RA, .3) for j in pts])
    return rr[era], q, rr

R, CURVE_Q, ERAS = offsets()
OFF_N = off(R, S)
SIG = np.array([.0014, .0047, .0004])                     # measured errors: gap, scale, edge cut (mm, -, mm)

def solve(extra=None, x0=(0, 1, .0004), prior=(0, 1, .0002), free=False, N=None):
    """extra: None or function(s, eps) giving added torque already corrected for being off centre.
    free=True fits its strength too. Returns chi2, parameters, covariance."""
    N = D["N"] if N is None else N; sig = SIG
    def model(p):
        t = NEWTON(S + p[0], p[2]) * OFF_N
        if extra is not None: t = t + (p[3] if free else 1) * extra(S + p[0], p[2])
        return p[1] * t
    def res(z):
        p = np.append(np.array(prior) + z[:3] * sig, z[3:]); m = model(p); h = p.copy(); h[0] += 1e-4
        e = np.sqrt(D["dN"] ** 2 + (dS[:, None] * (model(h) - m) / 1e-4) ** 2)
        return np.concatenate([((N - m) / e).ravel(), z[:3]])
    top = np.array([12., 12, 12] + ([np.inf] if free else []))        # stops the search trying impossible gaps
    o = least_squares(res, [0, 0, 0] + ([0.] if free else []), x_scale="jac", bounds=(-top, top))
    return 2 * o.cost, np.append(np.array(prior) + o.x[:3] * sig, o.x[3:]), np.linalg.inv(o.jac.T @ o.jac)

def yukawa(lam):
    t = Template("yukawa", lam); f = off(R, S, lam); return lambda s, e: t(s, e) * f

if __name__ == "__main__":
    print("case", CASE, "- off-centre distance in the four stretches of runs, um:", (ERAS*1e3).round(0))
    c, p, V = solve(); print(f"Newton: chi2 {c:.2f} (thesis 274.99); shift {p[0]*1e3:+.1f} um (+1.0), scale {p[1]:.4f} (0.998), edge {p[2]*1e3:.2f} um (0.4)")
    tab = data.yukawa_table(); print("range_um  ours             thesis            pull  error ratio  chi2 (thesis)")
    for row in tab:
        if row[0] in (.01, .014, .02, .028, .04, .056, .079, .1, .14, .2, .4, 1.0):
            c, p, V = solve(yukawa(row[0]), free=True); e = np.sqrt(V[3, 3])
            print(f"{row[0]*1e3:7.0f}  {p[3]:9.4g} +- {e:8.3g}  {row[1]:9.4g} +- {row[2]:8.3g}  {(p[3]-row[1])/row[2]:+.2f}  {e/row[2]:.2f}  {c:.2f} ({row[6]:.2f})")
