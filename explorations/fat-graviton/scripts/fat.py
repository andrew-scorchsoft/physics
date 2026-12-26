"""How big can a fat graviton be? Force: Newton times 1 - exp(-(0.914 r/L)^3) (hep-ph/0611223, eq. 17), which peaks at r = L.
This shape isn't a sum of Yukawa forces, so the change from Newton is turned into waves across the foil numerically."""
import csv, pathlib
import numpy as np, model as M, fit as F
from scipy.interpolate import CubicSpline, RectBivariateSpline
from scipy.optimize import brentq
from scipy.special import j0

FAR = 3.5                                                         # in units of L; the change is below 1e-14 beyond this
def pull(x): return 1 - np.exp(-(0.914 * x) ** 3)                 # fraction of Newton's force left at r = x L

def _kernel():
    """For size 1: v(k, z) = integral over r from z of r V(r) J0(k sqrt(r^2 - z^2)), V = the change in 1/r. Newton would give exp(-kz)/k."""
    x = np.linspace(np.log(.02), np.log(FAR), 40001); r = np.exp(x)
    g = CubicSpline(x, (pull(r) - 1) / r).antiderivative(); V = CubicSpline(r, g(x[-1]) - g(x))
    q = np.linspace(0, 60, 420); z = np.linspace(.12, FAR, 240); X, W = np.polynomial.legendre.leggauss(500); out = np.empty((len(q), len(z)))
    for j, h in enumerate(z):
        top = np.sqrt(FAR**2 - h * h); p = (X + 1) / 2 * top
        out[:, j] = j0(np.outer(q, p)) @ (W / 2 * top * p * V(np.minimum(np.hypot(p, h), FAR)))
    return RectBivariateSpline(q, z, out)
KERNEL = _kernel(); GX, GW = np.polynomial.legendre.leggauss(12)

def layers(L, s, tp, ta):
    """The kernel added up over the thickness of both foils, for each wave number in model.K."""
    a, b = min(tp, ta), max(tp, ta); e = np.array([0, a / 2, a, b, b + a / 2, a + b]); h = np.diff(e) / 2
    z = ((e[1:] + e[:-1])[:, None] / 2 + h[:, None] * GX).ravel(); w = (h[:, None] * GW).ravel() * np.minimum(np.minimum(z, a), a + b - z)
    u = (s + z) / L; ok = u < FAR
    return L * KERNEL(np.minimum(M.K * L, 60), u[ok]) @ w[ok] if ok.any() else np.zeros(len(M.K))

def added(L, s, eps, d=None):
    """Change in torque from Newton at each gap s. d: distance off centre (mm), exact for a sideways shift; None = centred."""
    out = np.empty((len(np.atleast_1d(s)), 3)); lost = 1 if d is None else j0(M.K * d) * j0(M.K * F.RA)
    for h, (N, m) in enumerate(M.HARM):
        g = M.geometry(m, N, eps) * M.K * M.W * lost
        out[:, h] = [layers(L, x, M.PAT[N]["tp"], M.PAT[N]["ta"]) @ g for x in np.atleast_1d(s)]
    return out

def change(L):
    """Function (gaps, edge cut) giving the added torque for all 95 runs."""
    near = F.GRID[F.GRID < FAR * L * 1.3]; tab = np.zeros((len(F.ERAS), 2, len(F.GRID), 3))
    base = [[layers(L, x, M.PAT[N]["tp"], M.PAT[N]["ta"]) for x in near] for N, _ in M.HARM]
    for h, (N, m) in enumerate(M.HARM):
        B = np.array(base[h]).reshape(len(near), -1 if len(near) else len(M.K)) * M.K * M.W * j0(M.K * F.RA)
        for i, d in enumerate(F.ERAS):
            for e, eps in enumerate((F.E0, F.E1)): tab[i, e, :len(near), h] = B @ (M.geometry(m, N, eps) * j0(M.K * d))
    sp = [[CubicSpline(F.LG, t[e]) for e in (0, 1)] for t in tab]; era = np.searchsorted(F.ERAS, F.R)
    def extra(s, eps):
        x = np.log(s); out = np.empty((len(s), 3))
        for i, (a, b) in enumerate(sp):
            k = era == i; A = a(x[k]); out[k] = A + (b(x[k]) - A) * (eps - F.E0) / (F.E1 - F.E0)
        return out
    return extra

if __name__ == "__main__":
    c0 = F.solve()[0]; chi = lambda L: F.solve(change(L))[0]
    Ls = np.array([5, 10, 20, 30, 40, 50, 55, 60, 65, 70, 75, 80, 85, 90, 95, 98, 105, 115, 130, 150, 175, 200]) / 1e3
    c = np.array([chi(L) for L in Ls]); i = c.argmin(); seen = c.min() < c0 - .01; best = c.min() if seen else c0; lo = Ls[i] if seen else .02
    print("case", F.CASE, f"Newton chi2 {c0:.2f}\nsize um : chi2 minus Newton"); print("  ".join(f"{L*1e3:.0f}:{v-c0:+.2f}" for L, v in zip(Ls, c)))
    print(f"best: {'Newton' if not seen else f'{Ls[i]*1e3:.0f} um'}")
    for rise in (2.71, 3.84, 6.17): print(f"  limit at rise {rise}: {brentq(lambda L: chi(L) - best - rise, max(lo, .03), .2, xtol=5e-5)*1e3:.1f} um")
    if F.CASE == "A":
        with open(pathlib.Path(__file__).parent.parent / "results/scan.csv", "w", newline="") as fh:
            w = csv.writer(fh); w.writerow(["size_um", "chi2_minus_newton"]); w.writerows([(round(L*1e3, 1), round(v - c0, 3)) for L, v in zip(Ls, c)])
