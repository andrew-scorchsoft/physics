"""WRONG FORMULA, kept as a record. This cubes the whole bracket. The paper cubes inside the exponential: see fat.py."""
import sys, csv, pathlib
import numpy as np, model as M, fit as F
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

# exp(-b r)/r^2 is the force of the average, over u from 0 to 1, of Yukawa forces with range u/b.
LAM = np.geomspace(0.0008, 0.6, 130)
Y = np.array([[M.torque("yukawa", l, F.GRID, e) for e in (F.E0, F.E1)] for l in LAM])     # range, edge, gap, harmonic
X, WX = np.polynomial.legendre.leggauss(60); U = (X + 1) / 2; WU = WX / 2

def change(L, shape=M.SHAPE, c=0.914):
    """Added torque (negative) for size L, with the off-centre loss applied to each Yukawa piece."""
    lam = np.concatenate([U * L / (c * n) for n, _ in shape]); w = np.concatenate([WU * k for _, k in shape])
    keep = lam > LAM[0]; lam, w = lam[keep], w[keep]              # shorter ranges give nothing at these gaps
    y = CubicSpline(np.log(LAM), Y)(np.log(lam))                  # piece, edge, gap, harmonic
    tab = []
    for r in F.ERAS:
        f = np.array([F.off(np.full(len(F.GRID), r), F.GRID, l) for l in lam])
        tab.append(np.einsum("i,iegh,igh->egh", w, y, f))
    sp = [[CubicSpline(F.LG, t[e]) for e in (0, 1)] for t in tab]
    era = np.searchsorted(F.ERAS, F.R)
    def extra(s, eps):
        x = np.log(s); out = np.empty((len(s), 3))
        for i, (a, b) in enumerate(sp):
            k = era == i; A = a(x[k]); out[k] = A + (b(x[k]) - A) * (eps - F.E0) / (F.E1 - F.E0)
        return out
    return extra

def limit(chi, best, rise, lo, hi=.15):
    f = lambda L: chi(L) - best - rise
    return brentq(f, lo, hi, xtol=1e-5)

if __name__ == "__main__":
    c0 = F.solve()[0]; chi = lambda L: F.solve(change(L))[0]
    Ls = np.array([5, 8, 10, 12, 15, 18, 20, 23, 26, 30, 35, 40, 45, 50, 55, 60, 70, 80, 98, 120, 150]) / 1e3
    c = np.array([chi(L) for L in Ls]); i = c.argmin()
    print("case", F.CASE, f"Newton chi2 {c0:.2f}")
    print("size um : chi2 minus Newton"); print("  ".join(f"{L*1e3:.0f}:{v-c0:+.2f}" for L, v in zip(Ls, c)))
    best = min(c0, c.min()); lo = Ls[i] if c.min() < c0 else .005
    print(f"best: {'Newton' if c0 <= c.min() else f'{Ls[i]*1e3:.0f} um'}")
    for rise in (2.71, 3.84, 6.17): print(f"  limit at rise {rise}: {limit(chi, best, rise, lo)*1e3:.1f} um")
    x, p, V = F.solve(change(limit(chi, best, 6.17, lo))); print("offsets at the limit: shift %+.1f um, scale %.4f, edge %.2f um" % (p[0]*1e3, p[1], p[2]*1e3))
    if F.CASE == "A":
        with open(pathlib.Path(__file__).parent.parent / "results/wrong-shape/scan.csv", "w", newline="") as fh:
            w = csv.writer(fh); w.writerow(["size_um", "chi2_minus_newton"]); w.writerows([(round(L*1e3, 1), round(v - c0, 3)) for L, v in zip(Ls, c)])
