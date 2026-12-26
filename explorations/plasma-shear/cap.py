"""Largest viscosity allowed by a lattice correlator if the plasma has no peak.

G(tau)/T^5 = int_0^inf dw/pi K(tau,w) rho(w),  K = cosh(w(1/2-tau))/sinh(w/2),
with T = 1 and eta = rho/w at w = 0. The no-peak condition is rho/w >= eta for all w.
A background floor, rho >= a * rho_LO for w >= Lam, is optional.
Two methods: a linear programme over all shapes, and a one-point bound done by quadrature.
The LP result can never exceed the one-point bound. Needs numpy and scipy.
"""
import csv
import numpy as np
from scipy.integrate import quad
from scipy.optimize import linprog

DA = 8
LO = DA / (160 * np.pi)                       # rho_LO = LO w^4 coth(w/4), one component T12
K = lambda t, w: np.exp(-w * t) * (1 + np.exp(-w * (1 - 2 * t))) / -np.expm1(-w)
rho_lo = lambda w: LO * w**4 / np.tanh(w / 4)


def g_norm(t):
    x = 1 - 2 * t
    f = quad(lambda s: s**4 * np.cosh(x * s)**2 / np.sinh(s)**2 if s > 1e-6 else s**2, 0, 200 / max(t, .1) / 10)[0]
    return 32 * DA / (5 * np.pi**2) * (f - np.pi**4 / 72)


def check_norm():
    """The free correlator is its continuum plus half the zero-frequency delta term."""
    delta = 0.5 * (2 * np.pi / 15)**2 * DA * 2
    for t in (0.2, 0.35, 0.5):
        cont = quad(lambda w: K(t, w) * rho_lo(w) / np.pi, 1e-9, 60 / t, limit=300)[0]
        assert abs(cont + delta - g_norm(t)) < 1e-5 * g_norm(t), (t, cont + delta, g_norm(t))


def cells(edges, n=8):
    x, wt = np.polynomial.legendre.leggauss(n)
    a, b = edges[:-1, None], edges[1:, None]
    return (a + b) / 2 + (b - a) / 2 * x, (b - a) / 2 * wt


def lp(data, nsig, floor, Lam, slack=0.0, grid=300, peakfree=True, ceil=None):
    """Max eta. rho/w is constant in each cell plus the floor shape above Lam.
    slack: common fractional normalisation error allowed on the data.
    ceil: optional upper limit on the background above Lam, as a multiple of rho_LO.
    peakfree means rho/w is nowhere below its zero-frequency value. Bumps elsewhere are allowed."""
    edges = np.concatenate([[1e-9], np.linspace(.15, 30, grid), np.geomspace(31, 150, 60)])
    if floor:
        edges = np.unique(np.concatenate([edges, [Lam]]))
    w, q = cells(edges)
    n = len(edges) - 1
    base = floor * rho_lo(w) / w * (w > Lam) if floor else 0 * w
    # rho/w = base + extra_i, extra_i >= 0, and rho/w >= eta at every quadrature node
    A, b, G0 = [], [], []
    for t, g, e in data:
        k = K(t, w) * w / np.pi * q
        row, b0 = k.sum(1), (k * base).sum()
        gn = g_norm(t)
        A.append(np.r_[row, 0]); b.append((g + nsig * e) * gn * (1 + slack) - b0)
        A.append(np.r_[-row, 0]); b.append(-(g - nsig * e) * gn * (1 - slack) + b0)
    if peakfree:
        low = base.min(1)
        for i in range(n):
            if low[i] < 40:
                r = np.zeros(n + 1); r[i], r[-1] = -1, 1
                A.append(r); b.append(low[i])
    else:
        r = np.zeros(n + 1); r[0], r[-1] = -1, 1
        A.append(r); b.append(0)
    c = np.zeros(n + 1); c[-1] = -1
    s = linprog(c, A_ub=np.array(A), b_ub=b, bounds=[(0, None) if ceil is None or edges[i] < Lam - 1e-9 else
                        (0, ((ceil - floor) * rho_lo(w[i]) / w[i]).min()) for i in range(n)] + [(0, None)], method="highs")
    return s.x[-1] if s.status == 0 else None


def one_point(data, nsig, floor, Lam):
    """eta * int K w/pi (below Lam) + int K max(eta w, floor)/pi <= G + n sigma, at each tau."""
    best = np.inf
    for t, g, e in data:
        top = (g + nsig * e) * g_norm(t)
        def total(eta):
            h = lambda w: K(t, w) / np.pi * max(eta * w, floor * rho_lo(w) if w > Lam else 0)
            return sum(quad(h, a, b, limit=200)[0] for a, b in ((1e-9, Lam or 5), (Lam or 5, 40), (40, 400)))
        lo, hi = 0, 60
        if total(0) > top:
            return None
        for _ in range(40):
            m = (lo + hi) / 2
            lo, hi = (m, hi) if total(m) < top else (lo, m)
        best = min(best, lo)
    return best


# s/T^3: 5.098 is quoted in 2211.08230. The rest are backed out of the two tables in 2601.14967.
S = {("2211.08230", 1.5): 5.098, ("2601.14967", 1.125): 3.71, ("2601.14967", 1.27): 4.40,
     ("2601.14967", 1.5): 4.87, ("2601.14967", 1.9): 5.19, ("2601.14967", 2.25): 5.33}

if __name__ == "__main__":
    check_norm()
    rows = {}
    for r in csv.DictReader(open("correlators.csv")):
        rows.setdefault((r["source"], float(r["T_over_Tc"])), []).append(
            (float(r["tauT"]), float(r["ratio"]), float(r["error"])))
    print("Caps on eta/s with no peak, every point within 2 error bars. 1/(4 pi) = 0.0796")
    cases = [(0, 0), (.7, 10), (.75, 10), (.8, 10), (.9, 10), (1., 10), (.9, 20), (.9, 2.146 * np.pi)]
    print("source, T/Tc     " + "".join(f"  {a:g}@{L:.3g}".ljust(16) for a, L in cases))
    for key, s in S.items():
        out = []
        for a, L in cases:
            x, y = lp(rows[key], 2, a, L), one_point(rows[key], 2, a, L)
            out.append(("none" if x is None else f"{x/s:.3f}") + "/" + ("none" if y is None else f"{y/s:.3f}"))
        print(key[0], str(key[1]).ljust(6), "".join(o.ljust(16) for o in out), flush=True)
