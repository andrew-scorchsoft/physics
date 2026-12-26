"""NUMERICAL (floating point) companion: second method for the certified cases, and design curves.

Everything is a sum over lateral waves q, a different route from the closed block formula in boxes.py.
"""
import numpy as np
from scipy.special import erf, j0, j1

R2 = 2**0.5
k = np.concatenate([np.linspace(1e-5, 3, 1500, endpoint=False), np.linspace(3, 60, 5000, endpoint=False),
                    np.linspace(60, 600, 20000)])


def integ(y):
    return np.trapezoid(y, k)


def discs(t, g, a, R0=0.0):
    """Discs of radius 1, thickness t, clear gap g, shifted sideways by a. a=inf allowed."""
    x = k * t
    selfz = 2 * (x - 1 + np.exp(-x)) / x**2 if t else 1
    crossz = ((1 - np.exp(-x)) / x) ** 2 * np.exp(-k * g) if t else np.exp(-k * g)
    s = (2 * j1(k) / k) ** 2 * (1 - (j0(k * a) if np.isfinite(a) else 0))
    return integ(s * selfz) / integ(s * crossz)


def spire(sides, step, a, gap, flip=True):
    """Second method for facing_spires: polar grid in the lateral wave vector."""
    th = (np.arange(48) + 0.5) * np.pi / 4 / 48
    q = np.concatenate([np.linspace(1e-4, 4, 1200, endpoint=False), np.linspace(4, 80, 4000, endpoint=False),
                        np.linspace(80, 1500, 9000)])
    E = X = 0
    s = np.concatenate([[0], sides, [0]])
    slab = 2 * (q * a - 1 + np.exp(-q * a)) / (q * a) ** 2
    edge = (1 - np.exp(-q * a)) / (q * a)
    for c, sn in zip(np.cos(th), np.sin(th)):
        F = lambda L: L * L * np.sinc(q * c * L / 2 / np.pi) * np.sinc(q * sn * L / 2 / np.pi)
        m = [F(s[i + 1]) - F(s[i]) for i in range(len(s) - 1)]
        P, e = 0 * q, 0 * q
        for i in range(len(m) - 1, -1, -1):
            # neighbours are `step` apart; exp(q a) edge^2 turns point sheets into slabs of thickness a
            e += m[i] ** 2 * slab + 2 * m[i] * P * edge**2 * np.exp(q * np.minimum(a, 700 / q))
            if i:
                P = (P + m[i]) * np.exp(-q * step)
        U = (m[0] + P) * edge
        E += np.trapezoid(e, q)
        X += np.trapezoid(U * U * np.exp(-q * gap), q)
    return E / X


def cone(H, gap, N=100):
    """Two solid round cones, base radius 1, height H, base to base, tiny shift along the axis."""
    e = np.linspace(0, H, N + 1)
    r = np.concatenate([1 - (e[:-1] + e[1:]) / 2 / H, [0]])
    D = lambda x: 2 * np.pi * x * j1(k * x) / k
    m, z = [D(r[0])] + [D(r[i + 1]) - D(r[i]) for i in range(N)], e
    P, E = 0 * k, 0 * k
    for i in range(N, -1, -1):
        E += m[i] ** 2 + 2 * m[i] * P
        if i:
            P = (P + m[i]) * np.exp(-k * (z[i] - z[i - 1]))
    U = m[0] + P
    return integ(E) / integ(U * U * np.exp(-k * gap))


def crossing(fn, lo, hi):
    for _ in range(40):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if fn(mid) < R2 else (lo, mid)
    return lo


if __name__ == "__main__":
    print("second method: discs", round(discs(.1, .1, 1), 5), "(certified 1.3732)")
    N = 8
    sides = np.round(2 * (1 - np.arange(N) / N) ** 0.5, 3)
    print("second method: spires", round(spire(sides, 5, .02, .02), 5), "(certified 1.30643)")
    print("\nDiscs, sideways: largest gap = thickness (in radii) that still entangles")
    for a in (0.1, 0.25, 0.5, 1, 2, 5, np.inf):
        print(f"  shift {a}: {crossing(lambda t: discs(t, t, a), 1e-3, 1):.3f}")
    print("Zero thickness, shift 1: largest gap", round(crossing(lambda g: discs(0, g, 1), 1e-3, 1), 3))
    print("Nearly touching, shift 1: largest thickness", round(crossing(lambda t: discs(t, 1e-6, 1), 1e-3, 2), 3))
    print("\nCones base to base, shift along the axis: G by height/radius, distance between mean faces 0.02 radii")
    print("  ", {H: round(cone(H, .02), 3) for H in (1, 2, 4, 8, 10, 12, 16, 32)})
    x = np.linspace(1e-4, 20, 200001)
    print("\nDeepest negative eigenvalue of the partial transpose from |++> (quantum gravity alone: -0.5)")
    for G in (1, 1.182, 1.30643, 1.33428, 1.37318):
        l = .25 * (1 - np.exp(-G*x) * np.cosh(x) - np.sqrt(np.exp(-2*G*x) * np.sinh(x)**2
                   + 4 * np.exp(-G*x) * np.sin(x/2)**2))
        print(f"  G={G}: {l.min():.4f} at x={x[l.argmin()]:.2f}")
    print("\nGaussian smearing R0: force between small spheres at the plate centre distance d, relative to Newton")
    for u in (20, 10):
        print(f"  d = {u} R0: 1 - F/F_N =", 1 - (erf(u / 2) - u / np.pi**.5 * np.exp(-u * u / 4)))

    # Thin striped plates (bars of width duty*period), touching at closest approach, shifted at an angle.
    n = np.arange(1, 20001)

    def stripes(s, phi, duty):
        w, c, e = np.sinc(n * duty) ** 2 / n, np.cos(n * phi), np.exp(-n * s)
        return (s / 2 + np.sum(w * (1 - c * e))) / np.sum(w * (0.5 * (1 + e * e) - c * e))
    from scipy.optimize import minimize_scalar
    best = (99,)
    for duty in (0.01, 0.03, 0.05, 0.1, 0.2, 0.3):
        for phi in np.geomspace(0.06, np.pi, 40):
            s = crossing(lambda s: stripes(s, phi, duty), 1e-4, 1)
            if s > 2e-4:
                best = min(best, (phi / s, duty, phi, s))
    print("\nStriped plates: smallest entangling angle found", round(np.degrees(np.arctan(best[0])), 2), "degrees, at", best[1:])
    print("Discs, nearly touching, huge shift: largest thickness", round(crossing(lambda t: discs(t, 1e-6, np.inf), 1e-3, 3), 3))

    # Two equal uniform spheres of radius 1, any two shifts, every branch of one clear of every branch of the other.
    # Al-Jiddah (Zenodo 25304596), theorem 6.5, proves G > 2. This random search only checks that it is not violated.
    F = lambda u: np.where(u < 2, 1.2 - u*u/2 + 3*u**3/16 - u**5/160, 1 / np.maximum(u, 1e-9))
    rng = np.random.default_rng(5)
    unit = lambda n: (lambda v: v / np.linalg.norm(v, axis=1)[:, None])(rng.normal(size=(n, 3)))
    n, low = 400000, 9.0
    for parallel in (False, True):      # nearly parallel, long shifts of touching spheres are the worst case
        d = np.array([0, 0, 1.0]) * (2 + rng.exponential(0.3, n) * (rng.random(n) < 0.7))[:, None]
        l1, l2 = (10 ** rng.uniform(-1.5, 3, n) for _ in "ab")
        a, b = unit(n) * l1[:, None], unit(n) * l2[:, None]
        if parallel:
            b = a + unit(n) * 10 ** rng.uniform(-3, 0.5, n)[:, None]
            l2 = np.linalg.norm(b, axis=1)
        r = [np.linalg.norm(v, axis=1) for v in (d, d + b, d - a, d + b - a)]
        ok = np.min(r, axis=0) >= 2
        E1, E2 = 2 * (F(0 * l1) - F(l1)), 2 * (F(0 * l1) - F(l2))
        X = abs(F(r[0]) - F(r[1]) - F(r[2]) + F(r[3]))
        low = min(low, (np.sqrt(E1 * E2) / np.maximum(X, 1e-300))[ok].min())
    print("Spheres, 800,000 random pairs of shifts: smallest G", round(low, 4), "(published bound: G > 2)")
