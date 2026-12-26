"""Torque between the two patterned platinum foils, for Newton, Yukawa and fat-graviton gravity.

Lengths in mm, masses in mg, torques in fN m. Derivation: thesis chapter 2, redone from scratch.
1/r -> sum over m of exp(i m dphi) * integral dk k Jm(kr) Jm(kr') exp(-a|z|)/a, a = sqrt(k^2 + 1/range^2).
"""
import numpy as np
from scipy.special import jv
from scipy.interpolate import CubicSpline
G = 6.6743e-11
RHO_GLUE = 1.162                                    # mg/mm^3, table 11.3
# hole patterns: pendulum is foil 2, attractor is foil 4 (tables 4.1 to 4.5, 11.3)
PAT = {120: dict(tp=.05433, ta=.09858, mp=657.49, ma=1198.56, rp=(13.0032, 22.9971), ra=(13.0046, 22.9980), bp=1.4915, ba=1.4895),
       18: dict(tp=.05413, ta=.09862, mp=224.02, ma=409.55, rp=(23.5052, 25.9983), ra=(23.5062, 25.9997), bp=9.9809, ba=9.9837)}
HARM = [(120, 120), (18, 18), (18, 54)]              # (pattern, harmonic m), in the order of the data table
K = np.concatenate([np.arange(0.005, 60, 0.01), np.arange(60.01, 260, 0.02)])
W = np.gradient(K)


_F = {}
def radial(m, r0, r1):
    """Integral of r Jm(kr) dr = [F(k r1) - F(k r0)] / k^2, with F(x) the integral of t Jm(t), tabulated once."""
    if m not in _F:
        x = np.linspace(0, K[-1] * 26.1, 200001)
        _F[m] = CubicSpline(x, x * jv(m, x)).antiderivative()
    return (_F[m](K * r1) - _F[m](K * r0)) / K**2

_cache = {}
def geometry(m, N, eps):
    """Everything that doesn't depend on the gap or the force law. eps (mm) widens every cut edge."""
    p = PAT[N]
    if m not in _cache:
        _cache[m] = {q: (radial(m, *p[q]), jv(m, K * p[q][1]) * p[q][1], jv(m, K * p[q][0]) * p[q][0]) for q in ("rp", "ra")}
    g = 1.0
    for side, t, mass, b in (("rp", p["tp"], p["mp"], p["bp"]), ("ra", p["ta"], p["ma"], p["ba"])):
        I, o, i = _cache[m][side]; r0, r1 = p[side][0] - eps, p[side][1] + eps
        half = np.radians(b) / 2 + np.arctan(2 * eps / (p[side][0] + p[side][1]))
        rho = mass / (N * half * (r1**2 - r0**2) * t) - RHO_GLUE          # density contrast, mass held fixed
        g = g * rho * (I + eps * (o + i)) * (2 * N * np.sin(m * half) / m)
    # kg = 1e-6 mg twice, m^-1 = 1e3 mm^-1, fN m = 1e15
    return g * 2 * m * G * 1e-12 * 1e3 * 1e15

def vertical(alpha, tp, ta, s):
    return (1 - np.exp(-alpha * tp)) * (1 - np.exp(-alpha * ta)) * np.exp(-alpha * s) / alpha**3

def torque(kind, size, s, eps=0.0002):
    """kind: 'newton', 'yukawa' (size = range) or 'fat' (size = L; returns the CHANGE from Newton).  s: array, mm.  -> (len(s), 3)"""
    s = np.atleast_1d(s); out = np.empty((len(s), 3))
    for j, (N, m) in enumerate(HARM):
        g = geometry(m, N, eps) * K * W; tp, ta = PAT[N]["tp"], PAT[N]["ta"]
        if kind == "fat":
            # force change -3e^{-ar}+3e^{-2ar}-e^{-3ar} over r^2; e^{-br}/r^2 is the force of  integral_0^1 du  exp(-br/u)/r
            x, w = np.polynomial.legendre.leggauss(40); u = (x + 1) / 2; w = w / 2; a = 0.914 / size
            for i, si in enumerate(s):
                out[i, j] = sum(c * wi * (g @ vertical(np.sqrt(K**2 + (n * a / ui)**2), tp, ta, si))
                                for n, c in ((1, -3), (2, 3), (3, -1)) for ui, wi in zip(u, w))
        else:
            al = K if kind == "newton" else np.sqrt(K**2 + 1 / size**2)
            for i, si in enumerate(s): out[i, j] = g @ vertical(al, tp, ta, si)
    return out

if __name__ == "__main__":
    import time; t = time.time()
    s = np.array([.0521, .1606, .3664, 1.2318])
    print("Newton torque [fN m] at", s, "mm\n", torque("newton", 0, s).round(4)); print(time.time() - t, "s")
