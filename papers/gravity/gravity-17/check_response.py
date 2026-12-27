"""Two numerical evaluations of the G17 limiting transfer R0.

Use Python 3, NumPy and SciPy. This tests only the analytic limit profile.
Both integrations start at a cut with F=P=1 (an irrelevant common phase).
The cut is moved inward on a second run. No rigorous error enclosure.
"""
import numpy as np
from scipy.integrate import solve_ivp


def optical(x):
    # Factor out 1-sqrt(x) from the seventh-degree polynomial to avoid
    # subtracting nearly equal numbers next to the horizon.
    r = np.sqrt(x)
    f = (1-x)/(1+r) * (1 + r + x + r*x + x*x + r*x*x - 0.75*x**3)
    return (21/8)/f


def response(tone, cut):
    def linear(x, y):
        f, p = y
        return 1j*tone*optical(x)*np.array([x*x*p, f/x**2])

    def ratio(x, r):
        return 1j*tone*optical(x)*(x**-2 - x*x*r*r)

    interval = (1-cut, cut)
    direct = solve_ivp(linear, interval, [1+0j, 1+0j], method="DOP853",
                       rtol=2e-11, atol=1e-12)
    riccati = solve_ivp(ratio, interval, [1+0j], method="RK45",
                        rtol=1e-10, atol=1e-12)
    if not direct.success or not riccati.success:
        raise RuntimeError((direct.message, riccati.message))
    f, p = direct.y[:, -1]
    return np.array([1/abs(f)**2, riccati.y[0, -1].real,
                     (f.conjugate()*p).real])


if __name__ == "__main__":
    print("omega*H   linear         Riccati        rel.change   flux.error")
    for tone in [0, 0.01, 0.03, 0.1, 0.25, 0.5, 1, 2, 4, 8]:
        coarse = response(tone, 1e-6)
        fine = response(tone, 1e-8)
        a, b, flux = fine
        drift = np.max(abs(coarse[:2]/fine[:2] - 1))
        print(f"{tone:7.2f}   {a:12.7f}   {b:12.7f}   {drift:10.2e}   {abs(flux-1):10.2e}")
        if not (a > 0 and abs(a/b-1) < 1e-6 and drift < 1e-5 and abs(flux-1) < 1e-6):
            raise AssertionError((tone, coarse, fine))
