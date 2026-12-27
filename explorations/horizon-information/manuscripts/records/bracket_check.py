"""Numerical cross-check for Proposition 3. Run from the directory containing this file."""
import math
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from events_check import dust_radius, LAMBDA, Y0


def scaled_rate(x, amplitude):
    """Shoot for the rate excess, avoiding subtraction of two nearly equal large rates.

    Let Y(xt) = amplitude**2*t + amplitude*x**2*U(t) and
    F = amplitude**2/(4*x) + amplitude*x*c.
    Then U(0)=U(1)=0 and c tends to 1/10.
    """
    def mismatch(c):
        def ode(t, u):
            scaled = t + x**2 * u[0] / amplitude
            return [4*c - t * math.sqrt(max(0.0, scaled) / (1-x*t))]

        sol = solve_ivp(ode, [0, 1], [0.0], method="DOP853",
                        rtol=1e-12, atol=1e-14)
        assert sol.success
        return sol.y[0, -1]

    return brentq(mismatch, 0.0, 2.0, xtol=1e-13)


def test(y):
    r = dust_radius(y)
    x = 1 - LAMBDA*r*r
    j = quad(lambda u: (1-LAMBDA*dust_radius(u)**2)/(u**2*np.sqrt(1+u**3)),
             y, Y0, epsabs=1e-14, epsrel=1e-13)[0]
    p = y*(math.sqrt(1+y**3)*r-1)
    amplitude = j*p*math.sqrt(LAMBDA)
    c = scaled_rate(x, amplitude)
    lower = amplitude**2/(4*x)
    d = x**1.5/(5*math.sqrt(1-x))
    upper = ((d + math.sqrt(d*d+4*lower))/2)**2
    exact = lower + amplitude*x*c
    assert lower < exact <= upper + 1e-12
    print(f"{y:11.8f} {lower:15.8f} {exact:15.8f} "
          f"{lower+amplitude*x/10:15.8f} {upper:15.8f} {c:.10f}")
    return c


if __name__ == "__main__":
    print("        y_b           lower         F_star        two-term           upper  scaled excess")
    values = [test(y) for y in (4.0, 3.0, 2.8, 2.791, 2.79015)]
    assert abs(values[-1]-0.1) < 2e-8
