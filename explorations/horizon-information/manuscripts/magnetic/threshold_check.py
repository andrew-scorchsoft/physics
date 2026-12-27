"""Supplementary checks for the magnetic clock manuscript (NumPy, SciPy)."""
from math import exp, log, sqrt

import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq


def step(x):
    if x <= 0:
        return 0.0
    if x >= 1:
        return 1.0
    a, b = exp(-1/x), exp(-1/(1-x))
    return a/(a+b)


def check_join(vacuum, deficit):
    """Construct the extension in log field, testing separate value and pressure integrals."""
    b = 0.5
    R = (1-deficit)*2*b/(3-vacuum)
    alpha = b-R
    A = 1-alpha**2+b**2
    X = 1/R**2
    U = A-2*b*R
    pressure = 2*b/R - 3 + vacuum
    target = (A*X-4*b/R+3-vacuum)/(X*U)
    assert 0.5 < target < 1 and 3*b*R < A and 0 < R < b
    assert abs(X*U*(1-target)-pressure) < 1e-13
    assert abs(A-4*b*R+3*R**2-(1-2*R*alpha)) < 1e-13
    # w = log(X/x). In (2e, L) the logarithmic slope is a constant p.
    e, L = 1e-4, 18.0
    cuts = [0, e, 2*e, L, L+1]
    def beta(w, p):
        if w < 2*e:
            r = R*exp(w/2)
            return p+(b*r/(A-2*b*r)-p)*step((2*e-w)/e)
        return p+(1-p)*step(w-L)

    def integral(p):
        # Integrate u(x)/U and the partial integral (XU)^-1 int_x^X u(t)dt.
        y = [1.0, 0.0]
        for a, bnd in zip(cuts, cuts[1:]):
            sol = solve_ivp(lambda w, z: [-beta(w, p)*z[0], exp(-w)*z[0]],
                            (a, bnd), y, method="DOP853", atol=2e-14, rtol=2e-12)
            assert sol.success
            y = sol.y[:, -1]
        return y[1]+0.5*y[0]*exp(-cuts[-1])  # analytic Maxwell tail

    p = brentq(lambda z: integral(z)-target, 1e-9, 0.999, xtol=1e-13)
    assert abs(integral(p)-target) < 1e-11
    # Independently use P + lambda = int t u'(t) dt, with nested quadrature.
    acc, pressure_ratio = 0.0, 0.0
    for a, bnd in zip(cuts, cuts[1:]):
        def area(w):
            return quad(lambda z: beta(z, p), a, w, epsabs=1e-13, epsrel=1e-12)[0]
        pressure_ratio += quad(lambda w: beta(w, p)*exp(-w-acc-area(w)),
                               a, bnd, epsabs=1e-13, epsrel=1e-12)[0]
        acc += area(bnd)
    pressure_ratio += 0.5*exp(-cuts[-1]-acc)
    assert abs(X*U*pressure_ratio-pressure) < 1e-10
    growth = b/alpha
    if vacuum < 1:
        assert growth < (3-vacuum)/(1-vacuum)
    print(f"lambda={vacuum:.2f}   R={R:.8f}   slope={p:.8f}   factor={growth:.8f}")
    return growth


def check_low_peak(alpha, C=2, j=0.5):
    """Evolve the actual smooth profile in advanced time, in a regular scaled variable."""
    b = j*sqrt(1-alpha**2)
    rp = (2*b+sqrt(b*b+3*alpha**2))/3
    mu = rp*(1-((b-rp)/alpha)**2)/2
    # s=sqrt(alpha)*(v-v0), Y=y/alpha, Z=alpha*dv/dtau.
    # Use timelike normalisation for Y, independently of the forced y equation.
    def rhs(s, z):
        Y, Z, tau = z
        r = b-alpha*Y
        M = mu*step(s)
        F = 1-Y**2-2*M/r
        return [sqrt(alpha)*(1/Z**2-F)/2,
                -sqrt(alpha)*(Y+alpha*M/r**2)*Z, sqrt(alpha)/Z]
    sol = solve_ivp(rhs, (0, 1), [C, 1/(1+C), 0], dense_output=True,
                    method="DOP853", rtol=2e-12, atol=2e-14)
    assert sol.success
    def profile(s):
        Y, Z, tau = sol.sol(s)
        a = step(s)
        mass_rate = mu*a*(1-a)*(1/s**2+1/(1-s)**2)
        return (exp(-tau)*Z*mass_rate, sqrt(alpha)*mass_rate*Z**2/(b-alpha*Y)**2)
    response = quad(lambda s: profile(s)[0], 0, 1, epsabs=1e-13)[0]
    peak = max(profile(s)[1] for s in np.linspace(0.001, 0.999, 999))
    loss = log(1+response/(2*C*b))
    duration = sol.y[2, -1]
    assert duration < 5*sqrt(alpha) and peak < sqrt(alpha)
    print(f"alpha={alpha:g}   duration={duration:.9f}   dust peak~{peak:.9f}"
          f"   log term in response={loss:.9f}")
    return abs(loss-log(1+1/(4*C*(1+C))))


if __name__ == "__main__":
    for lam in (0.0, 0.5, 0.98, 1.0):
        factors = [check_join(lam, delta) for delta in (0.01, 0.002, 0.0005)]
        assert factors[0] < factors[1] < factors[2]
    errors = [check_low_peak(a) for a in (1e-3, 1e-5, 1e-7, 1e-9)]
    assert all(b < 0.2*a for a, b in zip(errors, errors[1:]))
