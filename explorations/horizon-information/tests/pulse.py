"""Short-pulse diagnostic in inverse radius, using radial derivative of r phi."""
from math import exp, sqrt
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

E = .1


def bump(t):
    z = (t-.5)/.4
    if abs(z) >= 1:
        return 0., 0., 0.
    a = 1/(1-z*z)
    b = exp(1-a)
    h = -2*z*a*a/.4
    return b, b*h, b*(h*h-(2*a*a+8*z*z*a**3)/.16)


A = sqrt(2*E/quad(lambda t: bump(t)[2]**2, .1, .9, epsabs=1e-11, epsrel=1e-12)[0])
moment = -A**3/2*quad(lambda t: bump(t)[0]*bump(t)[2]**2, .1, .9, epsabs=1e-11)[0]


def matrices(n):
    from numpy.polynomial import Chebyshev
    x = (1-np.cos(np.arange(n+1)*np.pi/n))/2
    b = [Chebyshev.basis(i, domain=[0, 1]) for i in range(n+1)]
    v = np.linalg.inv(np.array([p(x) for p in b]).T)
    return (x, np.array([p.deriv()(x) for p in b]).T@v,
            np.array([p.integ(lbnd=0)(x) for p in b]).T@v)


def trial(d, n, coupled, lag=8.):
    # p = (r phi)_r = d^(3/2) x^3 F, x=1/r. State contains F and incident energy.
    x, Dx, Int = matrices(n)

    def coefficients(t, z):
        F, I = z[:-1], z[-1]
        j = A*bump(t)[1]
        psi = j-d*(Int@(x*F))
        w = d*x*x*F-psi  # tau / (sqrt(d) x)
        D = np.ones_like(x)
        Dm = D*.5
        if coupled:
            D = np.exp(-d/2*(Int@(x*w*w)))
            Dm = D*.5+I-d/4*(Int@((1-x)*D*w*w))
        return D, Dm, D*.5-x*Dm, psi, w

    def rhs(t, z):
        D, Dm, c, psi, _ = coefficients(t, z)
        F = z[:-1]
        out = np.empty_like(z)
        out[:-1] = d*x*c*(3*F+x*(Dx@F))-d*x*x*Dm*F+Dm*psi
        out[-1] = .5*(A*bump(t)[2])**2
        return out

    def remaining(z):
        D, Dm, c, psi, w = coefficients(1., z)
        root = brentq(CubicSpline(x,c), 0., 1.) if coupled else 1.
        # Integrate (D(mu-M))_r, or the linear exterior energy.
        y = D*w*w/d**2
        from numpy.polynomial.legendre import leggauss
        pts, weights = leggauss(n)
        value = np.polynomial.chebyshev.chebfit(2*x-1, y, n)
        return root/16*np.dot(weights*(1-pts),
                              np.polynomial.chebyshev.chebval(root*(1+pts)-1, value))

    def advance(z, t, end, step):
        sol = solve_ivp(rhs, [t,end], z, method="DOP853", atol=1e-15,
                        rtol=2e-12, max_step=step)
        assert sol.success
        return sol.y[:, -1]

    z = advance(np.zeros(n+2), 0., 1., .005)
    assert abs(z[-1]-E)<2e-11
    stop = remaining(z)
    z = advance(z, 1., 1.+lag/d, .05/d)
    return stop, remaining(z)


if __name__ == '__main__':
    print("A, moment", A, moment)
    for n in [48, 96]:
        for d in [.1, .03, .01, .003, .001]:
            lin, grav = [trial(d, n, c) for c in (False, True)]
            print(n, d, "linear then coupled (stop, lag 8) divided by d^3",
                  *["%.9g" % u for u in lin+grav], flush=True)
