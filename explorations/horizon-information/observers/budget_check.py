"""G29 supplement. Shooting with scalar feedback vs direct polynomial minimisation."""
import numpy as np
from numpy.polynomial import Legendre
from scipy.linalg import null_space
from scipy.optimize import brentq, minimize
from scipy.integrate import quad


def shoot(gamma, ratio, mean):
    def mode(q):
        if mean:
            def determinant(k):
                return (4*k*(k*np.cos(k)-np.sin(k))
                        + q*(k*np.sin(k)+2*(np.cos(k)-1)))
            k = brentq(determinant, np.pi, 2*np.pi, xtol=1e-14)
            def u(t):
                return (k-np.sin(k))*np.sin(k*t)-(1-np.cos(k))*(1-np.cos(k*t))
        else:
            k = brentq(lambda a: 4*a*np.cos(a)+q*np.sin(a), 1, np.pi, xtol=1e-14)
            def u(t):
                return np.sin(k*t)
        return 4*k*k, u(1)**2/quad(lambda t: u(t)**2, 0, 1)[0]
    q = brentq(lambda q: q-gamma-ratio*mode(q)[1], gamma, gamma+ratio*mode(gamma)[1]+1)
    return mode(q)[0]-(q-gamma)**2/(2*ratio)


def direct(gamma, ratio, mean):
    # Integrating the basis from zero imposes the left boundary exactly.
    t, w = np.polynomial.legendre.leggauss(23)
    basis = [Legendre.basis(i).integ(lbnd=-1)*np.sqrt(2*i+1)/2 for i in range(15)]
    a = np.array([u(t) for u in basis])
    end = np.array([u(1) for u in basis])
    z = null_space([a@w]) if mean else np.eye(len(end))
    b = z.T @ end
    mass = z.T @ (a*(w/2)) @ a.T @ z
    def cost(x):
        u = x@b
        return (4*(x@x)+gamma*u*u+0.5*ratio*u**4,
                8*x+2*u*(gamma+ratio*u*u)*b)
    x = np.linalg.eigh(mass)[1][:, -1]
    res = minimize(cost, x/np.sqrt(x@mass@x), jac=True, method="SLSQP",
                   constraints=dict(type="eq",fun=lambda x: x@mass@x-1,
                                    jac=lambda x: 2*mass@x),
                   options=dict(ftol=1e-13, maxiter=500))
    assert res.success and abs(res.x@mass@res.x-1) < 1e-11, res.message
    return res.fun


for returning in (False, True):
    for lag, strength in ((0, 1), (3, .25), (.2, 10), (40, 100)):
        x = shoot(lag, strength, returning)
        y = direct(lag, strength, returning)
        print(returning, lag, strength, 'shoot %.10f   direct %.10f' % (x,y))
        assert abs(x-y) < 2e-9
