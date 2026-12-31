"""Finite source, charge and energy controls. No matrix elements inferred."""
from itertools import permutations, product
import numpy as np
from numpy import pi, exp, sqrt
from scipy.integrate import quad
from scipy.linalg import expm
from scipy.special import digamma
import sympy as sp


def close(a, b, eps=2e-10):
    assert abs(a-b) < eps*(1+abs(a)+abs(b)), (a, b)


def transfer():
    # Direct mixed derivative via an upper triangular block matrix.
    h = np.diag([1., 1., 1.2, 2.4])
    u = np.random.default_rng(363).normal(size=(4,4,4))
    u += u.transpose(0,2,1).copy()
    b = 1.7
    exact = 0.
    for perm in permutations(range(4)):
        a = np.kron(np.eye(5), -h)
        for i, j in enumerate(perm):
            a[4*i:4*i+4,4*i+4:4*i+8] = u[j]
        exact += np.trace(expm(b*a)[:4,-4:])
    val = 0j
    for t in 2*pi*np.arange(256)/256:
        dz = 1.2*exp(1j*t)
        z = 1.7 + dz
        gu = np.linalg.inv(z*np.eye(4)-h) @ u
        cyclic = sum(np.trace(gu[0] @ gu[i] @ gu[j] @ gu[k])
                     for i,j,k in permutations([1,2,3]))
        val -= b*dz*exp(-b*z)*cyclic/256
    close(val, exact)
    # One low node with a virtual excursion through three high nodes.
    E = (1., 2.5, 3., 5.)
    low = 0j
    for t in 2*pi*np.arange(128)/128:
        dz = .5*exp(1j*t)
        z = 1+dz
        low -= b*exp(-b*z)*dz/np.prod(z-np.array(E))/128
    close(low, -b*exp(-b)/np.prod(1-np.array(E[1:])))
    assert abs(low) > .01
    print("Cyclic resolvent, coincident energies, virtual four-contact:", val.real, low.real)


def charge():
    t, x = sp.symbols('t x')
    z = {0:1+3*t, 1:2*t+5*t**2, -1:4*t, 2:7*t**2, -2:8*t**2}
    dz = {0:3+t, 1:7*t, -1:2*t, 2:5*t**2, -2:3*t**2}
    Z, D = [sum(v*x**q for q,v in d.items()) for d in (z,dz)]
    g = sp.expand(D*sum((1-Z)**i for i in range(4)))
    for k in (1,2):
        res = dz[k]/z[0]-dz[0]*z[k]/z[0]**2
        if k==2:
            res -= (dz[1]*z[1]/z[0]**2-dz[0]*z[1]**2/z[0]**3)
        diff = sp.series(g.coeff(x,k)-res,t,0,k+2).removeO().expand()
        assert diff == 0
    assert g.coeff(x,1).coeff(t,3) != sp.series(
        dz[1]/z[0]-dz[0]*z[1]/z[0]**2,t,0,4).removeO().coeff(t,3)
    print("Neutral inverse and connected charges 1, 2 with next action control pass")


def bubble():
    for m, beta, d in product((.7, 2.), (.5, 1.6), (1, 2, 3)):
        def f(l):
            w = sqrt(l*l+m*m)
            return beta*l**3*exp(-d*beta*w)*(d*beta+1/w)/(32*pi**2*w**2)
        close(quad(f,0,np.inf,epsabs=1e-14)[0], exp(-d*beta*m)/(16*pi**2*d))
    for b,r in product((1.,12.,30.),(.0001,.015,.4)):
        u = r*r*3.
        diff = quad(lambda v: -np.expm1(-b*(sqrt(1+v*(1-v)*u)-1)),0,1)[0]
        assert 0 <= diff <= b*u/12+1e-14
    T = sp.Symbol('T',positive=True)
    assert sp.simplify((1/(2*T))**2*4/8/(16*sp.pi**2)-
                       4*sp.pi**4/(8*(T*(2*sp.pi)**3)**2)) == 0
    close((-pi**3/64)*32768/(24576*pi)*6/pi, -pi/8)
    for y in (1.,3.,29.):
        b = 2*pi*y
        for a,d in ((1.,0.),(-.42,.8)):
            def integrand(t):
                return exp(-t)*sqrt(t/b)*(a+d*np.log(t/b))
            edge = quad(integrand,0,np.inf,epsabs=1e-12,epsrel=1e-12)[0]
            close(edge,(a+d*(digamma(1.5)-np.log(b)))/(2*sqrt(2*y)))
    print("Physical numerator, curvature, 12 radial integrals, finite transfer and log edge pass")


if __name__ == '__main__':
    transfer()
    charge()
    bubble()
