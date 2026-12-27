"""Checks for matter.md.  Python 3, NumPy, SciPy and SymPy."""
from math import exp, log, sqrt, acosh
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
import sympy as sp


def symbolic():
    x, r, Q, j, k, a = sp.symbols("x r Q j k a", positive=True)
    W = (1 + j**2)*x - 4*j*sp.sqrt(x) + 3
    f = 1 - Q - (j*sp.sqrt(Q)-r)**2
    assert sp.simplify(1-sp.diff(r*f, r)-r**2*W.subs(x, Q/r**2)) == 0
    P = x*W.diff(x) - W
    assert sp.simplify(-sp.diff(r**2*W.subs(x, Q/r**2), r)/(2*r)-P.subs(x, Q/r**2)) == 0
    kap = sp.simplify(x*W.diff(x, 2)/W.diff(x))
    assert sp.simplify(kap.subs(x, Q/r**2) - j*r/((1+j**2)*sp.sqrt(Q)-2*j*r)) == 0
    # Expand L at fixed F=x^2/2 through order G^2 using its implicit equation.
    z, nu = sp.symbols("z nu", positive=True)
    V2 = 1/(2*x**2)  # V/G^2 at G=0
    sig2 = sp.solve((z-V2)*nu**2-V2, z)[0]
    LGG = 2*(nu*sig2 - 2*V2/nu)
    assert sp.simplify(1-x**2*LGG/nu-1/nu**2) == 0
    # Maxwell curl with the two constitutive matrices, imposing divergence constraints.
    u, c, s, w = sp.symbols("u c s w", positive=True)
    cross = sp.Matrix([[0,-c,0],[c,0,-s],[0,s,0]])
    osc = -cross*sp.diag(nu, nu, nu*u)*cross*sp.diag(1/nu,1/nu,nu)
    assert sp.factor((w*sp.eye(3)-osc).det()-w*(w-c**2-nu**2*s**2)*(w-c**2-u*s**2)) == 0
    print("metric, stress, two-invariant response and both characteristics: OK")


def step(t):
    if t <= 0:
        return 0.0
    if t >= 1:
        return 1.0
    l, r = exp(-1/t), exp(-1/(1-t))
    return l/(l+r)


x0 = 25/9
def beta(x):
    if x <= 2:
        return 1.0
    return 1 + step((x-2)/(x0-2))*(1/(2*(1.25*sqrt(x)-1))-1)


def vacuum():
    # Two independent routes: backwards ODE vs nested quadrature.
    v0 = 1.25-1/sqrt(x0)
    W0 = 1.25*x0 - 2*sqrt(x0) + 3
    ode = solve_ivp(lambda x, y: [beta(x)*y[0]/x, y[0]], (x0, 2), [v0, W0],
                    rtol=1e-12, atol=1e-14, method="DOP853")
    assert ode.success
    v2, W2 = ode.y[:, -1]
    k, lam = v2/2, W2-v2
    def v(x):
        return v0*exp(-quad(lambda y: beta(y)/y, x, x0, epsabs=1e-12, epsrel=1e-12)[0])
    assert abs(lam-(W0-quad(v, 2, x0)[0]-v(2))) < 1e-10
    assert abs(2*k - v(2)) < 1e-11 and lam > 3-sqrt(x0)
    assert min(beta(x) for x in np.linspace(2, x0, 2001)) > 0
    nu0 = 0.75/(4*k)
    assert 1 >= nu0 > 0 and 8*min(nu0**2, 1/3) > 0.25
    print(f"one fixed law: Lambda/H^2={lam:.10f}, k={k:.10f}, limiting nu={nu0:.10f}")
    return k


def flat_splice():
    # Realise the existence argument with finite width caps and check the mass integral.
    b, al, R = 0.5, 1/6, 0.332
    A = 1-al**2 + b*b
    X = 1/R**2
    v0 = A-2*b*R
    W0 = A*X-4*b*sqrt(X)+3
    target = W0/(X*v0)
    e = 0.0005
    def integrate(t):
        # z=x/X. Integrate v/v0, W/(X v0), and r f, out to z=e.
        def rhs(z, y):
            g, h, _ = y
            r = R/sqrt(z)
            kap = b*r/(A-2*b*r) if z > 1-2*e else 0
            B = t+(1-t)*step((2*e-z)/e)+(kap-t)*step((z-1+2*e)/e)
            return [B*g/z, g, (1-r*r*X*v0*h)*(-r/(2*z))]
        y = [1, target, R*(al**2-(b-R)**2)]
        for l, r in [(1, 1-2*e), (1-2*e, 2*e), (2*e, e)]:
            sol = solve_ivp(rhs, (l, r), y, method="DOP853", rtol=2e-12, atol=1e-14)
            assert sol.success
            y = sol.y[:, -1]
        return y
    def residual(t):
        g, h, _ = integrate(t)
        return h-e*g/2
    t = brentq(residual, 0.000001, 0.99, xtol=1e-13)
    g, h, rf = integrate(t)
    assert 0 < t < 1 and abs(h-e*g/2) < 1e-12
    r = R/sqrt(e)
    q = r*r*X*v0*h
    mass = (r-rf+q*r)/2
    assert mass > 0 and 0 < q < 1
    print(f"flat example: v slope={t:.8f}, ADM mass={mass:.8f}, N={log(b/(b-R)):.8f} < log 3")


def sensitivity():
    for a in [0.05, 0.01, 0.001, 1e-5, 1e-7]:
        b = sqrt(1-a*a)/2
        rp = (2*b+sqrt(b*b+3*a*a))/3
        mc = rp*(a*a-(b-rp)**2)/2
        # Probe the sign of the maximum of r*f after adding a mass constant.
        for sign in [-1, 1]:
            m = mc*(1 + sign*1e-3)
            f = lambda z: (b+a*z)*(1-z*z)-2*m/(a*a)
            zstar = (rp-b)/a
            assert sign*f(zstar) < 0
            if sign < 0:
                assert brentq(f, -1, zstar) < brentq(f, zstar, 1)
        assert abs(mc/(b**3*exp(-2*log(b/a))/2)-1) < 2*a*a
        print(f"N={log(b/a):8.4f}, critical mass increment={mc:.8g}")
    for z in np.geomspace(1, 1e4, 100):
        assert acosh(z)-acosh(max(1, z/3)) <= acosh(3)+1e-12


if __name__ == "__main__":
    symbolic()
    vacuum()
    flat_splice()
    sensitivity()
