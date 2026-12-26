"""Independent root-isolation check of the two spline profiles in README.md.

Run with Python, SymPy and SciPy. The endpoint equations and sign tests
use exact rationals. Only the final timing check uses floating point.
"""
from math import comb

from scipy.integrate import quad
from scipy.optimize import brentq
from sympy import Matrix, Poly, QQ, Rational as R, Symbol, cancel, lambdify


if not __debug__:
    raise RuntimeError("Enable Python assertions for the root checks")

b = Symbol("b")
a = R(1, 1000)
gamma = R(3, 25)
horizons = (R(1), R("0.985"))
knots = [R(17, 25) + i*R(4, 75) for i in range(6)]


def integral(r, x):
    """Integral from r to x of t^2 (1-a t^2) (t-r)^3, expanded in t-r."""
    return sum(c*comb(n, i)*r**(n-i)*(x-r)**(4+i)/(4+i)
               for n, c in ((2, 1), (4, -a)) for i in range(n+1))


def profile(branch, cell, x, unknowns):
    c0, A, y, w = unknowns
    coeffs = ([R(v) for v in "-10.900 57.136 -62.010 2.715 1.866 1.607".split()],
              [y, w, R("-8.970"), R("48.022"), 0, 0])
    C = c0-18*x+A*x**3
    F = 1-c0*(x**3/3-a*x**5/5)+18*(x**4/4-a*x**6/6)-A*integral(R(0), x)
    for r, weight in zip(knots[:cell], coeffs[branch]):
        C += weight*(x-r)**3
        F -= weight*integral(r, x)
    return C, F


def endpoints(unknowns):
    return Matrix([value for j, h in enumerate(horizons)
                   for value in profile(j, len(knots), h, unknowns)])


def solve():
    constant = endpoints(Matrix.zeros(4, 1))
    columns = [endpoints(unit)-constant for unit in Matrix.eye(4).columnspace()]
    target = Matrix([gamma, 0, gamma, 0])
    solution = Matrix.hstack(*columns).inv()*(target-constant)
    assert endpoints(solution) == target
    return solution


def check_signs(solution):
    c0, A, _, _ = solution
    d = 1-a*b**2
    q = 1/d
    ell = q.diff(b)/q
    S = 8*a*q
    zpp = (A/3-2*a)/(8*a)
    for branch, h in enumerate(horizons):
        assert d.subs(b, h) > 0 and h*h*S.subs(b, h) < 2
        edges = [R(0), *knots, h]
        for cell, (left, right) in enumerate(zip(edges, edges[1:])):
            C, F = profile(branch, cell, b, solution)
            assert cancel(F.diff(b)+b**2*d*C) == 0
            assert C.subs(b, right) >= gamma and F.subs(b, right) >= 0
            v = q*F
            u = -C.diff(b)
            P = b*b*S*C/2+2*b*u+2*C
            M = (b*v*S).diff(b)-b*b*v*S-P.diff(b)
            D = (M-b*b*(u.diff(b)+ell*u)**2/u
                 - b*S*S*((1+S/4)*v+b*C)**2/(4*C))
            H = M-gamma*(b*b*S).diff(b)/2
            # phi^2/b^2 >= 8a. At zero, cancel the removable singularity.
            spectator = (2*(v-d)/b**2-v.diff(b)/b-b*b*u*zpp/2
                         + 2*500000*8*a*d)
            cleared = dict(u=u, schur=D*d**6*u*C, static=H*d**3,
                           spectator=spectator*d*d*(b*b if cell else 1))
            for name, expr in cleared.items():
                poly = Poly(cancel(expr), b, domain=QQ)
                assert poly.eval(left) > 0 and poly.eval(right) > 0, (branch, cell, name)
                assert not poly.intervals(inf=left, sup=right), (branch, cell, name)
        margin = (c0-gamma+h*u.subs(b, h)-gamma*h*h*S.subs(b, h)/2
                  - (c0-gamma)**2/c0)
        assert margin > 0
        print("h =", h, "all 28 root checks passed, thermal margin", float(margin))


def check_times(solution):
    _, F = profile(0, 0, b, solution)
    W = lambdify(b, (1-a*b**2)/F, "math")

    def integrate(fn, x):
        return quad(fn, 0, x, epsabs=1e-13, epsrel=1e-13)[0]

    def setting(x):
        return float(solution[0])*integrate(lambda t: t*t*W(t), x)

    first = float(knots[0])
    z, s = integrate(W, first), setting(first)
    depth = brentq(lambda x: setting(x)-2.7, 0, first)
    assert abs(z-0.936894) < 5e-7 and abs(s-2.801276) < 5e-7
    print("Numerical z*, s*, b(2.7)", z, s, depth)


if __name__ == "__main__":
    values = solve()
    print("C0, A, y, w", *map(float, values))
    check_signs(values)
    check_times(values)
