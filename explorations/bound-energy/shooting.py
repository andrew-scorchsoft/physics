"""Numerical ODE branch of SECOND.md. Factor the Coulomb exponential.
A plain radial grid would lose the small energy difference at the origin.
"""
from math import exp, sin, sqrt, pi
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import radial

CASES = [(.08, .0002, 0.), (.10, .0003, .5), (.07, .00012, 1.)]


def integrate(fun, start, stop, init, tol, **kwargs):
    result = solve_ivp(fun, (start, stop), init, rtol=tol, atol=.01*tol,
                       method='DOP853', **kwargs)
    assert result.success
    return result


def shoot(args, tol, top):
    s, C, d = args
    om = pi*s
    N = radial.N
    x = om*(1+d/N)
    b = C*x*x

    def match(A, verify=False):
        # Factor out the entire unperturbed reduced radial eigenfunction.
        # z=br, z psi = exp(-z/2) [P(z) + b² w(z)] outside.
        def poly(z):
            return z*(1-z/2)

        def ext(z, y):
            w, v, norm = y
            u = poly(z)+b*b*w
            return (v, v-2*w/z+A*u, -exp(-z)*u*u)

        def node(z, y):
            return poly(z)+b*b*y[0]

        k2 = .25+b*b*A

        def interior(r, u):
            j, jp, mean, norm = u
            h = 1+b*j
            return [jp, (r*r-3+b*k2)*h-2*jp/r, pi*r*sin(pi*r)*j, r*r*h*h]

        r0 = 1e-10
        core = integrate(interior, r0, 1, [0., (b*k2-3)*r0/3, 0., 0.], tol)
        j, jp, mean, norm = core.y[:, -1]
        outer = integrate(ext, top, b, [0., 0., 0.], tol, events=node, max_step=.25)
        w, v, outside = outer.y[:, -1]
        if verify:
            assert min(1+b*core.y[0]) > 0
            assert len(outer.t_events[0]) == 1
            print('node at br =', outer.t_events[0][0])
        l = 1-b/2+b*w
        mismatch = jp/(1+b*j)+.5+(.5-b*v+w)/l
        scale = exp(-b/2)*l/(1+b*j)
        center = b**1.5*scale/sqrt(4*pi*(outside+b**3*norm*scale**2))
        F = 3*center*(3*s*s+b*(j-(1-3*s*s)*mean))
        return mismatch, k2, F

    A = brentq(lambda a: match(a)[0], -1., .5, xtol=tol)
    err, k2, F = match(A, True)
    assert abs(err) < 1e-7
    t = (C*x)**2*k2
    shift = -(N+d)*t/(1+sqrt(1-t))
    phase = d+shift
    amp = abs(2*sin(pi*(d-round(d)+shift))/(pi*phase*(2+phase/N)))
    Y2 = radial.oscillator_energy(4*pi*C, F, pi*N*amp/om, om)
    Y1 = radial.solve(*args, tol, top)[1]
    return Y2/Y1, -8*A


def run():
    radial.controls()
    values = []
    for case in CASES:
        coarse = shoot(case, 2e-10, 48)
        fine = shoot(case, 5e-13, 68)
        print(case, 'coarse', coarse, 'fine', fine)
        assert all(abs(c/f-1) < .005 for c, f in zip(coarse, fine))
        assert abs(fine[0]*(128 if case[2] == 1 else 8)-1) < .01
        assert abs(fine[1]/.8-1) < .01
        values.append(fine)
    return values


if __name__ == '__main__':
    run()
