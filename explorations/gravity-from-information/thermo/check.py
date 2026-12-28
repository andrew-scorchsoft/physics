"""Run with Python 3, SymPy, NumPy and SciPy. Deterministic tests, no data."""
from math import atan, exp, log, pi, sqrt
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm
import sympy as sp


def identities():
    r, z, b = sp.symbols("r z b", real=True)
    v, a = [sp.Function(s)(r) for s in ("v", "a")]
    # Differentiate V'(u)=v'+2v/r to obtain V''(u).
    Vpp = sp.diff(v.diff(r)+2*v/r, r)/v
    q = r**2*((v*a).diff(r)**2 + Vpp*(v*a)**2)
    bulk = v**2*(r**2*a.diff(r)**2-2*a**2)
    assert sp.simplify(q-bulk-sp.diff(r**2*v*v.diff(r)*a**2, r)) == 0
    assert sp.expand(2+b*z+b**2*z**2-(b*z+sp.Rational(1, 2))**2) == sp.Rational(7, 4)
    cost = 1/(2+z+z**2)
    assert sp.simplify(sp.integrate(cost, (z, -sp.oo, -sp.Rational(1, 2)))-sp.pi/sp.sqrt(7)) == 0
    assert abs(float(sp.integrate(cost, (z, 0, sp.oo)))-(B-A)) < 1.e-13


k = sqrt(7)/2
theta = atan(1/sqrt(7))
A = pi/sqrt(7)+2/7
B = A+(pi/2-theta)/k


def design(m, d):
    # Segments (left log w, log slope, length in log radius).
    segments = [(log(2*d), 3.5, -log(2*d)/3.5)]
    for _ in range(m):
        segments += [(0., 0., (pi-theta)/k), (log(d), 0., theta/k),
                     (log(d), 3.5, -log(d)/3.5)]
    segments.append((0., 0., atan((1/d-.5)/k)/k))
    return segments


def discontinuous(m, d):
    # Exact transfer on each segment, no use of the phase ODE.
    Y = np.array([1., -d])
    cost = d/2
    zeros = 0
    for lw, slope, length in design(m, d):
        w = exp(lw)
        # State (y,p/w) advances with constant coefficients.
        Q = np.array([[.5, 1.], [-2., -.5-slope]])
        tmp = Y/[1., w]
        tmp2 = expm(length*Q)@tmp
        assert length*k < pi or slope > 0.
        zeros += int(tmp2[0]*Y[0] < 0)
        Y = tmp2*[1., w*exp(length*slope)]
        cost += w*np.expm1(length*slope)/slope if slope else w*length
    assert zeros == m
    assert abs(Y[0]/Y[1]+d) < 1.e-11
    return cost


def smooth(m, d, width, tol):
    # Quintic joins approximate the discontinuities. Solve for the actual
    # field perturbation H, not y. Independent variable local s in [0,1].
    H, Ht, cost = 1., 0., d*exp(-2*width)/2
    zeros = 0

    def advance(length, logprofile):
        nonlocal H, Ht, cost, zeros

        def ode(s, x):
            l, ls, lss = logprofile(s)
            # r^2 V''=(v_tt+v_t)/v-2, v=sqrt(w), t=log r
            q = lss/2+ls**2/4+length*ls/2-2*length**2
            return [x[1], q*x[0]-length*x[1], length*exp(l)]

        sol = solve_ivp(ode, (0., 1.), (H, Ht*length, cost),
                        method="DOP853", rtol=tol, atol=tol*1.e-4,
                        max_step=.05, events=lambda s, x: x[0])
        assert sol.success
        zeros += len(sol.t_events[0])
        H, Hs, cost = sol.y[:, -1]
        Ht = Hs/length

    prev_l, prev_s = log(d), 2.
    segments = design(m, d)
    for i, (l, slope, length) in enumerate(segments):
        def join(s):
            x = (2*s-1)*width
            a, b = prev_l+prev_s*x, l+slope*x
            u, du = 2*width*prev_s, 2*width*(slope-prev_s)
            f = s**3*(10-15*s+6*s**2)
            fp, fpp = 30*s**2*(1-s)**2, 60*s*(1-s)*(1-2*s)
            return a+f*(b-a), u+f*du+fp*(b-a), 2*fp*du+fpp*(b-a)

        advance(2*width, join)
        dt = length-width*(1+(i+1 < len(segments)))
        advance(dt, lambda s: (l+slope*(width+dt*s), slope*dt, 0.))
        prev_l, prev_s = l+slope*length, slope
    # Extending a ramp through a join can overshoot log w=0 by at most
    # 3.5*width. Rescale all w equally, which leaves V'' and H unchanged.
    return zeros, float(cost*exp(-3.5*width))


if __name__ == "__main__":
    identities()
    print("index delta target transfer | smoothed (index, integral) for widths 1e-4, 1e-6")
    for m in (0, 1, 3):
        for d in (.1, .03, .01):
            transfer = discontinuous(m, d)
            broad = smooth(m, d, 1.e-4, 1.e-11)
            fine = smooth(m, d, 1.e-6, 2.e-13)
            repeat = smooth(m, d, 1.e-6, 1.e-11)
            print(m, d, A+m*B, transfer, broad, fine)
            assert abs(fine[1]-repeat[1]) < 1.e-8
            assert fine[0] == repeat[0] == m
            assert abs(fine[1]-transfer) < 1.e-4
            assert transfer < A+m*B
