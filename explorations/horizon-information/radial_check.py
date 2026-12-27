"""Checks for radial.md and rigidity.md. Run with Python, SymPy and SciPy."""
import math
import sympy as s
from scipy.integrate import solve_ivp, quad


def exact():
    a, H, d, x, r, T, X = s.symbols("alpha H d x r T X", positive=True)
    b = d/H
    f = a*a-H**2*(b-r)**2
    q = s.expand(1-f-r*s.diff(f,r))
    assert s.simplify(q-(1-a*a+d*d-4*d*H*r+3*(H*r)**2)) == 0
    assert s.expand(2*q+r*q.diff(r) - (2*(1-a*a)-d*d+12*(H*r-d/2)**2)) == 0
    assert s.expand(2*q-r*q.diff(r) - (2*(1-a*a+d*d)-4*d*H*r)) == 0
    # Transform the regular ingoing metric directly, including the horizon.
    y = X*s.exp(H*T)
    R = b-a*y
    v = (T-s.log(1+H*y)/H)/a
    J = s.Matrix([v,R]).jacobian([T,X])
    g = s.Matrix([[-f.subs(r,R),1],[1,0]])
    assert (J.T*g*J-s.diag(-1,s.exp(2*H*T))).applyfunc(s.simplify) == s.zeros(2)
    B = 1-H**2*x**2
    radius = s.Function("radius")(x)
    U = s.diff(B*radius.diff(x),x)/radius
    assert s.simplify(s.diff(B*(x*radius.diff(x)-radius),x)-x*radius*(U+2*H**2)) == 0
    assert s.simplify(U.subs(radius,x).doit()+2*H**2) == 0
    assert s.simplify(U.subs(radius,b-a*x).doit()-2*a*H**2*x/(b-a*x)) == 0
    print("Metric, energy condition and wave identities passed.")


def interior(alpha, emitter, observer, emission, H=1., d=.5):
    # Work directly in advanced coordinates (v,r). Integrate timelike
    # geodesics with initial energy alpha, a photon and its Jacobi equation.
    b = d/H
    f = lambda r: alpha**2-H**2*(b-r)**2
    fp = lambda r: 2*H**2*(b-r)
    def start(X):
        x = X*math.exp(H*emission)
        return [(emission-math.log1p(H*x)/H)/alpha, b-alpha*x,
                1/(alpha*(1+H*x)), -alpha*H*x]
    def geodesic(_, y):
        v,r,p,q = y
        return [p, q, -.5*fp(r)*p*p, fp(r)*p*(q-.5*f(r)*p)]
    ve,re,pe,qe = start(emitter)
    # Signal to smaller X is the outgoing branch dr/dv=f/2.
    # T - log(1+Hx)/H is constant on the OTHER (ingoing) branch.
    # For unit emission frequency a radial outgoing null vector has
    # k^v=2 U^v, k^r=f U^v, including when f<0.
    pr = f(re)*pe
    opts = dict(rtol=2e-12, atol=2e-13, dense_output=True, max_step=.05)
    photon = solve_ivp(geodesic, [0, .9*re/(-pr)], [ve,re,2*pe,pr], **dict(opts, max_step=.1))
    end = math.log(d/(alpha*H*observer))/H
    obs = solve_ivp(geodesic,[emission, end-1e-6],start(observer),**opts)
    from scipy.optimize import brentq
    def mismatch(l):
        v,r,p,q = photon.sol(l)
        if r < obs.y[1,-1]:
            return -1.
        t = brentq(lambda t: obs.sol(t)[1]-r, emission, end-1e-6)
        return obs.sol(t)[0]-v
    # Locate the same spacetime event by solving for equal v at equal r.
    l = brentq(mismatch, 0., photon.t[-1])
    v,r,p,q = photon.sol(l)
    u = brentq(lambda t: obs.sol(t)[1]-r, emission, end-1e-6)
    vo,ro,po,qo = obs.sol(u)
    w = f(r)*po*p-po*q-p*qo
    assert photon.success and obs.success and 0 < r < re < b-alpha/H
    assert abs(vo-v) < 1e-8
    expected = -math.log(math.exp(-H*emission)-H*(emitter-observer))/H
    assert abs(u-expected)<1e-9 and abs(w-math.exp(H*(emission-u)))<1e-9
    # Rotation of the radial ray gives a Jacobi solution of length r.
    # Integrate the second solution from the receiver, rescaling the
    # affine parameter (unit emission to unit reception).
    D = w*r*re*quad(lambda l: photon.sol(l)[1]**-2, 0, l)[0]
    assert abs(D-(1-w)/H)<1e-9
    print(f"alpha={alpha:.6g} reception={u:.9g} ratio={w:.9g} distance={D:.9g}")


if __name__ == "__main__":
    exact()
    for a in (1/32,1/128,1/1024):
        interior(a,1.8,1.2,0.)
        interior(a,1.6,1.4,.6)

