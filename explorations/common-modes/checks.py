"""Cross-check analytical examples in the two papers and the starting studies.
Python with SciPy, NumPy, mpmath and SymPy. No datasets or prospective tests.
"""
from math import exp, log, pi, sqrt

import mpmath as mp
import numpy as np
import sympy as sy
from scipy.integrate import quad
from scipy.linalg import eigvalsh


def prior():
    # F17: both endpoints constrain the finite energy construction.
    x = np.array([1., 2., 4.])
    y = .8*x
    d, cap = .25, 6.
    K0 = d*(y[:, None]+y[None, :])
    G0 = d*np.ones((3, 3))
    ff = d**2*np.outer(y, y)
    tau, tau_cap = [-eigvalsh(A, np.diag(dg))[0] for A, dg in
                    [(K0-ff, y), (cap*G0-K0-ff/(cap-x[-1]), cap-y)]]
    assert abs(1/(1+d+tau)-.71144908556957) < 1.e-12
    t = max(0, tau, tau_cap)
    V = np.linalg.cholesky(G0+t*np.eye(3)).T
    T = np.linalg.inv(V)
    g, K = T.T @ (d*y), T.T @ (K0+t*np.diag(y)) @ T
    for xi, yi in zip(x, y):
        H = np.block([[np.array([[xi]]), g[None,:]], [g[:,None], K]])
        ev, vec = np.linalg.eigh(H)
        assert ev.min() > -1.e-10 and ev.max() < cap+1.e-10
        assert abs(sum(vec[0, abs(ev-yi)<1.e-10]**2)-1/(1+d+t)) < 1.e-10
    print('F17 uncapped / capped',1/(1+d+tau),1/(1+d+t))
    # F18: direct bulk normalisation and static + continuum optimum.
    assert abs(quad(lambda k: 2/pi/(k*k+4),0,np.inf)[0]-.5)<1.e-12
    with mp.workdps(50):
        s = mp.mpf(10)**20
        O = mp.exp(-2*mp.log(10)/mp.pi*(mp.atan(3/s)-mp.atan(1/s)))
        R = (s-1)*(s-2)/((s+1)*(s+2))*O
        assert abs((1-R)*s/2-(3+2*mp.log(10)/mp.pi)) < mp.mpf('1e-17')
        print('F18 joint cost',float((1-R)*s/2))
    # G41: differentiate the full force outside a ring and recheck its
    # sign at both sides of the universal sharpness test.
    def slope(q, z, m):
        def force(R):
            def point(theta):
                u = R-q*mp.cos(theta)
                s = mp.sqrt(R**2+q*q-2*R*q*mp.cos(theta)+z*z)
                return R**2*u*(1+m*s)*mp.exp(-m*s)/s**3
            return mp.quad(point, [0,mp.pi])
        return mp.diff(force, 1)/force(1)-3*z*z/(1+z*z)
    with mp.workdps(26):
        for q, z, m, sign in [('0.01','0.35',0,1),('0.01','0.33',0,-1),
                              ('0.7','0.1',3,-1)]:
            assert sign*slope(mp.mpf(q),mp.mpf(z),m) > 0
    print('G41 speed ceiling',sqrt(.5)*(104/101)**.75)


def clock():
    # Exact affine eigenvector and determinant including complex coupling.
    a, s, b, c, h, x = sy.symbols('a s b c h x', real=True, positive=True)
    H = sy.Matrix([[x,-a*s*c-sy.I*h,-s*b],
                   [-a*s*c+sy.I*h,2*a*c,b],[-s*b,b,a*x]])
    v = sy.Matrix([1,s,(a*s*(x-c)-sy.I*h)/b])
    def normal(y):
        return sy.simplify(sy.expand(y).subs(s**2, (1-a)/a))
    assert all(normal(y)==0 for y in (H-a*x*sy.eye(3))*v)
    assert normal(H.subs(x,1).det()-a**2*(2*c-(1-a)*c**2)+a*h**2+b**2)==0
    tail = 1/(4*pi)**2
    conf = sqrt(2*log(400)/30000)
    weight = (.875-.01-conf-tail)/(1-tail)
    assert weight > .843 > .8+6/400
    print('Clock lower / ceiling', weight, .8+6/400)


def field():
    # R=rho_0=g=1. Distance densities vs radial solution,
    # repeated by integrating the potential throughout the ball.
    for m in [.05, .5, 1, 4, 20, 80]:
        S = (1-1/m+(1+1/m)*exp(-2*m))/(2*m**2)
        by_cap = .5*quad(lambda r:r*(1-r/2)*exp(-m*r),0,2)[0]
        U = .5*quad(lambda r:r*(1-r/2)**2*(1+r/4)*exp(-m*r),0,2)[0]
        def interior(r):
            return (1-(1+m)*exp(-m)*np.sinh(m*r)/(m*r))/m**2
        radial = 1.5*quad(lambda r:r*r*interior(r),0,1)[0]
        assert 0<U<S and abs(U-radial)<1.e-10 and abs(S-by_cap)<1.e-10
    print('Surface geometry, ratio at mR = 80', U/S)
    u = V = .001
    B = .002*(V/sqrt(1-V**2)/(1-u*V)+u/(1-u*V)**2)
    assert B**2*1.e-6 < 1.61e-17
    print('Illustrative E/M ceiling',B**2*1.e-6)
    # On-shell source energy vs full ODE at each momentum.
    from scipy.integrate import solve_ivp
    for m in [1.,3.,8.]:
        k = .3
        om = sqrt(k*k+m*m)
        # h(s) = sin(s)^4 on [0,pi], zero outside. C^3 suffices here.
        def drive(t):
            z = m*t
            return 3*((-12*np.sin(z)**2*np.cos(z)**2 + 4*np.sin(z)**4)
                      -(k/m)**2*np.sin(z)**4)
        sol = solve_ivp(lambda t,y:[y[1],-om**2*y[0]-drive(t)],
                        (0,pi/m), [0.,0.], rtol=1.e-11,atol=1.e-13)
        assert sol.success
        val, vel = sol.y[:,-1]
        A = sum(phase*quad(lambda s:np.sin(s)**4*f(s*om/m),0,pi)[0]
                for phase,f in [(1,np.cos),(1j,np.sin)])
        assert abs(vel**2+om**2*val**2-9*abs(A/m)**2)<1.e-9


if __name__ == '__main__':
    prior()
    clock()
    field()
