"""D259 open controls for the tidal sum rule  lambda = I * <1/omega^2>,  omega_min^2 <= I/lambda <= <omega^2>.
Units G = M = R = 1 unless stated. These cases were known before the freeze; they are not holdouts."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import spherical_jn

def lane_emden(n):
    e = 1e-6
    f = lambda x, y: [y[1], -max(y[0], 0.0)**n - 2*y[1]/x]
    ev = lambda x, y: y[0]
    ev.terminal = True; ev.direction = -1
    s = solve_ivp(f, [e, 50], [1-e*e/6, -e/3], events=ev, rtol=1e-11, atol=1e-13, dense_output=True)
    x1 = s.t_events[0][0]
    return s.sol, x1, -x1*x1*s.sol(x1)[1]

def polytrope(n):
    """returns I/MR^2, k_apsidal (lambda = 2k/3 R^5/G), |W|/(GM^2/R)"""
    sol, x1, m1 = lane_emden(n)
    g = lambda x, y: [x**4*max(sol(x)[0], 0.0)**n]
    r4 = solve_ivp(g, [1e-6, x1], [0], rtol=1e-10, atol=1e-13).y[0, -1]
    r2mean = r4/m1/x1**2
    # Clairaut-Radau: x eta' + 6 D (eta+1) + eta(eta-1) = 6,  D = rho/mean rho
    def rad(x, y):
        th, dth = sol(x)
        D = max(th, 0.0)**n/(-3*dth/x)
        return [(6-6*D*(y[0]+1)-y[0]*(y[0]-1))/x]
    eta = solve_ivp(rad, [1e-5, x1*(1-1e-9)], [0.0], rtol=1e-10, atol=1e-12).y[0, -1]
    if n == 0: eta = 0.0
    k = (3-eta)/(2*(2+eta))
    return 2*r2mean/3, k, 3/(5-n)

print("polytrope: I/MR2, k2(geophysical)=2k, I/lambda, <omega^2>=(4/5)|W|/<Mr2>")
for n in (0, 1):
    I, k, W = polytrope(n)
    lam = 2*k/3
    print(n, round(I, 6), round(2*k, 6), round(I/lam, 6), round(0.8*W/(1.5*I), 6))
# Kelvin f-mode, n=0: omega^2 = 4/5
# homogeneous incompressible elastic ball, no self-gravity, units mu/(rho R^2)
# static: k2 -> (3/2)(2 rho g R/19 mu) gives lambda = (4 pi/57) rho^2 R^7/mu ; I = (8 pi/15) rho R^5
print("elastic ball I/lambda (mu/rho R^2):", (8/15)/(4/57), " <omega^2>:", 10.0)
# lowest l=2 spheroidal mode, incompressible: solve 2x2 traction-free determinant numerically
def det(z, l=2):
    j = lambda x: spherical_jn(l, x); dj = lambda x: spherical_jn(l, x, True)
    # u = grad(r^l Y) A + curl curl (r j_l(z r) Y) B ;  U radial, V tangential (u = U Y rhat + V grad1 Y)
    h = 1e-5
    U = [lambda r: l*r**(l-1), lambda r: l*(l+1)*j(z*r)/r]
    V = [lambda r: r**(l-1),   lambda r: (j(z*r)+z*r*dj(z*r))/r]
    d = lambda f: (f(1+h)-f(1-h))/(2*h)
    # pressure from A part: p = rho omega^2 r^l -> stress -p + 2 mu U'
    srr = [-z*z + 2*d(U[0]), 2*d(U[1])]
    srt = [d(V[i]) - V[i](1) + U[i](1) for i in (0, 1)]
    return srr[0]*srt[1]-srr[1]*srt[0]
z = brentq(det, 2.3, 3.0)
print("elastic ball lowest mode omega^2:", z*z, " (omega R/v_s =", z, ")")
