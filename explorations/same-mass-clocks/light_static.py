#!/usr/bin/env python3
"""D259 Track D. The scalar plus clock-direction ('stratified') completion.
matter metric -exp(2f)dt^2+exp(-2f)dx^2, L_f = -(df)^2/(8 pi G). G=c=1.
1 active charge = total energy for a self-gravitating star; 2 light bending and delay;
3 perihelion; 4 two-body velocity terms and alpha1; 5 wave power of a circular binary."""
import numpy as np, sympy as sp
from scipy.integrate import solve_ivp, quad

print("1. Self-gravitating stars, p=K rho^2: scalar charge q and total energy M")
def star(rc, K=1.0, fc=0.0, rtol=1e-11):
    # rescaling: f -> f-f_inf shifts the equations, so shoot on f_c for f(inf)=0
    def rhs(r, y):
        p, f, q, m = y; p = max(p, 0.); rho = np.sqrt(p/K)
        fp = q/r**2
        w = 4*np.pi*r**2*np.exp(-2*f)
        return [-(rho+p)*fp, fp, w*(rho+3*p), w*rho + 0.5*r**2*fp**2]
    ev = lambda r, y: y[0]-1e-14*K*rc**2
    ev.terminal = True; r0 = 1e-5
    q0 = 4*np.pi/3*r0**3*np.exp(-2*fc)*(rc+3*K*rc**2)
    s = solve_ivp(rhs, (r0, 50), [K*rc**2, fc, q0, 4*np.pi/3*r0**3*np.exp(-2*fc)*rc],
                  events=ev, rtol=rtol, atol=1e-16, method='DOP853')
    R = s.t[-1]; p, f, q, m = s.y[:, -1]
    return R, f-(-q/R), q, m + q**2/(2*R)        # exterior field energy q^2/2R
for rc in (1e-3, 3e-2, .15):
    lo, hi = -5., 0.                              # f(infinity)=0 by bisection
    for _ in range(60):
        mid = (lo+hi)/2
        if star(rc, fc=mid)[1] > 0: hi = mid
        else: lo = mid
    R, fi, q, M = star(rc, fc=mid)
    print(f"   rho_c={rc:g}: q/R={q/R:.4f}  q={q:.8f}  M={M:.8f}  q/M-1={q/M-1:.1e}"); assert abs(q/M-1) < 1e-4

print("2. Rays: n = exp(2M/r) in this model, n = 1 in the conformal model")
b, M = 1.0, 1e-6
d = 2*quad(lambda z: 2*M*b/(b*b+z*z)**1.5, 0, np.inf)[0]
print(f"   deflection/(4M/b) = {d/(4*M/b):.8f};  conformal model 0")
print("3. Perihelion factor (2+2gamma-beta)/3, beta and gamma read from the metric")
U, vv = sp.symbols('U v')
g00 = sp.series(-sp.exp(-2*U), U, 0, 3).removeO(); gij = sp.series(sp.exp(2*U), U, 0, 2).removeO()
be = -g00.coeff(U, 2)/2; ga = gij.coeff(U, 1)/2; print("   beta =", be, " gamma =", ga, " factor =", (2+2*ga-be)/3)

print("4. Two-body terms at order v^2: G m1 m2/r [1 + A(v1^2+v2^2) + B v1.v2 + C n.v1 n.v2]")
f, m, e = sp.symbols('f m e')
L = -m*sp.sqrt(sp.exp(2*e*f)-sp.exp(-2*e*f)*e*vv**2)
A = -sp.expand(sp.series(L, e, 0, 3).removeO()).coeff(e, 2).coeff(f, 1).coeff(vv, 2)/m
B, C = sp.Rational(1, 2), -sp.Rational(1, 2)      # retardation of a massless scalar at speed c
al2 = -2*C-1; al1 = -2*B-3-4*ga+al2
print("   A =", A, " B =", B, " C =", C, " => alpha1 =", al1, " alpha2 =", al2, " frame dragging (4+4g+a1)/8 =", (4+4*ga+al1)/8)
assert al1 == -8

print("5. Circular-binary wave power relative to GR (mass quadrupole, scalar field only)")
th, ph = sp.symbols('theta phi'); n = sp.Matrix([sp.sin(th)*sp.cos(ph), sp.sin(th)*sp.sin(ph), sp.cos(th)])
def quadpow(I3):   # f = -(G/2r) n n I''; P = r^2/(4 pi G) int f_t^2; GR: G/5 I3.I3 (traceless)
    q = (n.T*I3*n)[0]/2
    P = sp.integrate(sp.integrate(sp.expand(q**2)*sp.sin(th), (th, 0, sp.pi)), (ph, 0, 2*sp.pi))/(4*sp.pi)
    return sp.simplify(P/sp.Rational(1, 5)/sum(x**2 for x in I3))
print("   ratio =", quadpow(sp.Matrix([[1, 1, 0], [1, -1, 0], [0, 0, 0]])))
print("6. Radial 25 kHz mode of the 10 kg benchmark, if this excluded model had G=G_N")
# monopole wave: density part 1/6 I'' plus pressure part +1/2 I'' = 2/3 I'' ; trace scalar 1/6-1/2=-1/3 I''
Q1_trace = -7.89031e-48/1e-6
print(f"   clock-rate amplitude at 0.2 m = {abs(-2*Q1_trace)/0.2:.2e} (GR: zero, spherical vacuum exterior)")
print("7. Quadratic disformal bending tuned to 4l/h at the solar limb")
l, h = 1476.6, 6.957e8; D = 64*h**3/(3*np.pi*l)
print(f"   needs D = {D:.2e} m^2; at 2 solar radii it gives {4*l/h/16*206265:.3f} arcsec against {2*l/h*206265:.3f} in GR")
