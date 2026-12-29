"""D259 track E. What internal frequencies change at fixed mass: the static tidal response.

Checks the inequality  k2 <= 2 G M<r^2> / (R^5 w1^2) = 3 (I/MR^2) (GM/R^3) / w1^2   (k2 = geophysical Love number)
and the ground-state noise ceiling, by routes that do not share the sum-rule proof. Runs in a few seconds.
"""
import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq
from scipy.special import spherical_jn
from scipy.integrate import solve_ivp

print("1. QUANTUM GROUND STATE (hbar=m=1), V = r^2/2 + g r^4, probe F = r^2 P2 (E = diag(-1,-1,2))")
print("     g     w1      m1/<r^2>  chi_sum   chi_direct   chi/bound   <F^2>/ceiling")
N, L = 4000, 9.0
r = np.linspace(0, L, N + 2)[1:-1]; h = r[1] - r[0]
for g in (0.0, 0.1, 1.0, 10.0):
    def spec(l, k):
        d = 1/h**2 + l*(l+1)/(2*r**2) + r**2/2 + g*r**4
        return eigh_tridiagonal(d, -0.5/h**2*np.ones(N-1), select='i', select_range=(0, k-1))
    e0, u0 = spec(0, 1); e2, u2 = spec(2, 60)
    u0 = u0[:, 0]
    amp = (u2.T @ (r**2*u0))**2/5                     # |<n|F|0>|^2, angular factor 1/5
    w = e2 - e0[0]; r2 = np.sum(u0**2*r**2)
    m1, chi, m0 = np.sum(w*amp), np.sum(2*amp/w), np.sum(amp)
    # direct static response: solve the first-order equation, no mode sum
    from scipy.linalg import solve_banded
    ab = np.zeros((3, N)); ab[0, 1:] = ab[2, :-1] = -0.5/h**2
    ab[1] = 1/h**2 + 3/r**2 + r**2/2 + g*r**4 - e0[0]
    direct = 2*np.dot(r**2*u0, solve_banded((1, 1), ab, r**2*u0))/5
    print(f"  {g:5.1f}  {w[0]:7.4f}  {m1/r2:.5f}  {chi:.6f}  {direct:.6f}   {chi*w[0]**2/(2*r2):.5f}     {m0/np.sqrt(r2*chi/2):.5f}")

print("\n2. FLUID SPHERES (published k2 or closed form against the bound)")
print(f"  uniform fluid: k2 = 3/2, w1^2 = 4/5  -> bound {3*0.4/0.8:.4f}")
print(f"  n=1 polytrope: k2 = 15/pi^2-1 = {15/np.pi**2-1:.5f}; w1^2 = 1.505 (1408.3789v2 Table II) -> bound "
      f"{2*(1-6/np.pi**2)/1.505:.5f}")

print("\n3. INCOMPRESSIBLE ELASTIC SPHERE, no self-gravity in the restoring force (small body)")
# interior l=2: u = grad(A r^2 Y) + curl curl(r B j2(kr) Y); traction-free: toroidal-free 2x2 determinant.
# Displacement U = 2A r + 6B j2(kr)/r, V = A r + B (j2 + kr j2')/r ; pressure p = rho w^2 A r^2 (mu=rho=R=1, w=k)
def det(k):
    r0 = 1.0; e = 1e-5
    j = lambda x: spherical_jn(2, x)
    U = [lambda r: 2*r, lambda r: 6*j(k*r)/r]
    V = [lambda r: r, lambda r: (j(k*r) + k*r*spherical_jn(2, k*r, True))/r]
    D = lambda f: (f(r0+e) - f(r0-e))/(2*e)
    p = [k**2, 0.0]
    M = [[-p[i] + 2*D(U[i]), D(V[i]) - V[i](r0) + U[i](r0)] for i in (0, 1)]
    return M[0][0]*M[1][1] - M[0][1]*M[1][0]
ks = np.linspace(0.5, 6, 400); vals = [det(k) for k in ks]
k1 = [brentq(det, a, b) for a, b, x, y in zip(ks, ks[1:], vals, vals[1:]) if x*y < 0][0]
print(f"  lowest quadrupole root w1 R/c_t = {k1:.4f}")
print(f"  Kelvin static k2 = (3/19) rho g R/mu = {3/19:.4f}; bound (6/5)/{k1:.3f}^2 = {1.2/k1**2:.4f}; ratio {3/19/(1.2/k1**2):.3f}")

print("\n4. REAL BODIES (non-rotating idealisation)")
G = 6.67430e-11
def Tmin(k2, inertia, GM, R): return 2*np.pi*np.sqrt(k2*R**3/(3*inertia*GM))
GMe, Re = 3.986004e14, 6.371e6
print(f"  Earth: 0S2 at 309 uHz, I=0.3307 -> k2 ceiling {3*0.3307*GMe/Re**3/(2*np.pi*309e-6)**2:.3f}, measured 0.301")
GMm, Rm = 4.9028e12, 1.7374e6
for k in (0.02416, 0.0235):
    print(f"  Moon: k2={k}, I=0.3927 -> lowest quadrupole mode period at least {Tmin(k,0.392728,GMm,Rm):.0f} s")

print("\n5. BENCHMARK SPHERE (10 kg, 0.1 m), shear speed taken as 3000 m/s")
M, R, c, hb, kB = 10., .1, 299792458., 1.054571817e-34, 1.380649e-23
ct = 3000.; w1 = k1*ct/R; rho = M/(4/3*np.pi*R**3)
k2 = 3/19*rho*(G*M/R**2)*R/(rho*ct**2); lam = k2*R**5/(3*G)
src, a = G*M/c**2, 0.3
tide = k2*src*R**2/a**3
# F = Q_ij E_ij/2 with E=diag(-1,-1,2): F = (3/2) Q_zz ; static response of F is lam*E^2/2 = 3 lam
def clock(varF, d): return 1.5*G*(2/3*np.sqrt(varF))/(d**3*c**2)
zp = np.sqrt(0.5*hb*w1*3*lam); zp2 = zp**2
cap = np.sqrt(0.5*hb**2*2*M*0.6*R**2 * 3*lam/2)   # sqrt(m1 m_-1), m1 = hbar^2 M<r^2>, m_-1 = chi/2
th = kB*300*3*lam
print(f"  k2 = {k2:.2e}, w1/2pi = {w1/2/np.pi:.0f} Hz")
print(f"  induced clock shift at surface from a 10 kg neighbour at 0.3 m: {tide:.1e}")
print(f"  ground-state quadrupole clock noise at 0.2 m (rms): one mode {clock(zp2,.2):.1e}, ceiling {clock(cap,.2):.1e}")
print(f"  300 K quadrupole clock noise at 0.2 m (rms): {clock(th,.2):.1e}; monopole shift is {G*M/.2/c**2:.1e}")
