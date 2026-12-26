"""Referee 5: every headline number again, from the action and not from the paper.

Written before opening the authors' own scripts.
"""
import numpy as np
from scipy.integrate import quad

G, c, hbar, kB, u = 6.67430e-11, 2.99792458e8, 1.054571817e-34, 1.380649e-23, 1.66053907e-27
pi = np.pi
H0 = 67.9e3 / 3.0856776e22

print("LIGO.  Weight exp(-alpha/8 int (box h)^2) on the two wave polarisations, so")
print("<box h box h> = (4/alpha) P.  Mode sum with friction 2 H0, by direct integration:")


def omega_gw(ainv, f):
    w = 2 * pi * f
    # units w = 1; large eta stands in for H0 and is scaled out (integral ~ 1/eta)
    e = 1e-3
    I = sum(quad(lambda k: k * k / ((k * k - 1)**2 + 4 * e * e), a, b, limit=500)[0]
            for a, b in ((0, .9), (.9, .999), (.999, 1.001), (1.001, 1.1), (1.1, np.inf)))
    res = I * e                                     # -> pi/4
    hh = 4 * ainv * 2 / (2 * pi**2) * res / (H0)    # two-sided <h_ij h_ij>(w), seconds
    rho = c**2 / (32 * pi * G) * w**2 * hh * w / pi  # d rho / d ln w, J/m^3
    return rho / (3 * H0**2 * c**2 / (8 * pi * G)), res


o, res = omega_gw(1., 25.)
print(f"   mode integral {res:.4f} (pi/4 = {pi/4:.4f});"
      f" Omega/(1/alpha) = {o:.4e}, closed form {(2*pi*25)**3/(12*pi**2*H0**3):.4e}")
caps = {k: v / o for k, v in (("uniform", 7.5e-10), ("log-uniform", 2.6e-10))}
for k, v in caps.items():
    print(f"   {k}: 1/alpha <= {v:.3e}")
Om = .31
age = quad(lambda a: 1 / np.sqrt(Om / a**3 + 1 - Om), 0, 1)[0]
part = lambda z: quad(lambda a: 1 / np.sqrt(Om / a**3 + 1 - Om), 1 / (1 + z), 1)[0] / age
print(f"   real expansion: waves add as int a dt = {age:.3f}/H0, paper's formula has 0.5/H0:"
      f" its cap is {'safe' if age > .5 else 'too strict'} by {age/.5:.2f}")
print(f"   share made since redshift 1: {part(1):.2f}, since redshift 3: {part(3):.2f}")

print("Pathfinder.  Static scalar action: invert the 2x2 matrix, white in time.")
rng = np.random.default_rng(1)
for x in (.5, .05, 3.):
    al, be = 1., (1 - x) / 3
    M = np.array([[6 * al - 16 * be, -2 * al + 8 * be], [-2 * al + 8 * be, 2 * al - 4 * be]])
    D = 4 * np.linalg.inv(M)[1, 1]
    print(f"   x={x}: 4 k^4 <PhiPhi> = {D:.4f}, (3a-8b)/(a(a-3b)) = {(3*al-8*be)/(al*(al-3*be)):.4f},"
          f" times (a-b) = {D*(al-be):.4f}")
xs = np.logspace(-3, 3, 200001)
print(f"   least (alpha-beta)*D = {np.min((2+xs)*(1+8*xs)/(9*xs)):.5f}, 25/9 = {25/9:.5f}")
S = (1.74e-15)**2
for nm, R in (("sphere of equal volume", .046 * (3 / (4 * pi))**(1 / 3)),):
    # <1/r> over a ball by Monte Carlo, and the cross term with the real formula
    n = 400_000
    def ball(n):
        v = rng.normal(size=(n, 3)); v /= np.linalg.norm(v, axis=1)[:, None]
        return R * v * rng.random(n)[:, None]**(1 / 3)
    r = ball(n) - ball(n)
    d = np.linalg.norm(r, axis=1)
    self_ = np.mean((1 - r[:, 0]**2 / d**2) / d)
    r[:, 0] += .376
    d = np.linalg.norm(r, axis=1)
    cross = np.mean((1 - r[:, 0]**2 / d**2) / d)
    cap = S / (2 * c**3 / (16 * pi) * (self_ - cross))
    print(f"   {nm}, R={R*1e3:.1f} mm: D <= {cap:.3e}")
q = rng.random((n, 3)) - rng.random((n, 3))
q *= .046
d = np.linalg.norm(q, axis=1)
cube = S / (2 * c**3 / (16 * pi) * np.mean((1 - q[:, 0]**2 / d**2) / d))
print(f"   cubes of 46 mm: D <= {cube:.3e}")
amb = 25 / 9 / cap

print("Heat.  Least int |grad m|^2 for mass 1 in a ball of radius 1: 45/4pi =", round(45 / 4 / pi, 4))
r = np.linspace(0, 1, 200001)
trap = lambda y: np.sum((y[1:] + y[:-1]) / 2 * np.diff(r))
for nm, f, g in (("parabola", 1 - r**2, -2 * r), ("cone", 1 - r, -1 + 0 * r), ("cos^2", np.cos(pi*r/2)**2, -pi/2*np.sin(pi*r))):
    print(f"   {nm}: {trap(4*pi*r*r*g*g) / trap(4*pi*r*r*f)**2:.4f}")
K = 8 * pi**2 * G**2 / c**3
heat = lambda amb, a: hbar**2 * K * amb * 45 / (4 * pi * a**5)
for nm, A in (("LIGO uniform", 2 / 3 / caps["uniform"]), ("LIGO log-uniform", 2 / 3 / caps["log-uniform"]), ("Pathfinder", amb)):
    print(f"   {nm}: alpha-beta >= {A:.2e}; {heat(A,3e-10):.3g} W/kg at 3 A, {heat(A,1e-10):.3g} at 1 A;"
          f" /1e-10 = {heat(A,3e-10)/1e-10:.2g}, {heat(A,1e-10)/1e-10:.2g};"
          f" blur radius {3e-10*(heat(A,3e-10)/1e-10)**.2:.2e} m, Gaussian width"
          f" {(heat(A,1.)*(4*pi/45)*3/(16*pi**1.5)/1e-10)**.2:.2e} m")
A = 2 / 3 / caps["uniform"]
P = heat(A, 3e-10)
print(f"   copper at room temperature: {P/385:.2f} K/s; CUORE 3 uW/742 kg = {3e-6/742:.1e}: factor {P/(3e-6/742):.1e}")
print(f"   the 17 kg stage would make {17*P/1e3:.1f} kW (LIGO), {17*heat(amb,3e-10)*1e9:.0f} nW (Pathfinder); it showed {17*15e-3:.2f} nW")
mcu = 63.546 * u
rate = 2 * K * A * mcu**2 / (4 / 3 * pi * 2.7e-29)
print(f"   it comes as at least {rate:.1f} kicks a second per copper atom at 3 A, {P*mcu/rate/kB:.2f} K each,"
      " so free atoms are lost rather than warmed")
need = P / 1e-10 * caps["uniform"]
print(f"   heat alone asks for 1/alpha >= {need:.1e} at 3 A, against the published window 1e-71 to 1e-67")

print("Sodium, mean cluster.")
m, R, v, L, dg = 172e3 * u, 4.1e-9, 160., .983, 133e-9
T, s = 2 * L / v, 6.62607e-34 / (m * v) * L / dg
V = 4 / 3 * pi * R**3
t = T * (1 - 2 * R / s)
loss = 2 * K * A * m * m / V * t
print(f"   T={T*1e3:.2f} ms, s={s*1e9:.0f} nm, t_apart/T={t/T:.3f}; loss exponent {loss:.0f}; /0.34 = {loss/.34:.0f}")
w25 = 2 * K * A * m * m / dg**3 * T
print(f"   133 nm cubed: {.34/w25:.1f} left; 1 MDa at 25 m/s: short by {w25/.34*(1000/172)**2*160/25:.0f}")
