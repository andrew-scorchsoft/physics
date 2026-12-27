"""What a delay in the pull does to a body that moves through the cosmic frame.

If g2(w) = 1 + i w T + ..., each part of the body is pulled towards where the rest of it was a time T ago.
Self-force, by Fourier:  a = -(4 pi G/3) <rho> T v,   <rho> = int rho^2 / int rho   (mass-weighted density).
Checked two other ways: overlapping uniform spheres, and a random set of points with the full delay kernel.
Flat filter (T = 0): next term Im g2 = 40 (w tau)^3.
"""
import numpy as np
G = 6.6743e-11; c = 299792458.; hb = 6.582119569e-16
print("CHECK, uniform sphere, G = M = R = 1, speed v, delay kernel h(t) of 1/(1-i w tau)^4 (T = 4 tau)")
rng = np.random.default_rng(3); n = 400000
def ball(n): x = rng.normal(size=(n, 3)); return x/np.linalg.norm(x, axis=1)[:, None]*rng.random(n)[:, None]**(1/3)
def field(x):                                                   # exact field of the unit ball
    r = np.linalg.norm(x, axis=1); return -x*np.where(r < 1, 1, 1/np.maximum(r, 1)**3)[:, None]
for vt in (.01, .03):
    x = ball(n); d = rng.gamma(4, 1, n)*vt                       # delay times v
    dx = np.zeros((n, 3)); dx[:, 0] = d
    f = field(np.vstack([x+dx, -x+dx])); m = f[:, 0].mean(); e = f[:, 0].std()/np.sqrt(2*n)
    # antithetic pairs cancel the big part
    q = (field(x+dx)[:, 0]+field(-x+dx)[:, 0])/2
    print(f"  v tau = {vt}: force/M = {q.mean():.5f} +- {q.std()/np.sqrt(n):.5f};  formula -(4 pi/3) rho 4 v tau = {-4*vt:.5f}")
rho_ns = 5e17
def rate(rho, T): return 4*np.pi*G/3*rho*T
print("\nmass-weighted density of a 1.4 Msun, 12 km star taken as 5e17 kg/m^3 (uniform would be %.1e)" % (1.4*1.989e30/(4/3*np.pi*12e3**3)))
yr = 3.156e7
print(" 1/tau (eV)   T = 4 tau (s)   stopping time of a neutron star (yr)   deceleration at 370 km/s (m/s^2)")
for E in (1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e9, 1e11, 1e12):
    T = 4*hb/E; r = rate(rho_ns, T); print(f"  {E:7.0e}     {T:9.2e}      {1/r/yr:9.2e}      {r*3.7e5:9.2e}")
print("\nWhat a bound on a star's deceleration a at speed v says: 1/T > (4 pi G/3) rho v/a")
for a in (1e-10, 1e-12, 1e-13): T = a/(4*np.pi*G/3*rho_ns*3.7e5); print(f"  a < {a:.0e}: T < {T:.1e} s, hbar/T > {hb/T:.1e} eV")
print("\nFlat filter: a = (4 pi G/5) 40 tau^3 v^3 <|grad rho|^2>/<rho>, |grad rho|^2/rho ~ 3 rho/(R d), R = 12 km, skin d = 100 m")
for E in (1e1, 1e3, 1e5): t = hb/E; print(f"  1/tau = {E:.0e} eV: a = {4*np.pi*G/5*40*t**3*3.7e5**3*3*rho_ns/(12e3*100):.1e} m/s^2")
