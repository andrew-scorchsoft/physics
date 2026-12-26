"""Least glow of empty space if gravity is a classical field with noise equal to
hbar|response| (emission = absorption, noise and read-out error uncorrelated).

Model: H_int = int T00 Phi, response chi = -4 pi G / k^2 (Newton, fixed in one frame),
noise S(omega,k) = hbar 4 pi G / k^2 for omega, k below a cut-off.  Matter: photons.

Two routes to the energy given out per volume and time:
  A. spectral density of T00 on the vacuum, rho(omega,k) = k^4/(60 pi)
  B. Monte Carlo sum over real photon pairs, with amplitudes built from polarisations.
Run: OMP_NUM_THREADS=1 python glow.py   (about 5 seconds)
"""
import numpy as np
rng = np.random.default_rng(1)

def pol(n):
    """two real transverse polarisation vectors for unit vectors n, shape (N,3)"""
    a = np.where(np.abs(n[:, :1]) < 0.9, np.array([[1., 0, 0]]), np.array([[0, 1., 0]]))
    e1 = np.cross(n, a); e1 /= np.linalg.norm(e1, axis=1)[:, None]
    return e1, np.cross(n, e1)

def pair_sum(q1, q2):
    """sum over polarisations of |<q1 q2|T00|0>|^2, relativistic norm, hbar=c=1.
    T00 = (E^2+B^2)/2.  E -> i w e,  B -> i q x e, so amplitude = -(E1.E2 + B1.B2)."""
    w1 = np.linalg.norm(q1, axis=1); w2 = np.linalg.norm(q2, axis=1)
    tot = 0
    for e1 in pol(q1 / w1[:, None]):
        for e2 in pol(q2 / w2[:, None]):
            amp = w1 * w2 * np.sum(e1 * e2, 1) + np.sum(np.cross(q1, e1) * np.cross(q2, e2), 1)
            tot = tot + amp**2
    return tot, w1, w2

# --- check rho00,00(omega,k) = k^4/(60 pi) by boosting two-body phase space
print("spectral density of T00 for photons, ratio to k^4/(60 pi):")
for om, k in [(1.0, 0.3), (1.0, 0.7), (2.0, 1.9)]:
    N = 200000; s = om**2 - k**2; g = om / np.sqrt(s); b = k / om
    c = rng.uniform(-1, 1, N); ph = rng.uniform(0, 2*np.pi, N); q = np.sqrt(s) / 2
    x, y, z = q*np.sqrt(1-c*c)*np.cos(ph), q*np.sqrt(1-c*c)*np.sin(ph), q*c
    q1 = np.stack([x, y, g*(z + b*q)], 1); q2 = np.stack([-x, -y, g*(-z + b*q)], 1)
    m, _, _ = pair_sum(q1, q2)
    rho = 0.5 * m.mean() / (8*np.pi)          # 1/2 for identical photons, 1/(8 pi) phase space
    print(f"  omega={om}, k={k}:  {rho/(k**4/(60*np.pi)):.4f}")

# --- W in units of G Lambda^7 (hbar=c=1), cut at omega<1 (then k<1 too)
WA = 1 / (2100 * np.pi**3)
N = 4_000_000
q1 = rng.uniform(-1, 1, (N, 3)); q2 = rng.uniform(-1, 1, (N, 3))   # box volume 2^6
m, w1, w2 = pair_sum(q1, q2); k2 = np.sum((q1+q2)**2, 1); om = w1 + w2
f = 0.5 * m / (4*w1*w2) / (2*np.pi)**6 * (4*np.pi/k2) * om * (om < 1) * 64
print(f"W/(G Lambda^7): spectral route {WA:.4e},  pair sum {f.mean():.4e} +- {f.std()/N**.5:.1e}")

# --- numbers (CODATA hbar, G, c;  sources of the rest are in REPORT.md)
hb, G, c, kB = 1.054571817e-34, 6.67430e-11, 299792458., 1.380649e-23
coef = WA * hb**2 * G / c             # W[J m^-3 s^-1] = coef / l^7, with l = c/omega_max
print(f"hbar^2 G/c = {hb**2*G/c:.3e} SI,  W = {coef:.2e} / l^7  W/m^3 (l in metres)")
W = lambda l: coef / l**7
T = 2.72548; a = np.pi**2 * kB**4 / (15 * hb**3 * c**3)
ucmb = a * T**4; age = 13.80e9 * 365.25 * 86400
print(f"CMB energy density {ucmb:.3e} J/m^3, age {age:.3e} s, ceiling u/t = {ucmb/age:.2e} W/m^3")
lmin = (coef / (ucmb/age))**(1/7)
print(f"cut-off length must exceed {lmin*1e9:.1f} nm (highest photon energy total {hb*c/lmin/1.602177e-19:.0f} eV)")
beta = 3.372e-3 / 2.728
lmax = 52e-6 / beta
print(f"Sun's speed in the CMB frame {beta:.3e} c; Newton at 52 um then needs l < {lmax*100:.1f} cm")
for l in [1e-15, 1e-10, lmin, 1e-8, 1e-5, 52e-6, lmax]:
    print(f"  l = {l:8.2e} m   W = {W(l):9.2e} W/m^3   W*age/u_CMB = {W(l)*age/ucmb:9.2e}")

# --- general cut-offs: wavenumber below K, frequency below Om
def Wgen(K, Om, n=4000):
    w = (np.arange(n)+.5)/n*Om
    return np.sum(w*np.minimum(w, K)**5/5)*Om/n/(60*np.pi**3)
print("check K=Om:", Wgen(1, 1)/WA, "; no frequency cut-off -> grows as Om^2:",
      [round(float(Wgen(1, x)/WA), 1) for x in (1, 10, 100)])
