"""Claim C against real boosts. Run: python3 claim_c.py  (needs numpy)."""
import math
import numpy as np

PLANCK, HBARC = 1.616e-35, 1.97327e-7          # m, eV m
WOLFRAM = 1e-93                                # m, arXiv:2004.08210 sec. 8.20

def ball(h):
    """Volume of a rapidity ball: pi (sinh 2h - 2h)."""
    return math.pi * (math.sinh(2*h) - 2*h) if h > 1e-3 else 4*math.pi*h**3/3

print("1. Ball volume: numerical integral of 4 pi sinh^2 against the formula")
for h in (0.5, 1, 3, 6):
    x = (np.arange(400000) + .5) * h / 400000
    print(f"   h={h}: {4*math.pi*np.sum(np.sinh(x)**2)*h/400000:.6f}  {ball(h):.6f}")

print("\n2. Claim C's counting bound by a second route: Monte Carlo.")
print("   Drop V links uniformly in the h ball; mean number within d=1 of a deep observer")
rng = np.random.default_rng(1)
h, n = 3.0, 4_000_000
u = np.sort(rng.random(n))
grid = np.linspace(0, h, 200001)
r = np.interp(u, (np.sinh(2*grid) - 2*grid)/(math.sinh(2*h) - 2*h), grid)
c = rng.uniform(-1, 1, n)
for obs in (0.0, 1.0, 2.0, 3.0):
    cosh = np.cosh(r)*math.cosh(obs) - np.sinh(r)*math.sinh(obs)*c
    print(f"   observer at {obs}: fraction {np.mean(cosh < math.cosh(1)):.5f}, "
          f"formula {ball(1)/ball(h):.5f}")
print("   (an observer at the edge sees fewer, so the bound is conservative)")

print("\n3. Links per event, c=1, d=1, and what it means")
cases = [
         ("electron 2.3 PeV (Crab, inferred)", 2.3e15, 0.511e6),
         ("electron 5.1 PeV (Crab flare, inferred)", 5.1e15, 0.511e6),
         ("iron nucleus 2.44e20 eV", 2.44e20, 56*0.9315e9),
         ("proton 1e20 eV (if a proton)", 1e20, 0.93827e9),
         ("proton 3.2e20 eV (if a proton)", 3.2e20, 0.93827e9),
         ("neutrino 110 PeV, m<0.45 eV", 1.1e17, 0.45),
         ("neutrino 220 PeV, m<0.45 eV", 2.2e17, 0.45)]
for name, E, m in cases:
    g = E/m; h = math.acosh(g); V = ball(h)/ball(1)
    lam = HBARC/E                              # reduced de Broglie wavelength
    b4 = V/4; vol = b4**.25; surf = b4**(1/3)  # block sides, 4 links per event
    print(f"   {name}: gamma={g:.2e} h={h:.1f} links={V:.1e} | block events={b4:.1e}, "
          f"side {vol:.1e} (all links) to {surf:.1e} (surface links)")
    print(f"        side at Planck spacing {vol*PLANCK:.1e} to {surf*PLANCK:.1e} m; "
          f"at 1e-93 m {surf*WOLFRAM:.0e} m; wavelength {lam:.1e} m; wavelength/Planck {lam/PLANCK:.1e}")

def hmax(k):
    lo, hi = 0, 60
    for _ in range(200):
        mid = (lo+hi)/2
        lo, hi = (mid, hi) if ball(mid)/ball(1) < k else (lo, mid)
    return lo
for k in (4, 100):
    print(f"   read literally, {k} links per event allows boosts only to gamma={math.cosh(hmax(k)):.1f}")
print(f"   smallest spacing seen by photons: lattice wave -a^2 k^4/12 against Auger's -1e-58 /eV^2: "
      f"a < {math.sqrt(12e-58)*HBARC:.1e} m = {math.sqrt(12e-58)*HBARC/PLANCK:.2f} Planck lengths")

print("\n4. A plain cubic lattice in 3+1: least time (in steps) before some pair of points")
print("   lies within rapidity 1 of an observer with rapidity h")
def least_t(h, nvec, tmax=200000):
    u0, us = math.cosh(h), math.sinh(h)*np.asarray(nvec)
    off = np.array(np.meshgrid(*[range(-1, 3)]*3, indexing="ij")).reshape(3, -1).T
    v = us/u0
    for t in range(1, tmax):
        base = np.floor(v*t)
        # points within rapidity 1 lie within about t*e/(cosh h) of the track
        R = int(math.ceil(1.6*t*math.e/u0)) + 1
        g1 = np.arange(-R, R+2)
        p = np.array(np.meshgrid(g1, g1, g1, indexing="ij")).reshape(3, -1).T + base if R > 1 else off + base
        s2 = t*t - (p*p).sum(1)
        ok = s2 > 0
        if ok.any():
            q = p[ok]
            ch = (t*u0 - q@us)/np.sqrt(s2[ok])
            if ch.min() < math.cosh(1): return t
    return None
rng = np.random.default_rng(2)
for h in (2, 3, 4, 5):
    ax = least_t(h, (1, 0, 0)); rs = []
    for _ in range(12):
        k = rng.normal(size=3); rs.append(least_t(h, k/np.linalg.norm(k)))
    print(f"   h={h} gamma={math.cosh(h):.0f}: along an axis {ax} (e^(2h-2)/2={math.exp(2*h-2)/2:.0f}); "
          f"random directions, middle {np.median(rs):.0f}, worst {max(rs)}")

print("\n5. Speed gaps")
print(f"   photon decay at E=1.14 PeV, |delta| < 2(m/E)^2 = {2*(0.511e6/1.14e15)**2:.1e} (Stecker 1306.6095 eq. 7)")
for d in (4.0e-19, 5e-21):
    print(f"   Collins et al. 0.1% to 10% over {d:.1e}: {1e-3/d:.0e} to {0.1/d:.0e}")
print(f"   zeta 1e52 W over GW150914 peak 3.6e49 W: {1e52/3.6e49:.0f};  Planck power c^5/G = {2.998e8**5/6.674e-11:.1e} W")
