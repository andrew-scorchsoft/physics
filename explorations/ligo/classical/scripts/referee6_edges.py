"""Referee 6, part 6: do the numbers survive without sharp edges? Copper by root mean square radius, carbon by the same idea."""
import numpy as np
from scipy.optimize import nnls, minimize_scalar
hb, G, u = 1.054571817e-34, 6.6743e-11, 1.66053907e-27; fm = 1e-15
r = np.linspace(.005, 25, 5000); d = r[1]-r[0]
heat = lambda s: 15*hb*G/(7*(7/3)**1.5*s**3)
print("Copper. Bound 15 hb G/(7 (7/3)^1.5 s^3) =", f"{15/(7*(7/3)**1.5):.4f} hb G/s^3:", {s: round(heat(s*fm), 4) for s in (3.9, 4.0, 4.4, 4.42)})
worst = 9
rng = np.random.default_rng(0)
for _ in range(3000):                               # random lumpy densities, any sign of slope, plus the claimed best shape
    m = np.interp(r, np.sort(rng.uniform(0, 12, 7)), rng.exponential(1, 7)*(rng.random(7) > .3), right=0)
    M, s2, sq = (m*r**2).sum(), (m*r**4).sum(), (m*m*r**2).sum()
    if M > 0: worst = min(worst, sq/(4*np.pi*M*M*d)*(s2/M)**1.5/(15/(14*np.pi*(7/3)**1.5)))
m = np.clip(1-(r/5)**2, 0, None); M, s2, sq = (m*r**2).sum(), (m*r**4).sum(), (m*m*r**2).sum()
print(f"   least (density squared)/(bound): {worst:.3f} over 3000 random shapes; best shape {sq/(4*np.pi*M*M*d)*(s2/M)**1.5/(15/(14*np.pi*(7/3)**1.5)):.4f}")
for name, c, z in (("63Cu narrow", 4.308, .493), ("63Cu wide", 4.162, .570), ("65Cu wide", 4.154, .599)):
    m = 1/(1+np.exp((r-c)/z)); M = (m*r**2).sum(); s = ((m*r**4).sum()/M)**.5; h = 2*np.pi*hb*G*(m*m*r**2).sum()/(4*np.pi*M*M*d)/fm**3
    out = (m*r**2)[r > 6].sum()/M; print(f"   {name}: rms {s:.2f} fm, {100*out:.1f}% beyond 6 fm, floor {h:.4f}, bound {heat(s*fm):.4f}, with the tail cut {(1-out)**2*3*hb*G/(2*(6*fm)**3):.4f} W/kg")

print("\nCarbon. t(r) = transition density, one sign. s^2 = int t r^6 / int t r^4. Claim: self-energy >= 0.830 (4 pi/5) Q^2/s^5")
best = minimize_scalar(lambda y: -(1-5/(7*y))**2*y**-2.5, bounds=(.8, 5), method="bounded"); k = 5*63/40*-best.fun
print(f"   constant {k:.4f} at edge {best.x**.5:.4f} s (exact sqrt(9/7) = {(9/7)**.5:.4f})")
def energy(t):
    a = t*r**4*d; Q = a.sum(); I = np.cumsum(a)-a/2; return 2*((a*I)/r**5).sum()/Q**2, ((a*r*r).sum()/Q)**.5     # in units 4 pi/5
C0 = G/hb*4*np.pi/5*(2*u)**2*.00397e-56/fm**5
w = 9
for _ in range(2000):
    t = np.interp(r, np.sort(rng.uniform(0, 9, 6)), rng.exponential(1, 6)*(rng.random(6) > .3), right=0)
    if t.sum() > 0: e, s = energy(t); w = min(w, e*s**5/k)
e, s = energy(np.where(r < 5, r**2, 0)); print(f"   energy/bound: least {w:.3f} over 2000 random shapes; r^2 out to an edge gives {e*s**5/k:.4f}")
F = lambda c, z: r*np.exp((r-c)/z)/(1+np.exp((r-c)/z))**2
for name, t in (("oscillator b=1.7", r**2*np.exp(-(r/1.7)**2)), ("Fermi 2.36/.52", F(2.36, .52)), ("Fermi 2.1/.45", F(2.1, .45))):
    e, s = energy(t); a = t*r**4; print(f"   {name}: s = {s:.2f} fm, {100*a[r > 4].sum()/a.sum():.0f}% beyond 4 fm, rate {C0*e:.1e}, bound {C0*k/s**5:.1e} /s")
for s in (4., 4.5, 5.): print(f"   bound for s up to {s} fm: {C0*k/s**5:.1e} /s, {C0*k/s**5/7e-36:.0e} times Borexino's; neutrons idle: a quarter of that")
