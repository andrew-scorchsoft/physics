"""If gravity's strength follows the LOCAL density of matter, what happens to Saturn?

Refracted gravity, arXiv 1603.04943: div(eps(rho) grad phi) = 4 pi G rho,
eps = eps0 + (1-eps0)/2 * (tanh(Q ln(rho/rho_c)) + 1). Around the Sun, spherical symmetry gives
pull = G M / (eps r^2) exactly, so the Sun's apparent mass is M/eps(r).
"""
import numpy as np
from scipy.integrate import solve_bvp
MH, MSUN, AU, PC = 1.6735e-24, 1.989e33, 1.496e13, 3.0857e18   # grams, cm
eps = lambda rho, e0, Q, lc: e0 + (1 - e0) / 2 * (np.tanh(Q * np.log(rho / 10**lc)) + 1)
# (eps0, Q, log10 rho_c in g/cm3); sources in README
FITS = {"discs": (0.661, 1.79, -24.54), "ellipticals": (0.089, 0.47, -24.25)}
PLANETS = {"Mercury": 0.387, "Earth": 1.0, "Mars": 1.524, "Jupiter": 5.203, "Saturn": 9.58}

def density(r, high=False):
    """Solar wind falling as 1/r^2 plus interstellar hydrogen. 'high' piles on generous dust and gas."""
    wind = (12 if high else 6) * MH * 1.2 / r**2
    hyd = (0.2 if high else 0.1) * MH * 1.4
    dust = 1e-22 / r if high else 0.0
    return wind + hyd + dust

print("Apparent mass of the Sun (true mass = 1) if raw local density sets gravity's strength")
for name, f in FITS.items():
    for high in (False, True):
        m = {p: 1 / eps(density(r, high), *f) for p, r in PLANETS.items()}
        print(f"  {name:12s} {'generous' if high else 'measured'} density: " + "  ".join(f"{p} {v:.5f}" for p, v in m.items())
              + f"   Saturn/Earth-1 = {m['Saturn']/m['Earth']-1:.1e}")

print("\nCheck by solving the field equation directly (discs, measured density), ratio to formula at Saturn:")
f = FITS["discs"]; r0, r1 = 0.3, 30.0
def rhs(t, y):  # t = ln r, y = potential, flux r^2 eps dphi/dr; source outside the Sun is the medium itself
    r = np.exp(t); e = eps(density(r), *f)
    return np.vstack([y[1] / (e * r), 4 * np.pi * density(r) * (r * AU)**3 / MSUN])
s = solve_bvp(rhs, lambda a, b: np.array([a[1] - 1, b[0]]), np.linspace(np.log(r0), np.log(r1), 200), np.zeros((2, 200)), tol=1e-8)
t = np.log(9.58); g = s.sol(t, 1)[0] / 9.58
print(f"  {g * 9.58**2 * eps(density(9.58), *f):.6f}")

print("\nSmallest averaging width that hides the effect (Saturn against Earth below 1e-9):")
for name, f in FITS.items():
    for shape in ("sharp ball", "bell curve"):
        for L in np.geomspace(0.1, 1000, 4001):
            def rb(r):
                if shape == "sharp ball":
                    return (MSUN * 3 / (4*np.pi*(L*AU)**3) if r < L else 0) + density(r)
                return MSUN / ((2*np.pi)**1.5 * (L*AU)**3) * np.exp(-r*r/(2*L*L)) + density(r)
            if abs(eps(rb(1.0), *f) / eps(rb(9.58), *f) - 1) < 1e-9:
                print(f"  {name:12s} {shape}: {L:.1f} AU"); break
