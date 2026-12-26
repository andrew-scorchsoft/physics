"""If gravity's strength follows the LOCAL density of matter, what happens to Saturn?

Refracted gravity, arXiv 1603.04943: div(eps(rho) grad phi) = 4 pi G rho,
eps = eps0 + (1-eps0)/2 * (tanh(Q ln(rho/rho_c)) + 1). Around the Sun, spherical symmetry gives
pull = G M / (eps r^2) exactly, so the Sun's apparent mass is M/eps(r).
"""
import numpy as np
from scipy.integrate import solve_bvp
MSUN, AU = 1.989e33, 1.496e13   # grams, cm
eps = lambda rho, e0, Q, lc: e0 + (1 - e0) / 2 * (np.tanh(Q * np.log(rho / 10**lc)) + 1)
# (eps0, Q, log10 rho_c in g/cm3), all from the papers listed in README
FITS = {"discs, one fit": (0.661, 1.79, -24.54), "discs, average": (0.56, 0.92, -25.30),
        "ellipticals": (0.089, 0.47, -24.25), "cluster": (0.18, 5.21, -25.25)}
PLANETS = {"Earth": 1.0, "Mars": 1.524, "Jupiter": 5.203, "Saturn": 9.58}
LIMIT = 1e-10   # rough limit on a change in the Sun's pull at Saturn, see README

def density(r, dust=None):
    """Solar wind 1e-23 at Earth falling as 1/r^2, plus dust. Interstellar hydrogen is depleted near the Sun.
    'full' dust: 1e-22 at Earth falling as r^-1.3. 'thin' dust: a tenth of that beyond Jupiter's distance."""
    d = 0 if dust is None else 1e-22 * r**-1.3 * (1 if dust == "full" or r < 5.2 else 0.1)
    return 1e-23 / r**2 + d

print("Extra pull of the Sun, as a fraction, if raw local density sets gravity's strength")
for name, f in FITS.items():
    for dust in (None, "thin", "full"):
        m = {p: 1 / eps(density(r, dust), *f) - 1 for p, r in PLANETS.items()}
        gap = (1 + m["Saturn"]) / (1 + m["Earth"]) - 1
        print(f"  {name:15s} {str(dust or 'no').rjust(4)} dust: " + "  ".join(f"{p} {v:.1e}" for p, v in m.items())
              + f"   Saturn against Earth {gap:.1e} = {gap/LIMIT:.0e} times the limit")

print("\nCheck by solving the field equation directly (no dust), ratio to formula at Saturn:")
f = FITS["discs, one fit"]; r0, r1 = 0.3, 30.0
def rhs(t, y):  # t = ln r, y = potential, flux r^2 eps dphi/dr
    r = np.exp(t); e = eps(density(r), *f)
    return np.vstack([y[1] / (e * r), 4 * np.pi * density(r) * (r * AU)**3 / MSUN])
s = solve_bvp(rhs, lambda a, b: np.array([a[1] - 1, b[0]]), np.linspace(np.log(r0), np.log(r1), 200), np.zeros((2, 200)), tol=1e-8)
print(f"  {s.sol(np.log(9.58), 1)[0] * 9.58 * eps(density(9.58), *f):.6f}")

# Averaging the density hides the effect only if the averaging ball is wide. An earlier version of this script
# treated the Sun as alone and said 9.6 AU was enough. A referee showed that's wrong: Saturn has its own ball, so the
# region of normal gravity is lopsided. Rough estimate of what is left at Saturn: about C (d/L)^4, for a ball of radius L.
print("\nLeft over at Saturn after averaging over a ball: referee's 2D solution, and the scaling (d/L)^4 fixed at 12 AU")
ref = {12: 5e-3, 120: 3e-7, 800: 1e-10}          # discs, from referee/
for L, v in ref.items():
    print(f"  ball {L:4d} AU: referee {v:.0e}, scaling {ref[12]*(12/L)**4:.0e}")
