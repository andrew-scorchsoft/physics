"""T05-57 and T05-61. How big are gravitational waves made by covariant classical noise?

Model (tensor action of arXiv 2605.05375, eq 82, extended by us to de Sitter space):
box h = noise, with <noise noise> = 4 D delta^4 / sqrt(-g).
In conformal time that is h'' + 2(a'/a)h' + k^2 h = s, <s s> = 4 D delta, white in every metric
that is conformally flat.
"""
import numpy as np
from scipy.integrate import quad, solve_ivp

# Method 1: exact de Sitter Green function. Late-time power = (4D/k^3) * I.
f = lambda x: (np.sin(x) - x*np.cos(x))**2/x**4 if x > 1e-3 else x**2/9
X = 400.0
I = quad(f, 0, X, limit=2000)[0] + 1/(2*X)          # tail: cos^2/x^2 averages to 1/(2x^2)
print(f"I = {I:.6f}, exact pi/6 = {np.pi/6:.6f}")

# Method 2: evolve the second moments <hh>, <hh'>, <h'h'> directly, no Green function.
def late(k, x0=400.0, x1=1e-3):
    # start with zero waves, deep inside the horizon; 4D = 1
    def rhs(eta, y):
        A, B, C = y
        Hc = -1/eta
        return [2*B, C - 2*Hc*B - k*k*A, -4*Hc*C - 2*k*k*B + 1]
    s = solve_ivp(rhs, [-x0/k, -x1/k], [0, 0, 0], rtol=1e-9, atol=1e-14, method="DOP853")
    return s.y[0, -1]*k**3
for k in (0.01, 1.0, 100.0):
    print(f"k = {k:7.2f}: k^3 P/(4D) = {late(k):.5f}   (flat means scale invariant)")

# Two-index sum gives a factor 2: P_T = 2 * k^3/(2 pi^2) * 4D * pi/6 / k^3 = 2D/(3 pi)
PT = lambda D: 2*D/(3*np.pi)
As = 2.1e-9
for D, name in ((3.3e-67, "LIGO ceiling, 2605.05375"), (1e-71, "coherence floor, 2605.05375")):
    print(f"D = {D:.1e} ({name}): P_T = {PT(D):.1e}, r = {PT(D)/As:.1e}")
Dneed = 1e-3*As*3*np.pi/2
print(f"D needed for r = 0.001: {Dneed:.1e}, that is {Dneed/3.3e-67:.0e} times the ceiling")

# Can a one-loop log do it? 1/D must fall from 3e66 to about 1e11.
L = np.log(1e13*1.6e-10/(1.05e-34*2*np.pi*25))     # 25 Hz up to 10^13 GeV
print(f"ln(scale ratio) = {L:.0f}; coefficient needed in d(1/D)/dln(mu) = {1/3.3e-67/L:.0e}, a loop gives about 0.01 to 1")

# T05-61: noise a horizon needs to sit at the Hawking temperature, D ~ (Planck length/r_s)^2
lp = 1.616e-35
for m in (10, 1e6, 1e9):
    print(f"black hole of {m:.0e} suns needs D about {(lp/(2953*m))**2:.0e}")
for D in (3.3e-67, 1e-71):
    r = lp/np.sqrt(D); print(f"D = {D:.1e} suits only r_s about {r:.1e} m, or {r/2953:.0e} suns")
