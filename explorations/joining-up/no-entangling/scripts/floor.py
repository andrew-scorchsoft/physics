"""1. The least glow, found by brute force, against the formulas in PROOF.md section 4.
2. Boost sums: relativistic law; drag with a frame on both species; drag with a frame on one species only."""
import numpy as np, warnings
from scipy.optimize import minimize
from scipy.integrate import quad
rng = np.random.default_rng(2)
warnings.filterwarnings("ignore")

def brute(F12, F21, D1, D2):
    """least (G1 + G2)/2 over G1, G2 and complex n, subject to positivity and no entangling"""
    h, q = (lambda s, t: ((s + t)/2, (s - t)/2))(-np.conj(F21), -F12)         # s = h+q, t = h-q
    def need(x):                                                               # constraints as numbers >= 0
        G1, G2 = np.exp(x[:2]); n = x[2] + 1j*x[3]
        A1, A2 = G1 + 2*D1, G2 + 2*D2
        return [G1*G2 - abs(n + 1j*q)**2, A1*A2 - abs(n - 1j*q)**2, A1*G2 - abs(n - 1j*h)**2, G1*A2 - abs(n + 1j*h)**2]
    best = np.inf
    for _ in range(12):
        r = minimize(lambda x: np.exp(x[:2]).sum()/2, np.r_[rng.normal(size=2), rng.normal(size=2)],
                     constraints={'type': 'ineq', 'fun': need}, method='SLSQP', options=dict(maxiter=400, ftol=1e-13))
        if min(need(r.x)) > -1e-7: best = min(best, r.fun)
    return best


print("Two-way law F12 = F21 = F with drag D = Im F on each (one field, like Einstein's): least mean emission")
worst = 0
for _ in range(40):
    R, D = rng.uniform(0, 2), rng.uniform(.05, 2); F = R + 1j*D
    want = abs(F) - D if abs(F) >= 2*D else abs(F)**2/(4*D)
    worst = max(worst, abs(brute(F, F, D, D)/want - 1))
print(f"  formula |F| - Im F (if |F| >= 2 Im F), else |F|^2/(4 Im F): largest relative miss {worst:.1e}")

least = low = 9; one = []
for _ in range(150):
    F12, F21 = rng.normal(size=2) + 1j*rng.normal(size=2); D1, D2 = rng.uniform(0, 3, 2)
    b = max((np.sqrt(D1**2 + abs(F21)**2/4) - D1), (np.sqrt(D2**2 + abs(F12)**2/4) - D2))
    g = 2*brute(F12, F21, D1, D2)
    sharp = max(np.hypot(D1, abs(F21)) - D1, np.hypot(D2, abs(F12)) - D2)
    least = min(least, g/b); low = min(low, g/sharp)
    if _ < 40: one.append(2*brute(0, F21, D1, 0)/(np.hypot(D1, abs(F21)) - D1))
print(f"General law, 150 random settings: G1 + G2 over the first bound sqrt(D^2+|F|^2/4) - D is never below {least:.3f}")
print(f"  Sharp form sqrt(D1^2+|F21|^2) - D1: never below {low:.6f} of it. One-way pull with D2 = 0: between {min(one):.6f} and {max(one):.6f} of it")

print("\nBoost sums at fixed pair mass s = 5 m^2, F = 1/s, least glow, momenta up to K (units of m)")
s = 5.; F = 1/s
def total(K, D1, D2):
    def f(y):                                                                  # k = sinh y sqrt(s), d3k/(2 P0)
        k, w = np.sqrt(s)*np.sinh(y), np.sqrt(s)*np.cosh(y)
        a, b = D1(w), D2(w)
        # two-way real F, n = 0: G1 (G2 + 2b) >= F^2 and G2 (G1 + 2a) >= F^2.  Least G1 + G2:
        x = np.exp(np.linspace(-60, 30, 9001))
        g2 = np.maximum(F*F/x - 2*b, F*F/(x + 2*a))
        i = np.argmin(x + g2)                                                  # second, finer pass: the least value sits at a corner
        x = np.exp(np.linspace(np.log(x[max(i-1, 0)]), np.log(x[min(i+1, len(x)-1)]), 4001))
        g2 = np.maximum(F*F/x - 2*b, F*F/(x + 2*a))
        return 2*np.pi*k*k*np.min(x + g2)*np.sqrt(s)*np.cosh(y)/w
    return quad(f, 0, np.arcsinh(K/np.sqrt(s)), limit=2000, epsrel=1e-6)[0]
none, framed, cov = (lambda w: 0.), (lambda w: .01*w**5), (lambda w: 50*F)
print(f"{'K':>8}{'no drag':>12}{'same drag 50F':>15}{'framed w^5, both':>18}{'framed, one only':>18}")
for K in (10, 30, 100, 300):
    print(f"{K:8}{total(K, none, none):12.3g}{total(K, cov, cov):15.3g}{total(K, framed, framed):18.4g}{total(K, framed, none):18.3g}")
