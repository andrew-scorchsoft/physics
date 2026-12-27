"""Two spacelike kicks make a pair from empty space, for every kick 'mass' and every pair energy.
Free scalar of mass m, coupling (1/2) f(x) chi(x)^2, f = random classical field with k^2 = -kappa^2 < 0.
This is also the trace ('conformal') gravity coupling of a conformally coupled scalar: there f is the noise in the
squared scale factor times m^2, with no contact term.
Claim: A = 1/D1 + 1/D2, Dj = (p1-kj)^2 - m^2, both Dj < 0, and D1 + D2 = -(kappa1^2 + kappa2^2 + P^2), so A < 0 always.
Metric (+,-,-,-). Finds D from the four-vectors directly, then compares with the formula."""
import numpy as np
rng = np.random.default_rng(1); g = np.diag([1., -1, -1, -1]); dot = lambda a, b: a @ g @ b
def unit():
    v = rng.normal(size=3); return v / np.linalg.norm(v)
worst = -1e9; err = 0.; dmax = -1e9
for _ in range(100000):
    m = 1.; E = np.exp(rng.uniform(np.log(1.0001), np.log(50)))          # each particle's energy in the pair frame
    k1sq, k2sq = np.exp(rng.uniform(-6, 6, 2))                            # kappa1^2, kappa2^2
    M = 2 * E; w1 = (M * M - k1sq + k2sq) / (2 * M)                       # energy of kick 1 (fixed by the kinematics)
    q = np.sqrt(w1 * w1 + k1sq); n = unit(); l = unit()
    k1 = np.r_[w1, q * n]; k2 = np.r_[M - w1, -q * n]
    p1 = np.r_[E, np.sqrt(E * E - m * m) * l]
    assert abs(dot(k2, k2) + k2sq) < 1e-6 * (1 + k2sq + M * M)
    D1 = dot(p1 - k1, p1 - k1) - m * m; D2 = dot(p1 - k2, p1 - k2) - m * m
    pred = -(k1sq + k2sq + M * M)
    err = max(err, abs(D1 + D2 - pred) / abs(pred)); dmax = max(dmax, D1, D2)
    worst = max(worst, (1 / D1 + 1 / D2) * abs(pred))
print(f"100000 random cases: largest D = {dmax:.3g} (should be < 0); D1+D2 formula error {err:.1e}")
print(f"largest A*(kappa1^2+kappa2^2+P^2) = {worst:.4f} (bound: <= -4, so A is never zero)")
# The rate per unit volume and time is int d^4P R(P^2) with R > 0. Boosts of the total momentum P give the infinity:
for y in (1, 3, 5, 10):
    print(f"boosts up to rapidity {y:2d}: volume factor 4 pi int sinh^2 = {np.pi*(np.sinh(2*y)-2*y):.3g}")
