"""Second referee, part A: the changed parts of the parent PROOF.md. Shares no code with the other scripts."""
import numpy as np
from scipy.integrate import quad, dblquad
rng = np.random.default_rng(20261227)

print("1. Patches. Spiky, framed noise that obeys (2) point by point, summed over patches of 1 to 40 points")
bad4 = bad5 = 0; m4 = m5 = 9
for _ in range(20000):
    N = rng.integers(1, 41); w = rng.exponential(size=N)*10**rng.uniform(-3, 3, N)     # weights: spikes allowed
    G1, G2, A1, A2 = 10**rng.uniform(-2, 2, (4, N))
    c = lambda r: r*np.sqrt(rng.uniform(size=N))*np.exp(2j*np.pi*rng.uniform(size=N))
    # n+iq inside one disc, n-ih inside the other. Their difference is i(h+q) = pull on 2
    F = c(np.sqrt(G1*G2)) - c(np.sqrt(A1*G2)); D1 = (A1 - G1)/2
    f, g1, g2, a1, d1 = (np.sum(w*z) for z in (abs(F), G1, G2, A1, D1))
    x = np.sqrt(g2)*(np.sqrt(a1) + np.sqrt(g1)) / f; y = (g1 + g2)/(np.hypot(d1, f) - d1)
    m4, m5 = min(m4, x), min(m5, y); bad4 += x < 1 - 1e-12; bad5 += y < 1 - 1e-12
print(f"   (4') broken {bad4} times, least ratio {m4:.4f}; (5) on patches broken {bad5} times, least ratio {m5:.4f}")
# the split psi = phi1 phi2*: |phi1|^2 <= |psi|, |phi2|^2 -> |psi|
x = np.linspace(-.95, .95, 4001); b = np.exp(-1/(1 - x*x)); psi = b*np.exp(5j*x)*np.sin(7*x)
for dl in (1e-1, 1e-3, 1e-5):
    p2 = (abs(psi)**2 + dl**2*b**2)**.25; p1 = psi/p2
    print(f"   split with smoothing {dl:.0e}: max(|phi1|^2-|psi|) = {(abs(p1)**2 - abs(psi)).max():+.1e}, max||phi2|^2-|psi|| = {abs(p2**2 - abs(psi)).max():.1e}")

print("2. Is the chance of a packet a number of particles, or of its square? One-species kicks, however violent")
# species 1 kicked by a squeezer: a pair ladder |n,n>. Response of X = ab at first order sees <0|X O|0> only
for x in (.1, 1., 10., 1000.):
    s = .5*np.arcsinh(2*x); amp = np.tanh(s)/np.cosh(s); n = np.sinh(s)**2
    print(f"   <ab> = {x:7.1f}: amplitude of exactly one pair {amp:.4f} (never over 1/2), its chance {amp**2:.4f} <= chance of any pair {np.tanh(s)**2:.4f} <= pairs {n:.4g}")
print("   So with one-species kicks a violent kick can't fake a big response. With joint kicks the response is <ab> itself.")

print("3. Section 5.2 totals, integrated over (k, s) by nested adaptive quadrature")
f = lambda k, s, D: 4*np.pi*k*k/(2*np.hypot(k, np.sqrt(s)))*2*(1/s)**2/(np.hypot(D, 1/s) + D)
w5 = lambda k, s: .01*(k*k + s)**2.5
soft = lambda k, s: .01*(k*k + s)**.75*(1 + k*k)**2
for K in (10, 100, 300):
    print(f"   s = 5, k < {K}: {quad(lambda k: f(k, 5., w5(k, 5.)), 0, K, limit=500, points=[1,3,9])[0]:.4f}", end="")
print()
for nm, D in (("c w^5", w5), ("c w^1.5 (1+k^2)^2", soft)):
    inner = lambda u: np.exp(u)*np.exp(2*u)*quad(lambda v: np.exp(v)*f(np.exp(v), np.exp(u), D(np.exp(v), np.exp(u))), -14, 14, limit=400)[0]
    tot = quad(inner, np.log(4), 60, limit=400)[0]
    print(f"   {nm:18}: total over s > 4 = {tot:.1f}")
print("   zeros of p^2 + e p^1.5 + 1 with Re p > 0, by the argument principle:", end=" ")
for e in (1e-3, .1, 1., 10., 1e3):
    R, r = 1e4*max(1, e*e), 1e-6
    t = np.linspace(-np.pi/2, np.pi/2, 200001); y = np.exp(np.linspace(np.log(r), np.log(R), 400001))
    p = np.concatenate([R*np.exp(1j*t), 1j*y[::-1], r*np.exp(-1j*t), -1j*y])
    z = p*p + e*p**1.5 + 1; print(int(round(np.sum(np.angle(z[1:]/z[:-1]))/(2*np.pi))), end=" ")
print()

print("4. Cut-off formula: integral of d3k/(2w) over w < E")
for s, E in ((5., 7.), (.3, 2.)):
    a = quad(lambda k: 4*np.pi*k*k/(2*np.hypot(k, np.sqrt(s))), 0, np.sqrt(E*E - s))[0]
    print(f"   {a:.8f}  {np.pi*(E*np.sqrt(E*E - s) - s*np.arccosh(E/np.sqrt(s))):.8f}")

print("5. Section 5.1: energy times the order-dependent energy shift, 1+1 dimensions, by principal values")
def shift(p):
    Ep = np.hypot(1, p); tot = 0
    for sg in (1, -1):
        g = lambda y: Ep + np.sinh(y) - np.hypot(1, p + sg*np.cosh(y))
        h = lambda y: 1/(2*np.hypot(1, p + sg*np.cosh(y)))
        ys = np.linspace(-25, 25, 200001); v = g(ys); ix = np.where(v[1:]*v[:-1] < 0)[0]
        from scipy.optimize import brentq
        zs = [brentq(g, ys[i], ys[i+1], xtol=1e-14) for i in ix]; e = 1e-2; cuts = [-25] + zs + [25]
        for a, b in zip(cuts[:-1], cuts[1:]):
            lo, hi = a + e*(a in zs), b - e*(b in zs); tot += quad(lambda y: h(y)/g(y), lo, hi, limit=2000)[0]
        for z in zs: tot += quad(lambda t: h(z + t)/g(z + t) + h(z - t)/g(z - t), 1e-6, e)[0]
    return tot
print("   p = 0, 1, 3, 10:", [round(shift(p), 3) for p in (0., 1., 3., 10.)], "  (a scalar shift would give a constant)")

print("6. Stress tensors: least of |boosted T|^2 / |T|^2 for spatial symmetric T, 20000 random boosts:", end=" ")
lo = 9
for _ in range(20000):
    e = rng.uniform(0, 3); L = np.zeros((4, 3)); L[0, 2], L[1, 0], L[2, 1], L[3, 2] = np.sinh(e), 1, 1, np.cosh(e)
    T = rng.normal(size=(3, 3)); T = T + T.T; lo = min(lo, np.sum((L@T@L.T)**2)/np.sum(T**2))
print(f"{lo:.4f}")
