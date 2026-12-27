"""Is Bedingham's relativistic collapse model (arXiv:1003.2774) a counterexample?

The paper couples a scalar matter current J(x) to A(x), an operator of a "pointer" field smeared
over the future light cone of x with eq. (24):
    g(x,y) = C exp(-k T^{mu nu} (y-x)_mu (y-x)_nu),  integral of g = 1,
where T is the matter's own expected stress-energy. For dust at rest T^{00} = eps, so
    g = C exp(-a t^2) inside the cone, a = k*eps.

At lowest order the pointer (in its ground state) acts on matter like noise with spectrum |g~(P)|^2.
The rate of making pairs of total four-momentum P is |g~(P)|^2 rho(s), where rho(s) is the
two-particle spectral density of J. For massless matter rho goes as s^n:
    n = 0  J = phi^2          n = 1  J = psibar psi (the paper's example)
    n = 2  a stress-energy operator (what gravity would need; not used in the paper)

We ask: does the sum over boosts stop?  Units a = 1. This is our estimate, not the paper's.
"""
import numpy as np
from scipy.special import wofz
from scipy.integrate import quad, dblquad


def moments(w, nmax=3):
    """W_n(w) = int_0^inf t^n exp(-t^2 + i w t) dt"""
    W = [np.sqrt(np.pi) / 2 * wofz(w / 2)]
    W.append((1 + 1j * w * W[0]) / 2)
    for n in range(1, nmax):
        W.append((n * W[n - 1] + 1j * w * W[n]) / 2)
    return W


def trig(E, p, n):
    a, b = moments(E + p)[n], moments(E - p)[n]
    return (a - b) / 2j, (a + b) / 2          # t^n sin(pt), t^n cos(pt)


def g_sharp(E, p):
    """transform of the paper's function: constant up to the light cone, then zero"""
    C = 3 / (2 * np.pi)
    s0, _ = trig(E, p, 0)
    _, c1 = trig(E, p, 1)
    return C * 4 * np.pi / p**3 * (s0 - p * c1)


def g_soft(E, p):
    """our variant: the same times (t^2 - r^2), which vanishes smoothly at the cone"""
    # int over the cone of (t^2-r^2) exp(-t^2) = 4 pi (2/15) int t^5 exp(-t^2) dt = 8 pi/15
    C = 15 / (8 * np.pi)
    s0, _ = trig(E, p, 0)
    s2, _ = trig(E, p, 2)
    _, c1 = trig(E, p, 1)
    return C * 4 * np.pi / p * (6 * s0 / p**4 - 2 * s2 / p**2 - 6 * c1 / p**3)


def direct(E, p, soft):
    """second method: do the integral over the cone by brute force"""
    C = 15 / (8 * np.pi) if soft else 3 / (2 * np.pi)
    f = lambda r, t: C * 4 * np.pi * r * np.sin(p * r) / p * np.exp(-t * t) * ((t * t - r * r) if soft else 1)
    re = dblquad(lambda r, t: f(r, t) * np.cos(E * t), 0, 7, 0, lambda t: t, epsabs=1e-9)[0]
    im = dblquad(lambda r, t: f(r, t) * np.sin(E * t), 0, 7, 0, lambda t: t, epsabs=1e-9)[0]
    return re + 1j * im


print("1. Closed form against brute force")
for E, p in [(0.6, 0.5), (3.0, 2.0), (7.0, 6.5)]:
    for soft, g in [(0, g_sharp), (1, g_soft)]:
        a, b = g(E, p), direct(E, p, soft)
        print(f"   E={E} p={p} {'soft ' if soft else 'sharp'} {a:.7f}  {b:.7f}")
        assert abs(a - b) < 1e-6
print("   g~ -> 1 at small P:", abs(g_sharp(0.02, 0.01)), abs(g_soft(0.3, 0.2)))


def per_p(p, n, g, energy=0):
    """dR/dp: all pairs with total momentum p, integrated over E > p (energy=1 weights by E)"""
    h = lambda u: (p + u)**energy * (u * (2 * p + u))**n * abs(g(p + u, p))**2
    val = sum(quad(h, lo, hi, limit=400)[0] for lo, hi in
              [(0, 1), (1, 4), (4, 20), (20, 200), (200, 2000)])
    return 4 * np.pi * p**2 * val


print("\n2. Pairs made, and energy made, per unit of total momentum p.")
print("   The total over boosts is finite only if this falls faster than 1/p, that is slope < -1.")
print("   Slope = d log(rate) / d log(p) between p = 40 and 160. Expected: n - 2 for the sharp edge,")
print("   n - 4 for the softened one, plus 1 for energy.")
word = lambda k: "finite" if k < -1.1 else ("logarithm" if k < -0.9 else "no limit")
for name, g, off in [("paper's g, sharp edge", g_sharp, 2), ("our softened g", g_soft, 4)]:
    for n, J in [(0, "phi^2"), (1, "psibar psi"), (2, "stress-energy")]:
        out = []
        for en in (0, 1):
            k = np.log(per_p(160, n, g, en) / per_p(40, n, g, en)) / np.log(4)
            assert abs(k - (n - off + en)) < 0.1
            out.append(f"{'energy' if en else 'pairs '} {k:+.2f} {word(k):9s}")
        print(f"   {name:22s} {J:14s} " + "   ".join(out))
print("   So only the shape of the edge matters. A smooth enough edge makes everything finite,")
print("   and the paper offers its function as an illustration.")

print("\n3. What happens as the matter thins out, T -> 0 (a = k eps)")
print("   normalisation C = 3 a^2/(2 pi); finite total for phi^2 scales as a^2 (P ~ sqrt a, d^4P ~ a^2)")
for a in [1, 1e-2, 1e-4]:
    print(f"   a={a:g}  C={3*a*a/(2*np.pi):.3g}  smearing time ~ {a**-0.5:g}  total/total(a=1) = {a*a:.3g}")
print("   At T = 0 exactly the function has no normalisable form, so the empty state isn't covered.")
