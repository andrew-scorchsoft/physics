"""Re-runs the decisive checks for T04-01. About 20 seconds. Needs NumPy and SciPy."""
import numpy as np
from math import factorial, log, pi, sqrt
from scipy.integrate import quad
from scipy.special import i1e, kv
from ds import ds, positive_G
from gauge_loop import A_coeffs, published

ok = True


def check(name, good, info=""):
    global ok
    ok &= bool(good)
    print(("PASS  " if good else "FAIL  ") + name + ("   " + info if info else ""))


# 0. Planted failures: the test must be able to see a violation
g = ds(lambda x: x * (1 + x), 1e-8, 4)[0]
check("planted ghost gives dimension 2", abs(g - 2) < 1e-2, "%.4f" % g)
S = 10.0 ** np.arange(-6, 6.1, .5)
g = min(ds(lambda x: 1 / (1 / x - .02 / (x + 1)), s, 4)[0] for s in S)
check("planted 2% ghost is caught", g < 3.99, "minimum %.4f" % g)

# 1. Bound
rng = np.random.default_rng(7)
low = 9
for i in range(150):
    d = int(rng.integers(1, 12))
    F = positive_G(rng, massless=rng.random() < .7)
    low = min(low, min(ds(F, s, d, h=.02)[0] - d for s in S[::3]))
check("theorem 1: random positive densities have d_s >= d", low > -1e-6, "min excess %.1e" % low)

v = [ds(lambda x: 3 * np.log1p(x), 1., 4)[0], ds(lambda x: 3 * np.log1p(x), .85, 4)[0]]
check("  slowest useful fall-off, G = 1/(3 ln(1+x)): d_s = 9 at s = 1, larger at s = 0.85", abs(v[0] - 9) < 1e-6 and v[1] > 9, "%.4f %.2f" % tuple(v))

# 2. Identity d_s - d = 2s <F^2 int m dmu/(x+m)^2>, on a density WITH negative parts
P = [(.5, 3.), (-.6, 20.), (.4, 700.)]
G = lambda x: 1 / x + sum(w / (x + m) for w, m in P)
K = lambda x: sum(w * m / (x + m) ** 2 for w, m in P)
u = np.arange(-60, 40, .005); x = np.exp(u); err = 0
for s in (.01, .1, 1., 10.):
    f = 1 / G(x); e = np.exp(2 * u - s * f - (2 * u - s * f).max())
    err = max(err, abs(2 * s * (f * e).sum() / e.sum() - 4 - 2 * s * (f * f * K(x) * e).sum() / e.sum()))
check("theorem 1: exact identity, signed density", err < 1e-10, "error %.1e" % err)

# 3. Sum rule: area under d_s - d equals d ln(total weight / pole weight)
for w, d in (([(.5, 3.), (2., 50.)], 4), ([(-.3, 2.), (.1, 40.)], 3)):
    F = lambda x: 1 / (1 / x + sum(a / (x + m) for a, m in w))
    t = np.arange(-22, 22.01, .1)
    area = .1 * sum(ds(F, np.exp(v), d, h=.02)[0] - d for v in t)
    want = d * log(1 + sum(a for a, m in w))
    check("theorem 2: sum rule, d=%d" % d, abs(area - want) < 2e-3, "%.4f against %.4f" % (area, want))

# 4. Lorentz broken: Horava-Lifshitz, positive energy density at every k, 1 + D/z >= 1
def hl(s, z, D=3):
    f = lambda k: k * k + k ** (2 * z)
    a = quad(lambda k: k ** (D - 1) * f(k) * np.exp(-s * f(k)), 0, np.inf, points=None, limit=400)[0]
    b = quad(lambda k: k ** (D - 1) * np.exp(-s * f(k)), 0, np.inf, limit=400)[0]
    return 1 + 2 * s * a / b
v = [hl(1e-6, z) for z in (3, 10)]
check("Horava-Lifshitz z=3 gives 2 and z=10 gives 1.3", abs(v[0] - 2) < .02 and abs(v[1] - 1.3) < .02, "%.3f %.3f" % tuple(v))
# interacting version: random positive energy densities with random k dependence
low = 9
kg = np.exp(np.arange(-12, 8, .05)); ug = np.arange(-40, 30, .02); wg = np.exp(ug)
for i in range(20):
    z = rng.uniform(1, 6); c = 10 ** rng.uniform(-1, 1, 4); r = rng.uniform(-1, 3, 2)
    s = 10 ** rng.uniform(-3, 3); num = den = 0
    for k in kg:
        E1 = k * k + k ** (2 * z); E2 = E1 + c[0] * (1 + k) ** r[0]
        F = 1 / (c[1] / (wg + E1) + c[2] / (wg + E2) + c[3] * (1 + k) ** r[1] / (wg + 3 * E2))
        e = np.exp(.5 * ug - s * F) * k ** 3
        num += (F * e).sum(); den += e.sum()
    low = min(low, 2 * s * num / den)
check("theorem 3: positivity alone keeps d_s >= 1", low >= 1, "lowest seen %.3f" % low)

# 5. Any background: dressing can't go below the lowest dimension of the geometry
lam = np.exp(np.arange(-30, 40, .01)); L = np.log(lam)
low = 9
for i in range(40):
    n = .5 * rng.uniform(1, 4) * L + rng.uniform(0, .5) * np.cos(2 * pi * L / rng.uniform(2, 6))
    N = np.exp(np.maximum.accumulate(n)); dN = np.diff(N, prepend=N[0])   # log-periodic counting function
    def dim(f, s):
        e = dN * np.exp(-s * f); return 2 * s * (f * e).sum() / e.sum()
    kappa = min(dim(lam, t) for t in np.exp(np.arange(-20, 12, .05)))
    F = positive_G(rng)(lam)
    ss = [s for s in np.exp(np.arange(-15, 15, 1.)) if s * F[-1] > 60 and s * F[0] < 1e-3]
    for s in ss:
        low = min(low, dim(F, s) - kappa)
check("theorem 4: dressing on fractal backgrounds", low > -1e-3, "min excess over the geometry %.1e" % low)

# finite lattice: kappa = 0 there, so test the averaged form, with the weights nu_s written out
ring = 2 - 2 * np.cos(2 * pi * np.arange(50) / 50)
low, bad = 9, 0
for i in range(40):
    Z0, w, m, s = 10 ** rng.uniform(-1, 1, 4)             # G = Z0/x + w/(x+m)
    W = Z0 + w; n = Z0 * m / W; q = s * n * (m - n) / W    # sF = s(m-n)/W + s x/W - q/(x+n)
    r = np.linspace(0, sqrt(q) / n + sqrt(40 / n), 20001)[1:]    # t = s/W + r^2
    k = 2 * sqrt(q) * r
    nu = np.exp(k - n * r * r - s * (m - n) / W) * i1e(k) * 2 * sqrt(q) * (r[1] - r[0]); nu[-1] *= .5
    t = np.append(s / W + r * r, s / W); nu = np.append(nu, np.exp(-s * (m - n) / W))
    H = np.exp(-np.outer(t, ring)); P0 = H.sum(1); wd = nu @ (2 * t * (H @ ring))    # sum of nu P_0 d_0
    F = ring * (ring + m) / (W * (ring + n)); e = np.exp(-s * F)
    bad = max(bad, abs(nu @ P0 / e.sum() - 1)); low = min(low, (2 * s * (F * e).sum() - wd) / e.sum())
check("theorem 4: averaged form on a finite ring", bad < 1e-5 and low > -1e-6, "weights add to 1 within %.0e, min excess %.1e" % (bad, low))

# 6. Genuine random walks: P(s/4) >= 2^d P(s)
low = 9
for i in range(300):
    d = int(rng.choice([1, 3])); k = int(rng.integers(1, 4))
    l = 10 ** rng.uniform(-2, 2, k); r = 10 ** rng.uniform(-1, 1, k); a = 10 ** rng.uniform(-2, 1)
    D = a + (l * r * r).sum() / (2 * d); pm = sqrt(160 / a)
    p = (np.arange(int(pm * max(8 * sqrt(D), 5 * r.max())) + 400) + .5); p *= pm / len(p)
    j = np.cos if d == 1 else (lambda q: np.sinc(q / pi))
    psi = a * p * p + sum(li * (1 - j(p * ri)) for li, ri in zip(l, r))
    Z = lambda s: (p ** (d - 1) * np.exp(-s * psi)).sum()
    low = min(low, 2 * log(Z(.25) / Z(1.)) / log(4) - d)
check("theorem 5: random walks, average over a factor 4 in s", low > -1e-9, "min excess %.1e" % low)
f = lambda s: quad(lambda p: p ** 3 * np.exp(-s * p ** 4), 0, 50)[0]
check("  and exp(-s p^4), not a true probability, breaks it", 2 * log(f(.25) / f(1.)) / log(4) < 2.01)

# 7. Causal set operator of 1507.00330, d = 2 and 4, rebuilt from its eq. 2
def causet(d, Z):
    al, be, C, ga = {2: (-2., 4., [1, -2, 1], .5),
                     4: (-4 / sqrt(6), 4 / sqrt(6), [1, -9, 16, -8], pi / 24)}[d]
    s = np.exp(np.linspace(-30, 3.2, 6000)); h = log(s[1] / s[0]); nu = d / 2 - 1
    q = sum(c / factorial(n) * ga ** n * s ** (d * (n + .5)) for n, c in enumerate(C)) * np.exp(-ga * s ** d) * s
    g = al + np.array([be * 2 * (2 * pi) ** nu * z ** (-nu / 2) * (q * kv(nu, sqrt(z) * s)).sum() * h for z in Z])
    return (g - al) / (al * g)                      # G with its constant removed
u = np.arange(-9, 11, .05); x = np.exp(u)
g2, g4 = causet(2, x), causet(4, x)
def flow(d, G, s):
    v = np.arange(-40, 11, .01)
    f = np.exp(np.where(v < -9, v, np.interp(v, u, -np.log(G))))
    e = np.exp(d / 2 * v - s * f); return 2 * s * (f * e).sum() / e.sum()
pk = max(flow(2, g2, s) for s in np.arange(1, 3, .1))
check("causal sets d=2: p^2 G rises 1 to 2, peak dimension 2.26", (np.diff(x * g2) > 0).all() and abs(pk - 2.26) < .01, "%.3f" % pk)
check("causal sets d=4: p^2 G falls, dimension 2 at short distance", (np.diff(x * g4) < 0).any() and flow(4, g4, 1e-3) < 2.05, "%.3f" % flow(4, g4, 1e-3))

# 8. Graviton: sign of the low-energy density against gauge, from our own one-loop calculation
for b in (1., -4.):
    a = A_coeffs(b)
    check("one-loop TT coefficient at beta=%g matches 2102.02217" % b, np.abs(a - published(b)).max() < 1e-8,
          "alpha=0: pi A = %.5f" % (pi * a[0]))
rt = [r.real for r in np.roots([43, -406, 312, 1926, -2547]) if abs(r.imag) < 1e-9]
print("      at alpha=0, A changes sign at beta =", np.round(sorted(rt), 4))
for A in (.35 / pi, published(-4.)[0]):
    s = 1e6; x0 = np.exp(np.arange(-60, 0, .005))     # low momentum only, G_Newton = 1
    F = x0 / (1 - A * x0 * np.log(x0)); w = x0 ** 2 * np.exp(-s * F)
    v = 2 * s * (F * w).sum() / w.sum() - 4
    check("  sign of d_s - 4 at large distance follows A", np.sign(v) == np.sign(A), "%.2e (leading log %.2e)" % (v, 12 * A * log(s) / s))

print("ALL CHECKS PASS" if ok else "SOMETHING FAILED")
raise SystemExit(0 if ok else 1)
