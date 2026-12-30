"""F-BEAT, test 3. One lapse, two light cones: can any lapse survive?

(a) Checks symbolically in 1D: {h[N],h[M]} = k * int p f' (N M' - M N') for h = p^2/2 + k f'^2/2 + V(f).
(b) A mismatch k != 1 demands div(N^2 S) = 0 with S = p grad f. Along a flow line of S,
    N^2(t) = N^2(0) exp(-int div S dt). For random smooth p, f on a 2-torus we follow lines both ways and
    ask whether N^2 blows up at one end at least. If so, a finite lapse must be zero on that line.
"""
import numpy as np, sympy as sy
x, k = sy.symbols("x k"); f, p, N, M = [sy.Function(s)(x) for s in "fpNM"]; V = sy.Function("V")
def dfp(N):                                   # functional derivatives of int N h
    return N * sy.diff(V(f), f) - sy.diff(N * k * f.diff(x), x), N * p
a, b = dfp(N), dfp(M)
br = a[0] * b[1] - a[1] * b[0]
target = k * p * f.diff(x) * (N * M.diff(x) - M * N.diff(x))
print("bracket minus target:", sy.simplify(sy.expand(br - target)))

rng = np.random.default_rng(3); ks = [(i, j) for i in range(-2, 3) for j in range(-2, 3) if (i, j) != (0, 0)]
K = np.array(ks, float)
def field(): return rng.normal(size=len(K)) / (1 + (K**2).sum(1)), rng.uniform(0, 2*np.pi, len(K))
(Af, Pf), (Ap, Pp) = field(), field()
def S(X):
    t = X @ K.T; F, G = t + Pf, t + Pp
    gf = -(Af * np.sin(F)) @ K; lf = -(Af * np.cos(F)) @ (K**2).sum(1)
    pi = (Ap * np.cos(G)).sum(1); gp = -(Ap * np.sin(G)) @ K
    return pi[:, None] * gf, pi * lf + (gp * gf).sum(1)
X0 = rng.uniform(0, 2*np.pi, (400, 2)); best = np.full(400, -np.inf)
for s in (1, -1):
    X, L, dt = X0.copy(), np.zeros(400), 0.02
    for _ in range(8000):                    # midpoint rule
        v, d = S(X); v2, d2 = S(X + s * dt / 2 * v)
        X = X + s * dt * v2; L -= s * dt * d2
    best = np.maximum(best, L)
print("log growth of N^2 along 400 random lines: min %.1f, median %.1f; share above 10: %.4f"
      % (best.min(), np.median(best), (best > 10).mean()))
