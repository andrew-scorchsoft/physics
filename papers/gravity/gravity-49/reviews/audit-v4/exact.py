# C.24 after stripping the contour factors, shared k! and universal constants
import sympy as s

a, b, m, x = s.symbols("a b m x")
e = a + b
P = x * (e + x) * (a - m + x) * (m - b + x)
Q = (a + x) * (b + x) * (x - m) * (x + m - e)
F = (x - m) * (x + m - e) / (x * (x - e))
pref = e / (m * (m - e)) * P.diff(x).subs(x, 0) / Q.subs(x, 0)
R0 = s.cancel(x * F).subs(x, 0)
res = []
for u in [-a, -b, m, e - m]:
    val = s.factor(
        pref
        * R0
        * F.subs(x, u)
        * P.subs(x, u)
        / Q.diff(x).subs(x, u)
        * (P / Q).subs(x, -u)
    )
    print(u, val)
    res.append(val)
z = s.factor(sum(res))
assert s.cancel(z - (2 + m * (m - e) / (2 * a * b))) == 0
assert res[2:] == [0, 0]
print(z, s.limit(z, m, 0), s.factor(z.subs(m, a)), s.factor(z.subs(m, e / 2)))
print("generic ray:", z.subs({a: 2 * x, b: 5 * x, m: 3 * x}).simplify())
n, k = s.symbols("n k")
# powers 2,pi,C,alpha,k
for v in [
    (-12 * n, -9 * n / 2, -7 * n / 2, 0, 0),
    (-2 * n - 1, -1, 0, 0, -s.S.Half),
    (-6 * k, -2 * k, 0, 0, 0),
    (9 * n, 0, 0, 0, 0),
    (2 * (n - 1), 0, -2 * (n - 1), 0, 0),
    (0, 0, 4 * (n - 1), 0, 0),
    (2, -4, 0, -2, 2),
    (8, 8, 0, 0, -4),
]:
    if "total" not in globals():
        total = s.zeros(5, 1)
    total += s.Matrix(v)
assert total[-1] == -s.Rational(5, 2)
print(total.T, "net pi", s.expand(total[1] + 3 * total[2]))
print("k D3, empty:", [(B - F - 1) * s.S.Half for B, F in [(4, 8), (10, 16)]])
# independent coordinate-basis curvature, scale fixed to 1
import sympy as s, numpy as np
from scipy.integrate import quad

r, t, p, y = s.symbols("r t p y", real=True)
u = [r, t, p, y]
f = 1 - r ** (-4)
g = s.diag(1 / f, r * r / 4, r * r * s.sin(t) ** 2 / 4, 0)
v = s.Matrix([0, 0, s.cos(t), 1])
g += f * r * r / 4 * v * v.T
print("det", s.factor(g.det()))


# evaluate curvature at t=pi/2 after differentiation by homogeneity
def eq(x):
    return s.factor(x.subs(t, s.pi / 2))


I = range(4)
gi = g.subs(t, s.pi / 2).inv()


def d(i, j, k, l):
    return eq(g[i, j].diff(u[k], u[l]))


C = [
    [
        [
            eq((g[i, k].diff(u[j]) + g[i, j].diff(u[k]) - g[j, k].diff(u[i])) / 2)
            for k in I
        ]
        for j in I
    ]
    for i in I
]


def R(i, j, k, l):
    return s.factor(
        (d(i, l, j, k) + d(j, k, i, l) - d(i, k, j, l) - d(j, l, i, k)) / 2
        + sum(gi[h, h] * (C[h][i][l] * C[h][j][k] - C[h][i][k] * C[h][j][l]) for h in I)
    )


from itertools import product
import functools

R = functools.lru_cache(None)(R)
print(
    "Ricci",
    set(
        s.factor(sum(gi[i, i] * R(i, j, i, l) for i in I))
        for j, l in product(I, repeat=2)
    ),
)
K = s.factor(
    sum(R(*ind) ** 2 * s.prod(gi[i, i] for i in ind) for ind in product(I, repeat=4))
)
print("K", K)
rho = s.factor(K * r**3 / 32)
print(
    rho, s.integrate(rho, (r, s.Integer(1), s.oo)), quad(s.lambdify(r, rho), 1, np.inf)
)
print("k=2 raw scale (except volume and sqrt k)", 2**21, s.Rational(9, 2) * 4 + 4 - 1)

# tangent weights of a partition with a single translational pair omitted
from fractions import Fraction as F


def parts(n, upper=100):
    if n == 0:
        yield ()
    for i in range(1, min(n, upper) + 1):
        for p in parts(n - i, i):
            yield (i,) + p


def weight(p, a, b, m):
    out = F(1)
    for i, w in enumerate(p):
        for j in range(w):
            arm = w - j - 1
            leg = sum(t > j for t in p[i + 1 :])
            u = (arm + 1) * a - leg * b
            v = (leg + 1) * b - arm * a
            if i == len(p) - 1 and j == w - 1:
                continue
            out *= F((u - m) * (v - m), u * v)
    return out


for a, b, m in [(17, 23, 9), (17, 23, 0), (17, 23, 17)]:
    x = F((a - m) * (b - m), a * b)
    c = [None]
    for k in range(1, 16):
        z = sum(weight(p, a, b, m) for p in parts(k))
        sig = lambda i: sum(d for d in range(1, i + 1) if i % d == 0)
        assert z == F(sig(k) + x * sum(sig(i) * c[k - i] for i in range(1, k)), k)
        c.append(z)
    print(a, b, m, *c[1:7], "checked through 15")
# check k=1 Fourier source sign for C=1 by the radial second moment
x = s.symbols("x", positive=True)
print(
    "k=1 <|W|^2>",
    s.integrate(x**4 * s.exp(-x * x / 16), (x, 0, s.oo))
    / s.integrate(x**2 * s.exp(-x * x / 16), (x, 0, s.oo)),
)
