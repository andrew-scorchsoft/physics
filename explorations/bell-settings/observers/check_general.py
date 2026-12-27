"""Checks for GENERAL.md (D122). Needs numpy only. Runs in under two minutes.

1  spin-block formula against brute force on 2^n dimensions
2  counts along x,y: finite n against the limiting two-mode squeezed state
3  counts along x,z: parity and sign test against its closed form
4  one-count shifts: mirrored readout against unmirrored readout
5  coherent-state kernel, its error and the uniform bound
6  group commutator traces used in the two lower bounds
7  mirrored test for noisy pairs
"""
import numpy as np
from math import lgamma, erf
rng = np.random.default_rng(3)
tn = lambda M: np.abs(np.linalg.eigvalsh((M + M.conj().T) / 2)).sum()
Phi = lambda u: .5 * (1 + np.vectorize(erf)(u / np.sqrt(2)))


def blocks(n, t, cut=1e-8):
    """Spin sectors of rho^{(x)n}, rho=diag(cos^2 t, sin^2 t): sqrt of weighted block, Jz values, Jx."""
    lc, ls = 2 * np.log(np.cos(t)), 2 * np.log(np.sin(t))
    for J2 in range(n % 2, n + 1, 2):
        j = J2 / 2
        m = np.arange(-j, j + .5)
        ld = (lgamma(n + 1) - lgamma(n / 2 - j + 1) - lgamma(n / 2 + j + 1)
              + np.log((2 * j + 1) / (n / 2 + j + 1)))
        p = np.exp(ld + (n / 2 + m) * lc + (n / 2 - m) * ls)
        if p.sum() < cut:
            continue
        o = .5 * np.sqrt(np.maximum(j * (j + 1) - m[:-1] * (m[:-1] + 1), 0))
        yield j, m, np.sqrt(p), np.diag(o, 1) + np.diag(o, -1)


def func(J, f):
    e, v = np.linalg.eigh(J)
    return (v * f(np.round(2 * e) / 2)) @ v.T


def jy(Jx, m):
    ph = np.exp(-1j * np.pi / 2 * m)          # rotate x to y about z
    return ph, lambda M: ph[:, None] * M * ph.conj()[None, :]


def wave(kappa, sd):
    """sign cos(kappa u) averaged over a N(0, sd^2) shift, by its Fourier series"""
    k = np.arange(1, 4001, 2)
    c = 4 / np.pi / k * (-1.) ** ((k - 1) // 2) * np.exp(-.5 * (k * kappa * sd) ** 2)
    if sd == 0:
        return lambda u: np.where(np.cos(kappa * u) >= 0, 1., -1.)
    keep = np.abs(c) > 1e-15
    return lambda u: np.cos(np.multiply.outer(u, k[keep] * kappa)) @ c[keep]


def score_xy(n, t, r):
    """best-Bob CHSH, square waves of period 2 sqrt(pi) in the canonical variables; r = s^2/(n cos 2t)"""
    th = np.cos(2 * t) / 2
    f = wave(np.sqrt(np.pi / (n * th)), np.sqrt(r * 2 * th * n))
    S = 0
    for j, m, w, Jx in blocks(n, t):
        A = func(Jx, f)
        B = jy(Jx, m)[1](A)
        S += tn(w[:, None] * (A + B) * w) + tn(w[:, None] * (A - B) * w)
    return S


def score_fock(t, r, G=6001):
    x = np.tan(t) ** 2
    N = int(np.log(1e-9) / np.log(x)) + 3
    L = np.sqrt(2 * N) + 5
    q = np.linspace(-L, L, G)
    H = np.zeros((N, G)); H[0] = np.pi ** -.25 * np.exp(-q * q / 2); H[1] = np.sqrt(2) * q * H[0]
    for k in range(2, N):
        H[k] = np.sqrt(2 / k) * q * H[k - 1] - np.sqrt((k - 1) / k) * H[k - 2]
    H *= np.sqrt((1 - x) * x ** np.arange(N))[:, None]
    A = (H * wave(np.sqrt(np.pi), np.sqrt(2 * r))(q) * (q[1] - q[0])) @ H.T
    ph = 1j ** np.arange(N)
    B = ph[:, None] * A * ph.conj()
    return tn(A + B) + tn(A - B)


def closed(t, r):
    k = np.arange(1, 4001, 2)
    return 2 * np.sqrt(2) * 8 / np.pi ** 2 * (np.exp(-np.pi * k * k * (np.tan(np.pi / 4 - t) / 2 + r)) / k ** 2).sum()


print("1  blocks against brute force")
def brute(n, t, r):
    X = np.array([[0, 1], [1, 0]]) / 2; Y = np.array([[0, -1j], [1j, 0]]) / 2
    add = lambda a: sum(np.kron(np.kron(np.eye(2 ** i), a), np.eye(2 ** (n - i - 1))) for i in range(n))
    w = np.array([1.])
    for _ in range(n): w = np.kron(w, [np.cos(t), np.sin(t)])
    th = np.cos(2 * t) / 2
    f = wave(np.sqrt(np.pi / (n * th)), np.sqrt(r * 2 * th * n))
    fs = []
    for a in (X, Y):
        e, v = np.linalg.eigh(add(a)); fs.append((v * f(np.round(2 * e) / 2)) @ v.conj().T)
    return sum(tn(w[:, None] * (fs[0] + s * fs[1]) * w) for s in (1, -1))
for n, t, r in ((5, .6, .02), (7, .7, .01)):
    a, b = brute(n, t, r), score_xy(n, t, r); print("  ", n, t, a, b); assert abs(a - b) < 1e-9

print("2  counts along x and y, noise s^2 = r n cos2t: S at three n; Fock limit; closed-form bound")
for t, r, ns in ((.70, 0., (101, 401, 1201)), (.70, .02, (101, 401, 1201)), (.60, 0., (51, 101, 301))):
    row = [score_xy(n, t, r) for n in ns]
    lim, cl = score_fock(t, r), closed(t, r)
    print("   t=%.3f r=%.2f n=%s" % (t, r, ns), np.round(row, 4), round(lim, 4), round(cl, 4))
    assert abs(row[-1] - lim) < min(.08, abs(row[1] - lim)) and lim > cl - 1e-6

print("3  counts along x and z: 2 sqrt(Ez^2+Ex^2), n=41,161,321; limit")
def xz(n, t, s):
    k = np.arange(1, 2001, 2)
    ez = (4 / np.pi / k * (-1.) ** ((k - 1) // 2) * np.exp(-.5 * (k * np.pi * s) ** 2)).sum() if s else 1.
    ex = 0
    for j, m, w, Jx in blocks(n, t):
        e, v = np.linalg.eigh(Jx)
        g = 2 * Phi(e / s) - 1 if s else np.sign(e)
        A, Af = (v * np.sign(e)) @ v.T, (v * g) @ v.T
        ex += (np.outer(w, w) * A * Af).sum()
    return 2 * np.hypot(ez, ex), 2 * np.hypot(ez, 4 * t / np.pi)
for t, s in ((.3, 0.), (.3, .2), (.3, .3), (.1, .1)):
    v = [xz(n, t, s) for n in (41, 161, 321)]
    print("   t=%.2f s=%.2f" % (t, s), np.round([a[0] for a in v], 4), round(v[0][1], 4))
    assert abs(v[-1][0] - v[-1][1]) < .02

print("4  sum_m || sqrt(rho)(P_m - P_{m+1})sqrt(rho) ||_1 at t=0.5: along x (times sqrt n), along z")
for n in (25, 101, 301):
    dx = dz = 0
    for j, m, w, Jx in blocks(n, .5):
        v = np.linalg.eigh(Jx)[1] * w[:, None]
        v = np.hstack([0 * v[:, :1], v, 0 * v[:, :1]])
        a = (v * v).sum(0); c = (v[:, 1:] * v[:, :-1]).sum(0)
        dx += np.sqrt(np.maximum((a[1:] + a[:-1]) ** 2 - 4 * c ** 2, 0)).sum(); dz += 2 * (w ** 2).sum()
    print("   n=%d  x: %.4f (%.3f)   z: %.4f" % (n, dx, dx * n ** .5, dz))
    assert dx * n ** .5 < 4 and dz > 1.99

print("5  coherent kernel: diagonal effect, conditional KL against (j+1)^2/(4 s^4)")
z, wz = np.polynomial.legendre.leggauss(400)
for j in (.5, 3, 20):
    m = np.arange(-j, j + .5)
    lb = np.array([lgamma(2 * j + 2) - lgamma(j + k + 1) - lgamma(j - k + 1) for k in m])
    d = np.exp(lb[:, None] + np.outer(j + m, np.log((1 + z) / 2)) + np.outer(j - m, np.log((1 - z) / 2))) / 2
    assert np.allclose(d @ wz, 1) and np.allclose((2 * j + 1) / 2, d.sum(0))
    assert np.allclose(d @ (wz * z) * (j + 1), m)
    s = 1.2 * np.sqrt((j + 1) / 2)
    y = np.linspace(-j - 9 * s, j + 9 * s, 4001); dy = y[1] - y[0]
    g = lambda u: np.exp(-u * u / 2 / s ** 2) / s / np.sqrt(2 * np.pi)
    K = g(y[None] - (j + 1) * z[:, None])
    worst = max((g(y - k) * np.log(np.maximum(g(y - k), 1e-300) / ((d[i] * wz) @ K + 1e-300))).sum() * dy for i, k in enumerate(m))
    print("   j=%.1f KL %.5f <= %.5f" % (j, worst, (j + 1) ** 2 / 4 / s ** 4)); assert worst <= (j + 1) ** 2 / 4 / s ** 4
n, t = 41, .5
Ej = sum((w ** 2).sum() * j * (j + 1) for j, m, w, _ in blocks(n, t))
assert abs(Ej - (.75 * n + n * (n - 1) / 4 * np.cos(2 * t) ** 2)) < 1e-6

print("6  traces of group commutators")
def herm(d):
    a = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d)); return a + a.conj().T
def ex(a, t):
    e, v = np.linalg.eigh(a); return (v * np.exp(1j * t * e)) @ v.conj().T
c1, c2 = np.zeros((5, 5), complex), np.zeros((5, 5), complex)
for c in (c1, c2): c[:2, :2] = herm(2) / 3; c[2:, 2:] = herm(3) / 3
rho = np.diag([.2, .2, .2, .2, .2]) + np.diag([.05, .05, -.1 / 3, -.1 / 3, -.1 / 3])
c1 -= np.trace(rho @ c1) * np.eye(5); c2 -= np.trace(rho @ c2) * np.eye(5)
C = c1 @ c2 - c2 @ c1; V = np.trace(rho @ C @ C.conj().T).real
for n in (1e4, 1e6, 1e8):
    b = (4 / (n * V)) ** .25
    g = np.trace(rho @ ex(c1, b) @ ex(c2, b) @ ex(c1, -b) @ ex(c2, -b)) ** n
    h = np.trace(rho @ ex(c1, b) @ ex(c2, b) @ ex(c1, -b) @ ex(c2, -2 * b)) ** n
    print("   n=%.0e  mirrored pair %.5f (e^-2=%.5f), off-diagonal %.1e" % (n, abs(g), np.exp(-2), abs(h)))
assert abs(g - np.exp(-2)) < .01
X = np.array([[0, 1], [1, 0]]) / 2; Y = np.array([[0, -1j], [1j, 0]]) / 2
for gam in (0., 1., 5., 50.):
    n = 1e8; c = gam / np.sqrt(n); b = 2 * (n + (n * c) ** 2) ** -.25
    r = np.diag([1 + c, 1 - c]) / 2
    g = np.trace(r @ ex(X, b) @ ex(Y, b) @ ex(X, -b) @ ex(Y, -b)) ** n
    ph, sg = n * c * b * b / 2, n * b ** 4 / 4
    print("   sqrt(n)cos2t=%4.0f  Re %.5f  predicted %.5f" % (gam, g.real, np.cos(ph) * np.exp(-sg / 2)))
    assert abs(g.real - np.cos(ph) * np.exp(-sg / 2)) < 2e-3 and g.real <= np.exp(-2) + 1e-3

print("7  || [a, rho_AE] || for two-qubit isotropic states of visibility v")
bell = np.zeros(4); bell[[0, 3]] = 2 ** -.5
for v in (1., .99, .9):
    e, u = np.linalg.eigh(v * np.outer(bell, bell) + (1 - v) * np.eye(4) / 4)
    psi = (u * np.sqrt(np.maximum(e, 0))).reshape(2, 2, 4)        # A,B,E
    M = psi.transpose(0, 2, 1).reshape(8, 2); R = M @ M.conj().T
    print("   v=%.2f" % v, [round(np.linalg.norm(np.kron(a, np.eye(4)) @ R - R @ np.kron(a, np.eye(4))), 5) for a in (X, Y)])
print("all checks passed")
