"""Referee 2, Theorem E: (1) which zero-frequency modes scramble how fast, (2) where two of them merge,
(3) the same clock built as rotate / dephase in the eigenbasis of L / rotate, with no generator at all."""
import numpy as np
from e2_tie import gen, modes, mp, q0

q = float(q0)
L = np.array([[1, q, 1], [q, -4 / 3, 0], [1, 0, 0]])


def D(X): return L @ X @ L - (L @ L @ X + X @ L @ L) / 2


# (1) first-order rates inside the still block, split by symmetry
E = lambda a, b: np.outer(np.eye(3)[a], np.eye(3)[b])
basis = {"imaginary part of the 1-2 coherence": [(E(0, 1) - E(1, 0)) / 2 ** .5],
         "real part of the 1-2 coherence and level fillings": [(E(0, 1) + E(1, 0)) / 2 ** .5, E(0, 0), E(1, 1), E(2, 2)]}
for name, bs in basis.items():
    m = np.array([[np.sum(a * D(b)) for b in bs] for a in bs])
    w, v = np.linalg.eigh(m)
    for x, c in zip(w, v.T):
        print(f"{name}: rate {-x:.6f} s^2, weight on the coherence {c[0]**2:.3f}")
print("claimed limit for a frequency-1 transition: 2.323790 s^2; for a frequency-0 transition: 0\n")


# (2) merging point, q re-tuned to the tie each time
def zero_im(t):
    g = lambda x: (lambda a: (a[0].imag - a[1].imag) / t ** 2)(modes(t, x)[0])
    x = mp.findroot(g, (q0, q0 + t), solver="secant", tol=1e-25)
    return max(abs(z.imag) for z in modes(t, x)[1])


mp.mp.dps = 30
a, b = mp.mpf("0.006"), mp.mpf("0.01")
for _ in range(14):
    m = (a + b) / 2
    a, b = (a, m) if zero_im(m) > 1e-10 else (m, b)
print("two still modes merge at s^2 between", mp.nstr(a, 6), "and", mp.nstr(b, 6), "\n")

# (3) split-step clock. Dephasing exp(-dt s^2 (l_a-l_b)^2/2) is exactly a look at L with the result ignored.
s2 = 0.003
qq = float(q0 + mp.mpf("0.089067") * s2)
L[0, 1] = L[1, 0] = qq
l, V = np.linalg.eigh(L)
Ph = np.array([0, 0, 1.0])


def one_step(X, dt):
    h = np.exp(-1j * dt / 2 * (Ph[:, None] - Ph[None, :]))
    X = V.T @ (h * X) @ V
    X = X * np.exp(-dt * s2 * (l[:, None] - l[None, :]) ** 2 / 2)
    return h * (V @ X @ V.T)


def ticks(dt):
    S = np.array([one_step(E(a, b).astype(complex), dt).ravel() for a in range(3) for b in range(3)]).T
    w = np.log(np.linalg.eigvals(S)) / dt
    w = w[abs(w + 1j) < .5]
    return w[np.argsort(w.real)]


c, f = ticks(0.2), ticks(0.1)
r = (4 * f - c) / 3                       # Richardson, step error is dt^2
for x in r:
    e = 1 + x.imag
    print(f"split-step clock: e/s^4 = {e/s2**2:.5f}, rate/s^2 = {-x.real/s2:.5f}, ratio = {-x.real/np.sqrt(2*e):.4f}")
