"""Checks for ADVERSARY.md. NumPy only, a few seconds.

Everything is exact state-vector or closed-form arithmetic. "Word error" is always
max over the times checked of 1 - P(register reads x | input x), including the
last time. "Gap" is the difference in acceptance probability between the uniform
superposition of all words and the uniform mixture of the same words, with the
word measured at the end.
"""
import math
import numpy as np

H1 = np.array([[1, 1], [1, -1]]) / math.sqrt(2)


def apply1(psi, u, q, n):
    """Apply u to bit q of the last n bits of psi, shape (batch, 2**n)."""
    s = psi.shape
    psi = psi.reshape(s[0], 2**q, 2, 2 ** (n - q - 1))
    return np.einsum("ab,xibj->xiaj", u, psi).reshape(s)


# ---------- A. weak collective probe, one meter, n two-qubit gates ----------
def collective(n):
    """exp(-i theta X_i Y_m) on each i in turn, n*theta = pi/2, meter from |0>."""
    th = math.pi / (2 * n)
    X = np.array([[0, 1], [1, 0]])
    Y = np.array([[0, -1j], [1j, 0]])
    d = 2**n

    def run(inp):
        psi = np.zeros((2, d), complex)
        psi[0] = inp
        err = []
        for i in range(n):
            xpart = apply1(psi, X, i, n)
            psi = math.cos(th) * psi - 1j * math.sin(th) * (Y @ xpart)
            err.append(psi)
        return psi, err

    x = np.zeros(d); x[5 % d] = 1
    out, hist = run(x)
    werr = max(1 - np.sum(abs(p[:, 5 % d]) ** 2) for p in hist)
    acc_mix = np.sum(abs(out[1]) ** 2)   # same for every x by X covariance
    acc_coh = np.sum(abs(run(np.ones(d) / math.sqrt(d))[0][1]) ** 2)
    return werr, acc_coh - acc_mix


def collective_closed(n):
    th = math.pi / (2 * n)
    # mixture: angle theta*(n-2k), k binomial; E sin^2 = (1-cos(2 theta)^n)/2
    return 1 - math.cos(th) ** (2 * n), 1 - (1 - math.cos(2 * th) ** n) / 2


def collective_parallel(n):
    """Same probe with ONE layer touching the register. Meters are prepared in
    |0>_logical = (|+i...+i> + |-i...-i>)/sqrt2, each couples to its own bit, and the
    meters are read coherently in span of the two branches. Full 2n-qubit state."""
    d = 2**n; th = math.pi / (2 * n)
    X = np.array([[0, 1], [1, 0]]); Y = np.array([[0, -1j], [1j, 0]])
    G = math.cos(th) * np.eye(4) - 1j * math.sin(th) * np.kron(X, Y)
    a, b = np.array([1, 1j]) / math.sqrt(2), np.array([1, -1j]) / math.sqrt(2)
    A = B = np.ones(1)
    for _ in range(n): A, B = np.kron(A, a), np.kron(B, b)
    one = (A - B) / (1j * math.sqrt(2))

    def run(inp):
        psi = np.kron(inp, (A + B) / math.sqrt(2)).reshape([2] * (2 * n))
        for i in range(n):
            psi = np.moveaxis(psi, (i, n + i), (0, 1)); s = psi.shape
            psi = np.moveaxis((G @ psi.reshape(4, -1)).reshape(s), (0, 1), (i, n + i))
        return psi.reshape(d, d)

    x = np.zeros(d); x[5 % d] = 1
    m, c = run(x), run(np.ones(d) / math.sqrt(d))
    acc = lambda p: np.sum(abs(p @ one.conj()) ** 2)
    return 1 - np.sum(abs(m[5 % d]) ** 2), acc(c) - acc(m)


def average_loophole(n, j):
    """Do a destructive X test only on words whose first j bits are 0. Average word
    error and gap, for the uniform superposition of just those words."""
    b = 2 ** (n - j)
    return 2.0**-j * (1 - 1 / b**1), 1 - 1 / b


# ---------- B. quantum-Zeno probe ----------
def zeno(n, m, read_at=None):
    """m rounds. Each: rotate control by pi/2m; controlled-H on each register bit,
    one two-qubit gate at a time; phase -1 when control=1 and register != 0 (all of
    this diagonal in the word, done on ancilla copies); controlled-H back.
    read_at: number of the round after which the word is really measured."""
    d = 2**n
    th = math.pi / (2 * m)
    R = np.array([[math.cos(th), -math.sin(th)], [math.sin(th), math.cos(th)]])

    def step(psi, track=None):
        psi = R @ psi
        if track is not None: track(psi)
        for q in range(n):
            psi = np.vstack([psi[:1], apply1(psi[1:], H1, q, n)])
            if track is not None: track(psi)
        psi = psi.copy(); psi[1, 1:] *= -1
        for q in range(n):
            psi = np.vstack([psi[:1], apply1(psi[1:], H1, q, n)])
            if track is not None: track(psi)
        return psi

    errs = []
    x = 3 % d
    psi = np.zeros((2, d)); psi[0, x] = 1
    for _ in range(m):
        psi = step(psi, lambda p: errs.append(1 - np.sum(p[:, x] ** 2)))
    acc_mix = np.sum(psi[1] ** 2)
    psi = np.zeros((2, d)); psi[0] = 1 / math.sqrt(d)
    for _ in range(m):
        psi = step(psi)
    return max(errs), np.mean(errs), np.sum(psi[1] ** 2) - acc_mix


def zeno_read_once(n, m):
    """A real blind word measurement after a uniformly random round, both inputs."""
    d = 2**n; th = math.pi / (2 * m)
    R = np.array([[math.cos(th), -math.sin(th)], [math.sin(th), math.cos(th)]])

    def step(psi):                      # one full round: control=1 gets 2|u><u|-1
        psi = R @ psi
        b = psi[1]
        psi[1] = 2 * b.mean(axis=0, keepdims=True) - b
        return psi

    def acc(inp):
        tot = 0
        for r in range(1, m):
            psi = np.zeros((2, d)); psi[0] = inp
            for _ in range(r): psi = step(psi)
            for y in range(d):
                col = np.zeros((2, d)); col[:, y] = psi[:, y]
                if np.sum(col**2) < 1e-14: continue
                for _ in range(m - r): col = step(col)
                tot += np.sum(col[1] ** 2)
        return tot / (m - 1)

    x = np.zeros(d); x[0] = 1
    return acc(np.ones(d) / math.sqrt(d)) - acc(x)


# ---------- C. two incompatible observables, both redundantly recorded ----------
def shor(L=3):
    N = L * L
    Xs = lambda S, v: v[np.arange(2**N) ^ sum(1 << q for q in S)]
    Zs = lambda S, v: v * (-1.0) ** np.array([bin(i & sum(1 << q for q in S)).count("1") for i in range(2**N)])
    plus = np.zeros(2**L); plus[0] = plus[-1] = 1 / math.sqrt(2)
    minus = plus.copy(); minus[-1] *= -1
    z0 = z1 = np.ones(1)
    for _ in range(L): z0, z1 = np.kron(z0, plus), np.kron(z1, minus)
    blocks = [[L * b + j for j in range(L)] for b in range(L)]
    combs = [[L * b + j for b in range(L)] for j in range(L)]
    zrec = [(z0 @ Xs(S, z0), z1 @ Xs(S, z1)) for S in blocks]
    p, m_ = (z0 + z1) / math.sqrt(2), (z0 - z1) / math.sqrt(2)
    xrec = [(p @ Zs(S, p), m_ @ Zs(S, m_)) for S in combs]
    return np.round(zrec, 12).tolist(), np.round(xrec, 12).tolist()


if __name__ == "__main__":
    print("A. weak collective probe: n, word error, gap (simulated) | closed form")
    for n in (4, 8, 12):
        print("  ", n, *("%.4f" % v for v in collective(n)), "|", *("%.4f" % v for v in collective_closed(n)))
    print("   one register layer, cat meter (full state): ", 6, *("%.4f" % v for v in collective_parallel(6)), "| closed", *("%.4f" % v for v in collective_closed(6)))
    print("   average-error loophole n=50, j=20: average error %.1e, gap %.7f" % average_loophole(50, 20))
    for n in (100, 1000, 10**6):
        print("  ", n, "closed form", *("%.7f" % v for v in collective_closed(n)))
    print("B. Zeno probe: n, rounds, max word error over every gate, mean, gap, sin^2(pi/2m)")
    for n, m in ((6, 10), (10, 10), (10, 30), (12, 30), (12, 100)):
        e, a, g = zeno(n, m)
        print("  ", n, m, "%.5f %.5f %.5f %.5f" % (e, a, g, math.sin(math.pi / 2 / m) ** 2))
    print("   gap left when the word is really read once, after a random round:")
    for n, m in ((6, 20), (8, 20)): print("  ", n, m, "%.4f" % zeno_read_once(n, m))
    z, x = shor()
    print("C. Shor code. Z-logical records on 3 disjoint blocks (values on |0>,|1>):", z)
    print("   X-logical records on 3 disjoint combs (values on |+>,|->):", x)
    print("D. numbers")
    for name, n, T in (("lab", 50, 100), ("one bit, Planck rate, 4.35e17 s", 1, 4.35e17 / 5.39e-44)):
        e = 1 / (n * T * T)
        N = 2 * math.log(1 / e) / math.log(1 / (4 * 0.01 * 0.99))
        print("  ", name, "T=%.2g" % T, "1/(nT^2)=%.2g" % e, "zero-failure runs at 95%%: %.2g per word per time" % (3 / e), "repetition copies at 1%% independent error: %.0f" % N)
    print("   50 bits at 99.9%% each: word error %.3f" % (1 - 0.999**50))
