"""Second method, sharing no code with core.py.

Builds random non-diagonal group elements as complex matrices, puts them into V as one big
matrix, and gets every trace from powers of that matrix.  Compares with three families.
Run:  python check_independent.py     (needs numpy; about a second)
"""
import numpy as np

rng = np.random.default_rng(3)
cplx = lambda n: rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))


def su(n):
    q, r = np.linalg.qr(cplx(n))
    q = q @ np.diag(np.diag(r) / abs(np.diag(r)))
    return q / np.linalg.det(q) ** (1 / n)


def sl2(eps=0.35):
    m = su(2) @ (np.eye(2) + eps * cplx(2))
    return m / np.sqrt(np.linalg.det(m))


def block(*ms):
    n = sum(m.shape[0] for m in ms)
    out, i = np.zeros((n, n), complex), 0
    for m in ms:
        d = m.shape[0]
        out[i:i + d, i:i + d] = m
        i += d
    return out


kr = np.kron
c1 = lambda z: np.array([[z]], complex)


def element():
    """(s, colour, weak, phase) with phase = exp(i t), hypercharge Y acting as exp(6 i t Y)."""
    return sl2(), su(3), su(2), np.exp(1j * rng.uniform(0, 2 * np.pi))


def inverse(g):
    s, c, w, u = g
    return np.linalg.inv(s), np.linalg.inv(c), np.linalg.inv(w), 1 / u


def family(g):
    s, c, w, u = g
    cb = c.conj() if np.allclose(c @ c.conj().T, np.eye(3)) else None
    return (np.trace(c) * np.trace(w) * u + np.trace(cb) * (u ** -4 + u ** 2)
            + np.trace(w) * u ** -3 + u ** 6)


def v12(g, quartets=1):
    s, c, w, u = g
    four = block(u * c, c1(u ** -3))
    return block(kr(s, w), kr(s.conj(), np.diag([u ** 3, u ** -3])), *[four] * quartets)


def v21(g):
    s, c, w, u = g
    return block(s, s, s, u * kr(c, w), u ** -4 * c.conj(), u ** 2 * c.conj(), u ** -3 * w, c1(u ** 6))


def v5(g, singles):
    s, c, w, u = g
    return block(s, u ** -2 * c, u ** 3 * w, np.eye(singles))


def wedge(M, r):
    """Trace of Lambda^r by Newton's identities."""
    p = [np.trace(np.linalg.matrix_power(M, i)) for i in range(r + 1)]
    e = [1]
    for m in range(1, r + 1):
        e.append(sum((-1) ** (i - 1) * e[m - i] * p[i] for i in range(1, m + 1)) / m)
    return e[r]


sym2 = lambda M: (np.trace(M) ** 2 + np.trace(M @ M)) / 2


def matter(kind, g):
    if kind == 'SL(12,C) 6 L2 + 3 S2*':
        M = v12(g); D = np.linalg.inv(M)
        x = 6 * wedge(M, 2) + 3 * sym2(D)
        return x + np.conj(x)
    if kind == 'SL(12,C) L2* + 2 S2 + 2 (V x V-bar)*':
        M = v12(g); D = np.linalg.inv(M)
        x = wedge(D, 2) + 2 * sym2(M)
        return x + np.conj(x) + 2 * abs(np.trace(D)) ** 2
    if kind == 'SL(20,C) 3 L2 + 2 S2*':
        M = v12(g, 3); D = np.linalg.inv(M)
        x = 3 * wedge(M, 2) + 2 * sym2(D)
        return x + np.conj(x)
    if kind == 'SL(21,C) L2 + 17 V*':
        M = v21(g); D = np.linalg.inv(M)
        x = wedge(M, 2) + 17 * np.trace(D)
        return x + np.conj(x)
    if kind == 'SL(16,C) V + L2 + L3 + L4 + 2 L5* + L6':
        M = v5(g, 9); D = np.linalg.inv(M)
        x = sum(wedge(M, r) for r in (1, 2, 3, 4, 6)) + 2 * wedge(D, 5)
        return x + np.conj(x)


ok = True
for kind in ('SL(12,C) 6 L2 + 3 S2*', 'SL(12,C) L2* + 2 S2 + 2 (V x V-bar)*', 'SL(20,C) 3 L2 + 2 S2*',
             'SL(21,C) L2 + 17 V*', 'SL(16,C) V + L2 + L3 + L4 + 2 L5* + L6'):
    worst, scale = 0, 0
    for _ in range(10):
        g = element()
        h = inverse(g)
        lhs = matter(kind, g) - matter(kind, h)
        t = np.trace(g[0])
        rhs = 3 * (t - np.conj(t)) * (family(g) - family(h))
        worst, scale = max(worst, abs(lhs - rhs)), max(scale, abs(rhs))
    good = worst < 1e-6 * scale
    ok &= good
    print('PASS' if good else 'FAIL', kind, f'largest mismatch {worst:.1e} against {scale:.1e}')

# SO(14,C): (S+ - S-)^2 = (-1)^7 det(1 - g) on the vector, with no spinor weights used
for name, build in {
    '10 + (2,1) x weak': lambda s, c, w, u, ten: (block(ten, kr(s, w)), np.trace(s) - np.trace(w)),
    '10 + 2(2,1)': lambda s, c, w, u, ten: (block(ten, s, s), np.trace(s) - 2),
    '6 + left-right': lambda s, c, w, u, ten: (
        block(u ** -2 * c, u ** 2 * c.conj(), kr(s, w), kr(s.conj(), np.diag([u ** 3, u ** -3]))), None)}.items():
    worst = 0
    for _ in range(10):
        g = element()
        s, c, w, u = g
        ten = block(u ** -2 * c, u ** 2 * c.conj(), u ** 3 * w, u ** -3 * w.conj())
        M, f = build(s, c, w, u, ten)
        lhs = -np.linalg.det(np.eye(14) - M)
        fam = family(g) - family(inverse(g))
        if f is None:                                  # E(6) (chi_a - chi_w)(chi_b - chi_q)
            q = u ** 3 + u ** -3
            fam /= (np.trace(w) - q)
            f = (np.trace(s) - np.trace(w)) * (np.conj(np.trace(s)) - q)
        worst = max(worst, abs(lhs - (f * fam) ** 2) / abs(lhs))
    ok &= worst < 1e-8
    print('PASS' if worst < 1e-8 else 'FAIL', 'SO(14,C)', name, f'relative mismatch {worst:.1e}')
print('ALL PASS' if ok else 'SOMETHING FAILED')
raise SystemExit(not ok)
