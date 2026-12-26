"""Referee's own checks for T05-48. Shares no code with ../scripts. Run: python referee/checks.py (about a minute)."""
import os
os.environ.setdefault('OMP_NUM_THREADS', '1')
import numpy as np
from functools import reduce
from scipy.linalg import expm, null_space
from scipy.optimize import minimize

I, X, Y, Z = np.eye(2, dtype=complex), np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.diag([1. + 0j, -1])
k = lambda *a: reduce(np.kron, a)
rng = np.random.default_rng(1)


def ptrace(r, dims, keep):
    n = len(dims)
    t = r.reshape(dims * 2)
    for q in sorted(set(range(n)) - set(keep), reverse=True):
        t = np.trace(t, axis1=q, axis2=q + t.ndim // 2)
    m = int(np.prod([dims[q] for q in keep]))
    return t.reshape(m, m)


def lowest_pt(r):
    return np.linalg.eigvalsh(r.reshape(2, 2, 2, 2).transpose(0, 3, 2, 1).reshape(4, 4))[0]


ket = lambda *b: k(*[np.eye(2)[:, [i]] for i in b])
proj = lambda v: v @ v.conj().T
swap = (k(I, I) + k(X, X) + k(Y, Y) + k(Z, Z)) / 2

print('A. A pre-entangled mediator: order A, Q1, Q2, B. A-Q1 and Q2-B couplings always commute.')
bell = (ket(0, 0) + ket(1, 1)) / 2**.5
s0 = proj(k(ket(0), bell, ket(0)))
HA, HB = k(swap, I, I), k(I, I, swap)
U = expm(-1j * np.pi / 2 * HA) @ expm(-1j * np.pi / 2 * HB)
r = ptrace(U @ s0 @ U.conj().T, [2] * 4, [0, 3])
print('   largest commutator', np.abs(HA @ HB - HB @ HA).max(), ' partial transpose of AB', round(lowest_pt(r), 6))
sig = 0
for _ in range(20):
    out = []
    WA, WB = expm(-1j * rng.uniform(0, 6) * HA), expm(-1j * rng.uniform(0, 6) * HB)
    for a in (0, 1):
        s = WB @ WA @ proj(k(ket(a), bell, ket(0))) @ (WB @ WA).conj().T
        out.append(ptrace(s, [2] * 4, [3]))
    sig = max(sig, np.abs(out[0] - out[1]).max())
print('   largest signal A to B:', f'{sig:.0e}')

print('B. Couplings written down as ZZ and ZZ (they commute) plus an M-only turn X. Order A, M, B.')
h1, h2, hm = k(Z, Z, I), k(I, Z, Z), k(I, X, I)
print('   written couplings commute:', np.allclose(h1 @ h2, h2 @ h1))
Ut = expm(-1j * .8 * h2) @ expm(-1j * .7 * hm) @ expm(-1j * .6 * h1)
plus = (ket(0) + ket(1)) / 2**.5
yp = (ket(0) + 1j * ket(1)) / 2**.5
out = [ptrace(Ut @ proj(k(ket(a), plus, plus)) @ Ut.conj().T, [2] * 3, [2]) for a in (0, 1)]
print('   signal A to B:', round(np.abs(out[0] - out[1]).max(), 4))


def lie(gens):
    vec = lambda M: np.r_[M.real.ravel(), M.imag.ravel()]
    B, V = [], np.zeros((0, 2 * gens[0].size))
    todo = list(gens)
    while todo:
        g = todo.pop()
        v = vec(g)
        v = v - V.T @ (V @ v)
        v = v - V.T @ (V @ v)
        if np.linalg.norm(v) > 1e-9 * max(1, np.linalg.norm(g)):
            V = np.vstack([V, v / np.linalg.norm(v)])
            h = len(g)
            nb = (v[:h * h] + 1j * v[h * h:]).reshape(h, h) / np.linalg.norm(v)
            todo += [nb @ b - b @ nb for b in B]
            B.append(nb)
    return B


print('C. Smallest clashing case: A turns, B turns, A-M through Z, M-B through X, no M-only turns.')
P3 = [X, Y, Z]
gens = [1j * k(p, I, I) for p in P3] + [1j * k(I, I, p) for p in P3] + [1j * k(p, Z, I) for p in P3] + [1j * k(I, X, p) for p in P3]
B = lie(gens)
print('   dimension of the available Lie algebra:', len(B), '(all of su(8) would be 63)')
B = [b / np.abs(np.linalg.eigvals(b)).max() for b in B]
# can A's unknown state be moved into M, with B as a tool? start M in |+>, B in |0>
states = [ket(0), ket(1), plus, yp]


def loss(p):
    U = expm(sum(a * b for a, b in zip(p[:21], B))) @ expm(sum(a * b for a, b in zip(p[21:], B)))
    s = [ptrace(U @ proj(k(a, plus, ket(0))) @ U.conj().T, [2] * 3, [1]) for a in states]
    # M's four output states must have the inputs' inner products: purity 1 and overlaps 0, 1/2, 1/2
    G = np.array([[np.trace(a @ b).real for a in s] for b in s])
    G0 = np.array([[abs(a.conj().T @ b)[0, 0]**2 for a in states] for b in states])
    return ((G - G0)**2).sum()


best = min((minimize(loss, rng.normal(size=42), method='BFGS', options=dict(maxiter=250)).fun for _ in range(4)))
print('   best loading error (zero means A can be fully written into M):', f'{best:.0e}')
gA = lie(gens[:3] + gens[6:9])
print('   A-M couplings alone: dimension', len(gA), '; they keep Z of M, so A alone cannot write itself in')

print('D. The odd ball inside an ordinary (k+1)-level system, k=(d-1)/2.')


def ball_to_matrix(p, q, x):
    kk = len(x)
    M = np.zeros((kk + 1, kk + 1), complex)
    M[0, 0], M[1:, 1:], M[0, 1:], M[1:, 0] = p, q * np.eye(kk) / kk, x.conj() / kk**.5, x / kk**.5
    return M


for d in (3, 5, 7):
    kk = (d - 1) // 2
    bad = 0
    for _ in range(300):
        b = rng.normal(size=d)
        b /= np.linalg.norm(b)
        x = (b[1:1 + kk] + 1j * b[1 + kk:]) / 2
        w = np.linalg.eigvalsh(ball_to_matrix((1 + b[0]) / 2, (1 - b[0]) / 2, x))
        bad = max(bad, abs(w[0]), abs(w.sum() - 1))
    # the coupling sigma_z x (1, -1, ..., -1) keeps this family
    H = np.kron(Z, np.diag([1] + [-1] * kk))
    s = np.kron(proj(plus), ball_to_matrix((1 + b[0]) / 2, (1 - b[0]) / 2, x))
    U = expm(-0.5j * .9 * H)
    t = U @ s @ U.conj().T
    blocks = [[t.reshape(2, kk + 1, 2, kk + 1)[i, :, j, :] for j in (0, 1)] for i in (0, 1)]
    form = max(np.abs(M[1:, 1:] - M[1, 1] * np.eye(kk)).max() for row in blocks for M in row)
    # smallest effect on the big system that acts on the family as (1 + e.b)/2 with e transverse has top eigenvalue (1+k)/2
    v = np.r_[1, np.sqrt(kk), np.zeros(kk - 1)] / 2**.5
    print(f'   d={d}: pure ball states are boundary density matrices (error {bad:.0e}); coupling keeps the family (error {form:.0e});'
          f' transverse sharp effect needs eigenvalue {v @ v:.1f}', '<= 1, fine' if v @ v < 1 + 1e-9 else '> 1, not a quantum effect')

print('E. Couplings of the form L=beta_n+iF, F a rotation fixing n: L^2 allowed forces F^2=-1 off the axis. Which d have such an F?')
for d in range(1, 9):
    # C = beta_n + E with E n = 0. L^2=C^2-F^2+i(CF+FC). Allowed real part has equal diagonal on the transverse block:
    # (1,1) entry of C^2-F^2 on (1,0) is 1, so 1 = (E^2-F^2)_transverse up to rotations. With real spectra E=0, so F^2=-1 on d-1 dims.
    # A real antisymmetric F with F^2=-1 exists only in even dimension: check by the best spectrum.
    m = d - 1
    def f(p):
        A = np.zeros((m, m)); A[np.triu_indices(m, 1)] = p
        A = A - A.T
        return ((A @ A + np.eye(m))**2).sum()
    n = m * (m - 1) // 2
    val = m if n == 0 else min(minimize(f, rng.normal(size=n)).fun for _ in range(5))
    print(f'   d={d}: best |F^2+1|^2 = {val:.1e}', '(coupling exists)' if val < 1e-8 else '(none)')
