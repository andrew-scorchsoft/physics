"""Checks for T05-48. Run: python scripts/verify.py (NumPy and SciPy, well under a minute)."""
import os
os.environ.setdefault('OMP_NUM_THREADS', '1')
import itertools
import numpy as np
from scipy.linalg import expm, block_diag
from lib import *
from search import min_prob

rng = np.random.default_rng(7)
ok = True


def check(name, cond, info=''):
    global ok
    ok &= bool(cond)
    print(('PASS ' if cond else 'FAIL ') + name, info)


# ---------- 1. Lemma 1: which linear maps have <phi|T(|psi><psi|)|phi> = 0 for orthogonal pairs ----------
def filter_dim(n):
    """Dimension of the solution space, by rank over a large prime with exact integers."""
    p = 2**31 - 1
    basis = []
    for i in range(n):
        for j in range(n):
            E = np.zeros((n, n), object); E[:] = 0
            E[i, j] = 1
            basis.append(E)
    # work with complex-linear T on M_n and pairs (rank-one nilpotents N, N') treated as independent (polarised form)
    rows = []
    r = np.random.default_rng(3)
    for _ in range(n**4 + 20):
        def nil():
            u = [int(x) for x in r.integers(-9, 10, n)]
            v = [int(x) for x in r.integers(-9, 10, n)]
            u[0] = u[0] or 1
            k = max(range(n), key=lambda i: abs(u[i]))
            v = [x * u[k] for x in v]
            v[k] = 0
            v[k] = -sum(v[i] * u[i] for i in range(n)) // u[k]
            return [u[i] * v[j] for i in range(n) for j in range(n)]
        a, b = nil(), nil()
        rows.append([(x * y) % p for x in a for y in b])
    M = np.array(rows, dtype=object)
    rank = 0
    cols = M.shape[1]
    for c in range(cols):
        piv = next((i for i in range(rank, len(M)) if M[i, c] % p), None)
        if piv is None:
            continue
        M[[rank, piv]] = M[[piv, rank]]
        M[rank] = M[rank] * pow(int(M[rank, c]), -1, p) % p
        f = M[rank + 1:, c]
        nz = np.nonzero(f)[0] + rank + 1
        M[nz] = (M[nz] - np.outer(M[nz, c], M[rank])) % p
        rank += 1
    return cols - rank


for n in (2, 3):
    check(f'1. Only maps s -> Ks + sK* survive, size {n}', filter_dim(n) == 2 * n * n - 1, f'dimension {filter_dim(n)}')
# size 4 (two qubits): floating point is enough
N = []
for _ in range(400):
    def nil4():
        u, v = rng.normal(size=4) + 1j * rng.normal(size=4), rng.normal(size=4) + 1j * rng.normal(size=4)
        v -= u.conj() * (v @ u) / (u.conj() @ u)
        return np.outer(u, v).ravel()
    N.append(np.kron(nil4(), nil4()))
sv = np.linalg.svd(np.array(N), compute_uv=False)
check('1. The same for two qubits, size 4', 256 - np.sum(sv > 1e-9 * sv[0]) == 31, f'dimension {256 - np.sum(sv > 1e-9 * sv[0])}')

# ---------- 2. The commutator identities, exact integers ----------
k = 4
ints = lambda: rng.integers(-5, 6, (k, k))
C1, D1, C2, D2 = ints(), ints(), ints(), ints()
L1, L2 = C1 + 1j * D1, C2 + 1j * D2
to_real = np.array([[1, 0, 0, 1], [0, 1, 1, 0], [0, -1j, 1j, 0], [1, 0, 0, -1]]).T / 1  # columns: Paulis, row-major vec
left = lambda s: np.linalg.inv(to_real) @ np.kron(s, I2) @ to_real
right = lambda s: np.linalg.inv(to_real) @ np.kron(I2, s.T) @ to_real
X1, X2 = coupling(C1, D1, 0), coupling(C2, D2, 1)
form = lambda s, L: -0.5j * (np.kron(left(s), L) - np.kron(right(s), L.conj()))
check('2. r x C + beta x D equals the left-right form', np.allclose(X1, form(SX, L1)) and np.allclose(X2, form(SY, L2)))
br = lambda a, b: a @ b - b @ a
aj = lambda a, b: a @ b + b @ a
rhs = form(SZ, aj(L1, L2) / 2) + 0.25 * (np.kron(left(SX) @ right(SY), br(L1, L2.conj())) + np.kron(right(SX) @ left(SY), br(L1.conj(), L2)))
check('2. Different axes give the Jordan product plus a forbidden term', np.allclose(br(X1, X2), rhs))
Xz1, Xz2 = coupling(C1, D1), coupling(C2, D2)
rhs = -0.25 * (np.kron(np.eye(4), br(L1, L2) + br(L1, L2).conj()) - np.kron(left(SZ) @ right(SZ), br(L1, L2.conj()) + br(L1.conj(), L2)))
check('2. The same axis gives a local generator plus a forbidden term', np.allclose(br(Xz1, Xz2), rhs))


# ---------- 3. Reproduce the published equal-ball result (1111.4060, 1804.05736) in the two-ball case ----------
def rotgen(d, i, j):
    R = np.zeros((d, d)); R[j, i], R[i, j] = 1, -1
    return R


def second_order_min(X, d):
    """Most negative second derivative over product states and effects that start at probability zero."""
    X2, worst = X @ X, 0
    for _ in range(400):
        a, b, c = (sphere(rng, 1, d)[0] for _ in range(3))
        s = np.kron(np.r_[1, a], np.r_[1, b])
        for e, f in ((-a, c), (-a, b), (-a, -b), (c, -b)):
            worst = min(worst, np.kron(np.r_[1, e], np.r_[1, f]) @ X2 @ s)
    return worst


for d in (2, 4, 5):
    R, B = spin(rotgen(d, 0, 1)), boost(np.eye(d)[0])
    kinds = {'turn-boost': np.kron(R, B), 'boost-turn': np.kron(B, R), 'turn-turn': np.kron(R, R)}
    if d == 4:                                       # so(4) splits into two halves, so test those too
        P = spin(rotgen(4, 0, 1) + rotgen(4, 2, 3)); Q = spin(rotgen(4, 0, 1) - rotgen(4, 2, 3))
        kinds.update({'P-P': np.kron(P, P), 'P-Q': np.kron(P, Q), 'Q-Q': np.kron(Q, Q), 'P-boost': np.kron(P, B), 'Q-boost': np.kron(Q, B),
                      'boost-P': np.kron(B, P), 'boost-Q': np.kron(B, Q)})
    w = [second_order_min(X, d) for X in kinds.values()]
    check(f'3. Equal balls, d={d}, every local turn allowed: each kind of coupling breaks positivity', max(w) < -0.05, f'least bad {max(w):.2f}')
Xq = coupling(boost([1, 0, 0]), spin(Jstd(3)))
check('3. d=3: the quantum coupling passes the same test', second_order_min(Xq, 3) > -1e-12)

# ---------- 4. Balls coupled to a qubit: finite-time checks that use no algebra ----------
for d in (3, 5, 7):
    X = coupling(boost(np.eye(d)[0]), spin(Jstd(d)))
    H = [X] + [np.kron(rot(i), np.eye(d + 1)) for i in range(3)]
    v = min_prob(H, d, rng, words=25)
    check(f'4. d={d}: one-axis coupling plus all qubit turns keeps probabilities positive', v > -1e-9, f'smallest {v:.1e}')
d = 5
X = coupling(boost(np.eye(d)[0]), spin(Jstd(d)))
v = min_prob([X, np.kron(np.eye(4), spin(rotgen(5, 0, 1)))], d, rng, words=60, tries=8)
check('4. d=5: letting the ball turn its axis gives negative probabilities', v < -0.01, f'smallest {v:.3f}')
cross = np.zeros((7, 7, 7))
for a, b, c in ((0, 1, 2), (0, 3, 4), (0, 6, 5), (1, 3, 5), (1, 4, 6), (2, 3, 6), (2, 5, 4)):
    for p_, s_ in (((a, b, c), 1), ((b, c, a), 1), ((c, a, b), 1), ((b, a, c), -1), ((a, c, b), -1), ((c, b, a), -1)):
        cross[p_] = s_
oct_L = [boost(np.eye(7)[n]) + 1j * spin(cross[n].T) for n in range(7)]
assert all(np.allclose(L @ L, np.eye(8)) for L in oct_L)
G7 = [coupling(L.real, L.imag) for L in oct_L[:2]]
v = min_prob(G7, 7, rng, words=60, tries=8)
z = np.abs(br(oct_L[0], oct_L[1].conj())).max()
check('4. d=7: the octonion cross product looks promising but fails', v < -0.01 and z > 0.5, f'smallest {v:.3f}, forbidden term {z:.0f}')
d = 2
Xbad = coupling(boost([1, 0]), spin(rotgen(2, 0, 1)))
g = expm(np.pi / 2 * Xbad)
s = np.kron([1, 1, 0, 0], [1, 1, 0])
v = min(np.kron(vec(e[None])[0], vec(f[None])[0]) @ g @ s / 4 for e in sphere(rng, 4000, 3) for f in (np.array([0, 1.]), np.array([0, -1.])))
check('4. d=2: the near miss reaches (1 - sqrt 2)/4', abs(v - (1 - 2**.5) / 4) < 2e-3, f'{v:.4f}')

# ---------- 5. The general theorem: find the hidden qubit from the generators alone ----------
P4 = lambda i, j: np.kron(PAULI[i], PAULI[j])
herm_basis = [P4(i, j) for i in range(4) for j in range(4)]


def qubit_op(q, bar=False):
    """Left (or conjugate) multiplication by q on Herm(2) in Pauli coordinates."""
    return left(q) if not bar else right(q.conj().T)


def disguised(kind):
    """A mediator that is a qubit joined to a square-shaped (non-quantum) system, in scrambled coordinates."""
    square = [np.array([1, x, y]) for x in (1, -1) for y in (1, -1)]
    pure = [np.r_[1, v] for v in np.vstack([np.eye(3), -np.eye(3), sphere(rng, 30, 3)])]
    LZ, LX = left(SZ), left(SX)
    if kind == 'product':
        S = [np.kron(a, b) for a in pure for b in square]
        u = np.kron([1, 0, 0, 0], [1, 0, 0])
        LA, LB = np.kron(LZ, np.eye(3)), np.kron(LX, np.eye(3))
        eff = [np.kron(a, b) / 4 for a in pure for b in (np.array([1, 1, 0]), np.array([1, 0, -1]))]
    else:
        S = [np.r_[a, 0, 0, 0] for a in pure] + [np.r_[np.zeros(4), b] for b in square]
        S += [0.5 * a + 0.5 * b for a, b in zip(S[:10], S[-4:] * 3)]
        u = np.r_[1, 0, 0, 0, 1, 0, 0]
        LA = block_diag(LZ, np.eye(3))              # acts as a fixed turn outside the qubit part
        LB = block_diag(LX, -np.eye(3))
        eff = [np.r_[a, 0, 0, 0] / 2 for a in pure] + [np.r_[np.zeros(4), 1, 1, 0] / 2]
    T = np.linalg.qr(rng.normal(size=(len(u),) * 2))[0] @ np.diag(rng.uniform(0.5, 2, len(u)))
    Ti = np.linalg.inv(T)
    return [T @ s for s in S], u @ Ti, T @ LA @ Ti, T @ LB @ Ti, [e @ Ti for e in eff]


lA = lambda K: K                                       # AB operators as 4x4 matrices acting on the left


def gen_act(K, L, z):
    """-(i/2)(K z L - z K Lbar) for z given as an array (4, 4, dimV)."""
    a = np.einsum('ab,bcv,wv->acw', K, z, L)
    b = np.einsum('abv,bc,wv->acw', z, K, L.conj())
    return -0.5j * (a - b)


def flow(K, L, z, t, steps=40):
    h = t / steps
    for _ in range(steps):
        term, out = z, z
        for j in range(1, 9):
            term = gen_act(K, L, term) * h / j
            out = out + term
        z = out
    return z


def hidden_qubit(s, t):
    """Steps of PROOF.md section 5. Input couplings with s^2 = 1; output P, Z, S."""
    a = (t - s @ t @ s) / 2
    w, V = np.linalg.eig(a)
    assert np.abs(w.imag).max() < 1e-7
    tau = V @ np.diag(np.where(abs(w) < 1e-7, 0, np.sign(w.real))) @ np.linalg.inv(V)
    P = tau @ tau
    return P, s @ P, tau


for kind in ('product', 'sum'):
    S, u, s, t, eff = disguised(kind)
    P, Z, Sx = hidden_qubit(s, t)
    Y = -1j * Z @ Sx
    phi = lambda m: 0.5 * sum((u @ q @ m) * p for q, p in ((P, I2), (Sx, SX), (Y, SY), (Z, SZ)))
    F = [phi(m) for m in S]
    pos = min(np.linalg.eigvalsh((f + f.conj().T) / 2)[0] for f in F)
    herm = max(np.abs(f - f.conj().T).max() for f in F)
    pure = max(np.linalg.eigvalsh(f)[-1] for f in F)
    alg = max(np.abs(x).max() for x in (Z @ Z - P, Sx @ Sx - P, aj(Z, Sx), br(Z, Sx.conj()), br(Z, Z.conj()), br(Sx, Sx.conj())))
    check(f'5. Hidden qubit found inside a disguised mediator ({kind})', pos > -1e-9 and herm < 1e-8 and abs(pure - 1) < 1e-8 and alg < 1e-7,
          f'lowest eigenvalue {pos:.0e}')
    # drive everything with A-M and M-B couplings and compare with an ordinary quantum mediator
    K = lambda i, j: P4(i, j)
    seq = [(K(1, 0), s, .9), (K(0, 1), t, 1.3), (K(2, 0), s, .5), (K(0, 3), t, .7), (K(3, 0), s, 1.1), (K(0, 2), t, .4)]
    psi = np.kron([1, .3 + .2j], [.4, 1j]); psi = psi / np.linalg.norm(psi)
    sab = np.outer(psi, psi.conj())
    m = S[5]
    z = np.einsum('ab,v->abv', sab, m).astype(complex)
    rho = np.kron(sab, phi(m))
    for Kx, L, tt in seq:
        z = flow(Kx, L, z, tt)
        H = np.kron(Kx, SZ if L is s else SX)
        U = expm(-0.5j * tt * H)
        rho = U @ rho @ U.conj().T
    inside = np.einsum('abv,v->ab', z, u @ P)
    qm = np.einsum('aibi->ab', rho.reshape(4, 2, 4, 2))
    check(f'5. A and B see exactly the statistics of a quantum mediator ({kind})', np.abs(inside - qm).max() < 1e-7,
          f'difference {np.abs(inside - qm).max():.0e}')
    # a reversible gate that entangles A and B without reading the mediator: sigma_x sigma_x Y, a commutator of the two couplings
    my = next(m for m in S if np.allclose(phi(m), (I2 + SY) / 2))
    r = np.einsum('abv,v->ab', flow(P4(1, 1), Y, np.einsum('ab,v->abv', np.diag([1, 0, 0, 0]), my).astype(complex), np.pi / 2), u)
    low = np.linalg.eigvalsh(r.reshape(2, 2, 2, 2).transpose(0, 3, 2, 1).reshape(4, 4))[0]
    check(f'5. The commutator of the two couplings entangles A and B, mediator unread ({kind})', abs(low + 0.5) < 1e-7, f'partial transpose {low:.3f}')
    pt = inside.reshape(2, 2, 2, 2).transpose(0, 3, 2, 1).reshape(4, 4)
    print('     lowest partial-transpose eigenvalue of A and B:', round(np.linalg.eigvalsh(pt)[0], 4))

# ---------- 6. Aligned couplings: a non-quantum ball that entangles with a qubit but can't carry a signal ----------
d = 5
L5 = boost(np.eye(5)[0]) + 1j * spin(Jstd(5))
u5 = np.r_[1, np.zeros(5)]
worst = same = signal = 0
for _ in range(20):
    m = np.r_[1, sphere(rng, 1, 5)[0]]
    outs = []
    ops = [(rng.integers(1, 4), 0, rng.uniform(-3, 3)) if rng.random() < .5 else (0, rng.integers(1, 4), rng.uniform(-3, 3)) for _ in range(5)]
    b = sphere(rng, 1, 3)[0]
    sb = 0.5 * (I2 + sum(x * p for x, p in zip(b, PAULI[1:])))
    for a in (np.array([1., 0, 0]), np.array([0, 0, -1.])):
        sa = 0.5 * (I2 + sum(x * p for x, p in zip(a, PAULI[1:])))
        sab = np.kron(sa, sb)
        z = np.einsum('ab,v->abv', sab, m).astype(complex)
        UU = [np.eye(4, dtype=complex), np.eye(4, dtype=complex)]
        for i, j, tt in ops:
            z = flow(P4(i, j), L5, z, tt, 20)
            UU = [expm(-0.5j * tt * sg * P4(i, j)) @ V for sg, V in zip((1, -1), UU)]
        r = np.einsum('abv,v->ab', z, u5)
        mix = sum((1 + sg * m[1]) / 2 * V @ sab @ V.conj().T for sg, V in zip((1, -1), UU))
        same = max(same, np.abs(r - mix).max())
        worst = min(worst, np.linalg.eigvalsh(r.reshape(2, 2, 2, 2).transpose(0, 3, 2, 1).reshape(4, 4))[0])
        outs.append(np.einsum('aiaj->ij', r.reshape(2, 2, 2, 2)))
    signal = max(signal, np.abs(outs[0] - outs[1]).max())
check('6. d=5: A and B only undergo a fixed random choice of local turns', same < 1e-9, f'difference {same:.0e}')
check('6. d=5: A and B never entangle, and A cannot signal to B', worst > -1e-10 and signal < 1e-9, f'signal {signal:.0e}')
plus = np.kron([1, 1], [1, 1]) / 2
z = np.einsum('ab,v->abv', np.outer(plus, plus), np.r_[1, 0, 1, 0, 0, 0]).astype(complex)
z = flow(P4(3, 0), L5, flow(P4(0, 3), L5, z, np.pi / 2), np.pi / 2)
best = 0
for ang in np.linspace(0, 2 * np.pi, 73):
    f = np.r_[1, 0, np.cos(ang), np.sin(ang), 0, 0] / 2
    r = np.einsum('abv,v->ab', z, f)
    r /= np.trace(r)
    best = min(best, np.linalg.eigvalsh(r.reshape(2, 2, 2, 2).transpose(0, 3, 2, 1).reshape(4, 4))[0])
check('6. d=5: reading the ball and keeping one outcome does entangle A and B', best < -0.49, f'partial transpose {best:.3f}')

print('\nALL PASS' if ok else '\nSOMETHING FAILED')
raise SystemExit(0 if ok else 1)
