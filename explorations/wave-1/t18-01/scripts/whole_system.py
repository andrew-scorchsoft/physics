"""Theorems 2A and 2B: one classical system that runs by itself and copies every observable of a
finite-level quantum system in a stationary state, at every time, up to third order.

Phase space (q,p) and (W,pi), each pair with N = d^2-1 components. Free Hamiltonian
h(H0), H0 = p.Gam q + pi.Gam W, with h(s) = s near 0 and h bounded. So the energy is
bounded, and near H0 = 0 (where the state sits) the motion is just a rotation.
Pushes are applied with Hamilton's equations, and the results are compared with exact
quantum commutators. No Poisson bracket is used on the classical side."""
import itertools as it
import numpy as np
from scipy.linalg import expm
from mimic import cubes


def basis(d):
    """Traceless Hermitian matrices, orthonormal for tr(AB)."""
    B = []
    for a in range(d):
        for b in range(a):
            M = np.zeros((d, d), complex); M[a, b] = M[b, a] = 2**-.5; B.append(M)
            M = np.zeros((d, d), complex); M[a, b] = -1j * 2**-.5; M[b, a] = 1j * 2**-.5; B.append(M)
    for k in range(1, d):
        B.append(np.diag([1.] * k + [-k] + [0] * (d - k - 1)).astype(complex) / np.sqrt(k * (k + 1)))
    return np.array(B)


com = lambda a, b: -1j * (a @ b - b @ a)
sym = lambda a, b: (a @ b + b @ a) / 2


def tensors(rho, B):
    W2 = np.einsum('ab,ibc,jca->ij', rho, B, B)
    W3 = np.einsum('ab,ibc,jcd,kda->ijk', rho, B, B, B, optimize=True)
    t = W3.transpose
    mu = np.einsum('ab,iba->i', rho, B).real
    ijk, jik, kij, kji = W3, t((1, 0, 2)), t((1, 2, 0)), t((2, 1, 0))   # <B_i B_j B_k>, <B_j B_i B_k>, ...
    K = (-.5j * (ijk - jik + kij - kji)).real
    L = (-(ijk - jik - kij + kji)).real
    S3 = sum(t(s) for s in it.permutations(range(3))).real / 6
    C = W2.real - np.outer(mu, mu)
    T = S3 - sum(np.einsum(s, mu, C) for s in ('i,jk->ijk', 'j,ik->ijk', 'k,ij->ijk')) - np.einsum('i,j,k->ijk', mu, mu, mu)
    return mu, C, T, 2 * W2.imag, K, L


def atoms(C, T):
    """Finitely many points and weights with mean 0, covariance C, third moment T (Lemma 1, as a mixture)."""
    n = len(C)
    cs = [(np.array(u, float), c) for u, c in cubes(T, n) if abs(c) > 1e-14]
    M = sum((np.outer(u, u) for u, _ in cs), np.zeros((n, n)))
    dl = 1.
    while np.linalg.eigvalsh(C - dl * M)[0] <= 1e-3 * np.linalg.eigvalsh(C)[0]:
        dl /= 2
    lam, V = np.linalg.eigh(C - dl * M)
    m, X, w = len(cs) + n, [], []
    for u, c in cs:
        g = c / dl; s = abs(g) + 1
        while True:
            a, b = (s + g) / 2, (s - g) / 2; q = dl * m / s
            if q / a + q / b <= 1: break
            s *= 1.5
        X += [a * u, -b * u, 0 * u]; w += [q / a / m, q / b / m, (1 - q / a - q / b) / m]
    for l, v in zip(lam, V.T):
        X += [v * np.sqrt(l * m), -v * np.sqrt(l * m)]; w += [.5 / m] * 2
    return np.array(X), np.array(w)


class Imitator:
    def __init__(self, H, rho, eps=0., cut=1.):
        self.d = d = len(H); self.H, self.B = H, basis(d)
        self.mu, C, T, self.Om, K, L = tensors(rho, self.B)
        self.C = C + eps**2 * np.eye(len(C))
        self.G = np.einsum('ijk,kl->ijl', K - np.einsum('ij,k->ijk', self.Om, self.mu), np.linalg.inv(self.C))
        self.S = (L + L.transpose(0, 2, 1)) / 3
        # d/dt B_j = i[H,B_j] = Gam_jk B_k
        self.Gam = np.einsum('jab,kba->jk', 1j * (H @ self.B - self.B @ H), self.B).real
        self.W, self.w = atoms(self.C, T); self.cut = cut; self.top = 0.

    def comp(self, A):
        return np.einsum('ab,jba->j', A, self.B).real, np.trace(A).real / self.d

    def start(self):
        z = np.zeros((4,) + self.W.shape); z[2] = self.W
        return z                                      # q, p, W, pi

    def free(self, z, t):
        """Exact flow of h(H0): a rotation by the angle t h'(H0)."""
        q, p, W, pi = z
        H0 = np.sum(p * (q @ self.Gam.T) + pi * (W @ self.Gam.T), axis=1)
        self.top = max(self.top, abs(H0).max())
        u = np.clip(abs(H0) / self.cut - 1, 1e-9, 1 - 1e-9)
        f = lambda x: np.exp(-1 / x)
        speed = np.where(abs(H0) <= self.cut, 1., f(1 - u) / (f(u) + f(1 - u))) if np.isfinite(self.cut) else np.ones(len(H0))
        lam, V = np.linalg.eig(self.Gam)
        phase = np.exp(np.outer(speed * t, lam))
        return np.einsum('jk,ak,kl,sal->saj', V, phase, np.linalg.inv(V), z, optimize=True).real

    def read(self, z, A):
        c, c0 = self.comp(A); q, p, W, _ = z
        X = self.mu + W + p + q @ self.Om.T / 2 + np.einsum('ijl,aj,al->ai', self.G, q, W, optimize=True) / 2 \
            + np.einsum('ijk,aj,ak->ai', self.S, q, q, optimize=True) / 2
        return X @ c + c0

    def push(self, z, A, f):
        """Hamilton's equations for -f A during unit time; the right side is linear in time, so 2 steps of RK4 are exact."""
        c, _ = self.comp(A)
        g, om, s = np.einsum('i,ijl->jl', c, self.G), c @ self.Om, np.einsum('i,ijk->jk', c, self.S)
        def F(z):
            q, p, W, pi = z
            return np.array([-f * np.broadcast_to(c, q.shape), f * (om / 2 + W @ g.T / 2 + q @ s),
                             0 * W, f * (c + q @ g / 2)])
        for _ in range(2):
            k1 = F(z); k2 = F(z + k1 / 4); k3 = F(z + k2 / 4); k4 = F(z + k3 / 2)
            z = z + (k1 + 2 * k2 + 2 * k3 + k4) / 12
        return z


def compare(H, rho, seed, eps=0., cut=1., f=1e-3):
    """Largest mismatch over random observables and times, for all averages and responses to third order."""
    rng = np.random.default_rng(seed); d = len(H); m = Imitator(H, rho, eps, cut)
    e = lambda x: np.trace(rho @ x).real
    av = lambda x: float(np.sum(m.w * x))
    worst = shift = 0.
    for _ in range(4):
        t = np.sort(rng.uniform(0, 30, 3)); A = []
        for _ in range(3):
            a = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d)); A.append((a + a.conj().T) / 2)
        At = [expm(1j * H * s) @ a @ expm(-1j * H * s) for a, s in zip(A, t)]
        def run(f1, f2):
            z = m.free(m.start(), t[0]); r1 = m.read(z, A[0]); z = m.push(z, A[0], f1)
            z = m.free(z, t[1] - t[0]); r2 = m.read(z, A[1]); z = m.push(z, A[1], f2)
            return r1, r2, m.read(m.free(z, t[2] - t[1]), A[2])
        r = {k: run(*k) for k in it.product((-f, 0, f), repeat=2)}
        o = r[0, 0]
        D1 = lambda g: (g(*r[f, 0]) - g(*r[-f, 0])) / (2 * f)
        D2 = lambda g: (g(*r[0, f]) - g(*r[0, -f])) / (2 * f)
        D12 = lambda g: (g(*r[f, f]) - g(*r[f, -f]) - g(*r[-f, f]) + g(*r[-f, -f])) / (4 * f * f)
        a, b, c = At
        third = sum(At[i] @ At[j] @ At[k] for i, j, k in it.permutations(range(3))) / 6
        # push -f A: d<X>/df = <i[X,A]> = -<com(X,A)>
        pairs = [(av(o[2]), e(c)), (D1(lambda x, y, z: av(z)), -e(com(c, a))), (D2(lambda x, y, z: av(z)), -e(com(c, b))),
                 (D12(lambda x, y, z: av(z)), e(com(com(c, b), a))),
                 (D1(lambda x, y, z: av(x * z)), -e(sym(a, com(c, a)))), (D2(lambda x, y, z: av(y * z)), -e(sym(b, com(c, b)))),
                 (D2(lambda x, y, z: av(x * z)), -e(sym(a, com(c, b)))),
                 (D1(lambda x, y, z: av(y * z)), -e(sym(com(b, a), c) + sym(b, com(c, a))))]
        worst = max([worst] + [abs(x - y) for x, y in pairs])
        shift = max(shift, abs(av(o[0] * o[2]) - e(sym(a, c))), abs(av(o[0] * o[1] * o[2]) - e(third)))
    # the state's data don't change under free motion, so its law can be averaged over rotations
    R = expm(m.Gam * 3.7); rot = 0.
    for x in tensors(rho, m.B):
        y = x
        for ax in range(x.ndim):
            y = np.moveaxis(np.tensordot(R, y, (1, ax)), 0, ax)
        rot = max(rot, abs(x - y).max())
    return m, worst, shift, rot


def main():
    rng = np.random.default_rng(5)
    for d, beta, eps in ((2, 1., 0.), (3, .8, 0.), (4, .5, 0.), (2, np.inf, .1), (3, np.inf, .1)):
        E = np.sort(rng.uniform(0, 3, d)); E -= E[0]
        p = np.exp(-beta * E) if np.isfinite(beta) else (E == 0).astype(float); p /= p.sum()
        m, worst, shift, rot = compare(np.diag(E).astype(complex), np.diag(p).astype(complex), 1, eps)
        print(f'  {d} levels, {"Gibbs state" if eps == 0 else "ground state, eps = 0.1"}: {len(m.w)} starting points, responses off by {worst:.0e}, '
              f'plain averages off by {shift:.0e}, largest |H0| {m.top:.2f} (cut-off {m.cut:g})')
        assert m.w.min() >= 0 and worst < 1e-5 and rot < 1e-12 and m.top < m.cut
        assert shift < (1e-9 if eps == 0 else 40 * eps**2)
    # planted failure: without the double-bracket term the second-order response is wrong
    H, rho = np.diag([0, 1.]).astype(complex), np.diag([.7, .3]).astype(complex)
    A, B, D = np.array([[0, 1], [1, 0]], complex), np.array([[1, 0], [0, -1]], complex), np.array([[0, 1], [1, 0]], complex)
    def second(m, f=1e-3):
        go = lambda x, y: np.sum(m.w * m.read(m.push(m.push(m.start(), A, x), B, y), D))
        return (go(f, f) - go(f, -f) - go(-f, f) + go(-f, -f)) / (4 * f * f)
    m = Imitator(H, rho); want = np.trace(rho @ com(com(D, B), A)).real
    good = second(m); m.S = 0 * m.S
    assert abs(good - want) < 1e-6 < abs(second(m) - want)
    print(f'  planted failure caught: dropping one term gives {second(m) + 0.:.3f} where {want:.3f} is needed')
    # separated halves: a large push on one never reaches the other (free Hamiltonian H0, no cut-off)
    h1, h2 = np.diag([0, 1.]), np.diag([0, 1.7]); I = np.eye(2)
    H = (np.kron(h1, I) + np.kron(I, h2)).astype(complex)
    z = np.kron(np.diag([1, -1.]), np.diag([1, -1.]))
    lam = expm(-(H - H.trace() * np.eye(4) / 4) * .4 + .2 * z).real; rho = (lam / lam.trace()).astype(complex)
    m = Imitator(H, rho, cut=np.inf)
    a, b = np.kron([[.3, 1], [1, 0]], I).astype(complex), np.kron(I, [[0, 1], [1, .5]]).astype(complex)
    out = [m.read(m.free(m.push(m.free(m.start(), 1.), a, s), 2.), b) for s in (0., 5.)]
    own = [m.read(m.free(m.push(m.free(m.start(), 1.), a, s), 2.), a) for s in (0., 5.)]
    print(f'  push of size 5 on one half: that half moves by up to {abs(own[1] - own[0]).max():.0f}, the other by {abs(out[1] - out[0]).max():.0e}')
    assert abs(out[1] - out[0]).max() < 1e-9 * abs(own[1] - own[0]).max()


if __name__ == '__main__':
    main()
