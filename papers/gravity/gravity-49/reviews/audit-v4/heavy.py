import numpy as np, sys, time, math
from scipy.sparse import csr_matrix
from numpy import einsum as E

t0 = time.time()
s1 = np.array([[0, 1], [1, 0]])
s2 = np.array([[0, -1j], [1j, 0]])
s3 = np.diag([1, -1])
I = np.eye(2)
ep = 1j * s2
T = np.array([s1, s2, s3, I]) / np.sqrt(2)
sig = np.array([1j * s1, 1j * s2, 1j * s3, I])
adj = np.array([[[(np.trace(u @ (t @ v - v @ t))) for v in T] for u in T] for t in T])
# six antisymmetric unitary chiral blocks, constructed from Pauli tensor products
kr = np.kron
S = np.array(
    [
        kr(ep, I),
        kr(s3, ep),
        kr(s1, ep),
        kr(ep, s1) * 1j,
        kr(I, ep) * 1j,
        kr(ep, s3) * 1j,
    ]
)
assert all(
    np.allclose(u @ v.conj().T + v @ u.conj().T, 2 * np.eye(4) * (i == j))
    for i, u in enumerate(S)
    for j, v in enumerate(S)
)


# kinetic blocks
def split(x):
    A = x[:12].reshape(4, 3)
    H = x[12:36].reshape(6, 4)
    W = x[36:].reshape(2, 2, 2)
    return A, H, W[0] + 1j * W[1]


def linear(x):
    a, h, w = split(x)
    M = np.zeros((72, 72), complex)
    # upper cross-blocks only
    for i in range(6):
        d = E("t,tij->ij", h[i], adj)
        M[:24, :24] -= kr(kr(ep, S[i]), d[:3, :3])
        M[24:56, 24:56] += kr(kr(ep, S[i].conj()), d)
        M[56:64, 64:] -= 2 * kr(S[i], E("t,tij->ij", h[i], T))
    for i in range(4):
        M[:24, 24:56] -= kr(kr(sig[i], np.eye(4)), E("a,aij->ij", a[i], adj[:3])[:3])
    for j in range(4):
        for i in range(2):
            M[24 + i * 16 + j * 4 : 28 + i * 16 + j * 4, 56 + 2 * j : 58 + 2 * j] = E(
                "tkl,l->tk", T, w[i]
            )
            M[24 + i * 16 + j * 4 : 28 + i * 16 + j * 4, 64 + 2 * j : 66 + 2 * j] = E(
                "k,tkj->tj", (ep @ w.conj())[i], T
            )
    return M - M.T


def quad(x):
    a, h, w = split(x)
    H = h @ T.reshape(4, 4)
    H = H.reshape(-1, 2, 2)
    A = (a @ T[:3].reshape(3, 4)).reshape(-1, 2, 2)

    def comm(b, c):
        return b[:, None] @ c - c @ b[:, None]

    # first spinor row maps a to quaternion, moment map via matrix commutator
    z = E("mij,md->dij", A, sig[:, 0, :])
    W = E("di,cde,tij,ej->ct", w.conj(), T[:3] * np.sqrt(2), T, w).real
    B = E(
        "cde,tij,deji->ct", T[:3] * np.sqrt(2), T, comm(z.transpose(0, 2, 1).conj(), z)
    ).real
    # Tr(z_d^dag [t,z_e]) = Tr(t [z_e,z_d^dag])
    return np.hstack(
        [
            ((W - B) / 4).flatten(),
            (2**0.5 * comm(H, H)).flatten(),
            comm(H, A).flatten(),
            (H @ w.T).flatten(),
        ]
    ).view(float)


eye = np.eye(44)
lin = csr_matrix(np.stack([linear(x).reshape(-1) for x in eye]).T)
q = np.array([quad(x) for x in eye])
Q = np.array(
    [
        [(quad(x + y) - q[i] - q[j]) / 2 for j, y in enumerate(eye)]
        for i, x in enumerate(eye)
    ]
)
Q = Q[:, :, np.any(abs(Q) > 1e-13, axis=(0, 1))]
qf = csr_matrix(Q.reshape(1936, -1).T)


def pf(M):
    M = M.copy()
    v = 1
    for i in range(0, 72, 2):
        j = i + 1 + np.argmax(abs(M[i, i + 1 :]))
        if j != i + 1:
            v = -v
            M[[i + 1, j]] = M[[j, i + 1]]
            M[:, [i + 1, j]] = M[:, [j, i + 1]]
        d = M[i, i + 1]
        v *= d
        a, b = M[i : i + 2, i + 2 :]
        M[i + 2 :, i + 2 :] -= (np.outer(a, b) - np.outer(b, a)) / d
    return v


def get(x, final=False):
    n = len(x)
    mat = (lin @ x.T).T.reshape(n, 72, 72).copy()
    xx = (x[:, :, None] * x[:, None, :]).reshape(n, -1)
    vals = qf @ xx.T
    sb = (vals**2).sum(0)
    if final:
        return np.array([pf(M) for M in mat]), sb
    gb = 4 * ((qf.T @ vals).T.reshape(n, 44, 44) @ x[:, :, None])[:, :, 0]
    from scipy.linalg.lapack import zgetrf, zgetri

    ld = np.zeros(n)
    iv = np.empty_like(mat)
    for j in range(n):
        lu, piv, info = zgetrf(mat[j].T, overwrite_a=True)
        ld[j] = np.log(np.abs(lu.diagonal())).sum()
        iv[j] = zgetri(lu, piv, overwrite_lu=True)[0].T
    return sb - 0.5 * ld, gb + 0.5 * (lin.T @ iv.reshape(n, -1).T).T.real


def run(seed, n, steps, L):
    rng = np.random.default_rng(seed)
    v = np.array([0.52] * 12 + ([0.063] * 3 + [0.34]) * 6 + [0.85] * 8)
    df = 6.0
    groups = [np.arange(12), np.arange(15, 36, 4), np.arange(36, 44)]
    x = rng.normal(size=(n, 44)) * np.sqrt(v)
    for G in groups:
        x[:, G] *= np.sqrt(df / rng.chisquare(df, (n, 1)))
    u, g = get(x)
    lw = np.zeros(n)
    acc = 0

    def gauss(x):
        a = x * x / v
        out = a.sum(1)
        for G in groups:
            r = a[:, G].sum(1)
            out += (df + len(G)) * np.log1p(r / df) - r
        return out * 0.5

    def grad(x):
        a = x / v
        for G in groups:
            a[:, G] *= ((df + len(G)) / (df + (x[:, G] * a[:, G]).sum(1)))[:, None]
        return a

    for j in range(1, steps + 1):
        schedule = lambda y: np.sin(np.pi * y / 2) ** 2
        z = schedule(j / steps)
        lw -= (z - schedule((j - 1) / steps)) * (u - gauss(x))
        h = (0.32 - 0.18 * z) * np.sqrt(v) * rng.uniform(0.8, 1.2, (n, 1))
        y = x
        p = rng.normal(size=x.shape)
        uy, gy = u, g
        H = 0.5 * (p * p).sum(1) + z * u + (1 - z) * gauss(x)
        for _ in range(L):
            p -= 0.5 * h * (z * gy + (1 - z) * grad(y))
            y = y + h * p
            uy, gy = get(y)
            p -= 0.5 * h * (z * gy + (1 - z) * grad(y))
        ok = np.log(rng.random(n)) < H - 0.5 * (p * p).sum(1) - z * uy - (
            1 - z
        ) * gauss(y)
        x[ok] = y[ok]
        u[ok] = uy[ok]
        g[ok] = gy[ok]
        acc += ok.mean()
    phase, sb = get(x, True)
    phase /= abs(phase)
    norm = 0.5 * np.log(2 * np.pi * v).sum() + np.log(16) - np.log(2**23 * np.pi**23)
    for G in groups:
        norm += (
            math.lgamma(df / 2)
            - math.lgamma((df + len(G)) / 2)
            + len(G) / 2 * np.log(df / 2)
        )
    weights = np.exp(lw + norm) * phase
    w2 = np.array([np.sum(quad(y)[:24].reshape(3, 8)[:, 6] ** 2) * 32 for y in x])
    h4 = w2**2 / 3840
    print(
        seed,
        n,
        steps,
        L,
        "acc",
        round(acc / steps, 3),
        "X",
        weights.mean(),
        "err",
        weights.real.std() / np.sqrt(n),
        "ESS",
        abs(weights).sum() ** 2 / (abs(weights) ** 2).sum(),
        "S",
        np.average(sb, weights=weights.real),
        "Xphoton",
        np.mean(weights * h4),
        "time",
        time.time() - t0,
        flush=True,
    )
    np.savez("mc" + str(seed), weights=weights, h4=h4, sb=sb)


if __name__ == "__main__":
    x = np.random.default_rng(2).normal(size=(2, 44))
    u, g = get(x)
    assert np.allclose(
        g[:, 5], (get(x + eye[5] * 1e-6)[0] - get(x - eye[5] * 1e-6)[0]) / 2e-6
    )
    assert np.allclose(u, get(x, True)[1] - np.log(abs(get(x, True)[0])))
    print("validated", flush=True)
    run(*map(int, sys.argv[1:]))
