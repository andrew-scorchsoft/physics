"""Direct quadrature of the centred Euler mass and its ADHM moment at FI = 1.
Only the direct-space geometry enters the sampled integrands. NumPy and SciPy.
"""
import argparse
from itertools import permutations
import os

for var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[var] = "1"

import numpy as np
from scipy.stats import qmc


def adj(a):
    return a.conj().swapaxes(-1, -2)


def sq(a):
    return np.sum(abs(a)**2, axis=-1)


def comm(a, b):
    return a @ b - b @ a


def orbit(a, b, x):
    """Columns are the actions of the matrix units, followed by zero J."""
    n, k, _ = a.shape
    e = np.eye(k*k).reshape(k*k, k, k)
    return np.concatenate([comm(e, z[:, None]).reshape(n, k*k, -1) for z in (a, b)] +
                          [(e @ x[:, None])[..., 0], np.zeros((n, k*k, k))],
                          axis=-1).swapaxes(1, 2)


def level(q):
    """Real moment by Hermitian Newton steps on a stable commuting orbit."""
    n, k, _ = q.shape
    a, b = (z[..., None] * np.eye(k) for z in q.transpose(2, 0, 1))
    x = np.ones((n, k, 1), complex)
    for _ in range(30):
        err = comm(a, adj(a)) + comm(b, adj(b)) + x @ adj(x) - np.eye(k)
        if abs(err).max() < 1.e-10:
            return a, b, x
        l = orbit(a, b, x)
        gram = adj(l) @ l
        # On Hermitian h the derivative is Lh+(Lh)†.
        idx = np.arange(k*k).reshape(k, k).T.ravel()
        jac = gram + gram.conj()[:, idx][:, :, idx]
        h = np.linalg.solve(jac, -err.reshape(n, -1, 1)).reshape(n, k, k)
        d, u = np.linalg.eigh((h + adj(h))/2)
        d /= np.maximum(1., abs(d).max(axis=1, keepdims=True))
        g, inv = ((u * np.exp(v[:, None])) @ adj(u) for v in (d, -d))
        a, b, x = g @ a @ inv, g @ b @ inv, g @ x
    raise ArithmeticError("Newton iteration did not reach the level")


def curvature(a, b, x):
    """Unitary tangent basis from orbit and symplectic orthogonal complement."""
    n, k, _ = a.shape
    m, kk = 2*(k-1), k*k
    l = orbit(a, b, x)
    gram = adj(l) @ l
    # d mu_C = transpose of the complex orbit paired with the symplectic form
    perm = np.arange(kk).reshape(k, k).T.ravel()
    da = -l[:, kk + perm, :]
    db = l[:, perm, :]
    df = np.concatenate([da, db, l[:, 2*kk+k:, :] * -1, l[:, 2*kk:2*kk+k, :]], axis=1)
    tr = np.zeros((n, l.shape[1], 2))
    tr[:, :kk, 0] = tr[:, kk:2*kk, 1] = np.eye(k).ravel()
    q, _ = np.linalg.qr(np.concatenate([l, df.conj(), tr], axis=2), mode="complete")
    h = q[:, :, -m:].swapaxes(1, 2)
    u, v = [h[:, :, i*kk:(i+1)*kk].reshape(n, m, k, k) for i in range(2)]
    w, j = h[:, :, 2*kk:2*kk+k, None], h[:, :, None, 2*kk+k:]
    # B_pq = l_{h_p}† h_q, C_pq = d² mu_C(h_p,h_q)
    B = comm(u[:, None], adj(u[:, :, None])) + comm(v[:, None], adj(v[:, :, None]))
    B += w[:, None] @ adj(w[:, :, None]) - adj(j[:, :, None]) @ j[:, None]
    C = comm(u[:, :, None], v[:, None]) + w[:, :, None] @ j[:, None]
    C = C + C.swapaxes(1, 2)

    def pair(y):
        t = y.reshape(n, m*m, kk).swapaxes(1, 2)
        return (adj(t) @ np.linalg.solve(gram, t)).reshape(n, m, m, m, m)

    # F_{pq} acting on the ambient bundle plus the two projection terms.
    z = pair(B).transpose(0, 1, 2, 4, 3)
    return z + z.swapaxes(1, 3) - pair(C).transpose(0, 4, 2, 3, 1)


def euler(R):
    """Top Chern determinant in the bundle, alternating both form slots."""
    m = R.shape[1]
    p = np.array(list(permutations(range(m))))
    signs = np.linalg.det(np.eye(m)[p])
    i = np.arange(m)
    blocks = R.transpose(0, 1, 3, 4, 2)[:, i, p[:, None], p[None, :], :]
    out = (np.linalg.det(blocks) @ signs) @ signs / np.pi**m
    assert np.max(abs(out.imag)) < 1.e-9
    return out.real


def density(q):
    a, b, x = level(q - q.mean(axis=1, keepdims=True))
    D = (sq(a) + sq(b)).sum(axis=1)
    return D, euler(curvature(a, b, x))


def radial(u, scale):
    return scale * np.expm1(-2*np.log1p(-u)/3)**.25


def pdf(r2, scale):
    return 3 / (np.pi**2 * scale**4) * (1 + (r2 / scale**2)**2)**-2.5


def eguchi_hanson():
    r = np.geomspace(.02, 12., 61)
    q = np.zeros((len(r), 2, 2), complex)
    q[:, 1, 0] = r
    D, dens = density(q)
    # D² = 1 + r⁴/4. The unordered quotient gives radial volume π² r³/4.
    np.testing.assert_allclose(D**2, 1 + r**4/4, rtol=1.e-9)
    np.testing.assert_allclose(dens * np.pi**2 * D**6, 12., rtol=1.e-6)
    print("k=2: quotient ADHM weight and Euler density agree pointwise with Eguchi–Hanson.")


def three(u):
    a, b = 1.45, 1.65
    r, s = radial(u[:, 0], a), radial(u[:, 1], b)
    q = np.zeros((len(u), 3, 2), complex)
    q[:, 1, 0] = r
    q[:, 2, 0] = r/2 + s * np.sqrt(u[:, 2]) * np.exp(2j*np.pi*u[:, 3])
    q[:, 2, 1] = s * np.sqrt(1 - u[:, 2])
    # Mixture of three equivalent Jacobi charts. Rotation and S3 symmetry
    # allow sampling just one of the three with this symmetric denominator.
    prob = sum(pdf(sq(q[:, i] - q[:, j]), a) *
               pdf(sq(q[:, k] - (q[:, i] + q[:, j])/2), b)
               for i, j, k in [(0,1,2), (1,2,0), (2,0,1)]) / 3
    D, dens = density(q)
    # Flat holomorphic symplectic volume, Jacobi Jacobian 1/9 and order 3!
    mass = dens / (54 * prob)
    return np.column_stack([mass, mass * D])


def tilted_frames():
    """Sampler axes. Rotate a free real S_{c mu}, without imposing a trace axis."""
    eta = np.zeros((3, 4, 4))
    for i, sign in enumerate([-1, 1, -1]):
        eta[i, (i+1) % 3, (i+2) % 3] = sign
        eta[i, i, 3] = -sign
    eta = eta - eta.transpose(0, 2, 1)
    rng = np.random.default_rng(375)
    # All coordinate axes, then nontrivial frame tilts.
    frames = [np.array([1., 0., 0., 0.]), np.ones(4), np.array([1., -1., -1., -1.])]
    frames += list(rng.normal(size=(24, 4)))
    for _ in range(6):
        S = rng.normal(size=(3, 4))
        P = 2 * np.array([[S[(i+1) % 3] @ m @ S[(i+2) % 3]
                           for m in eta] for i in range(3)])
        B = S @ S.T
        vals = []
        for v in frames:
            h, i, j, k = v / np.linalg.norm(v)
            O = h*np.eye(4) + i*eta[0] + j*eta[1] + k*eta[2]
            R = np.einsum("iab,jab->ij", O.T @ eta @ O, eta)/4
            n = R[2]
            M = R @ S @ O.T
            z = (M[0] - 1j*M[1])/2
            val = abs(z[3] + 1j*z[2])**2 + abs(z[1] - 1j*z[0])**2
            np.testing.assert_allclose(4*val, np.trace(B) - n @ (B+P) @ n, atol=1.e-12)
            vals.append(val)
        np.testing.assert_allclose(np.mean(vals[:3])/2, np.trace(B)/12 - np.trace(P)/24)
    print("Tilted sampler axes and isotropic two-photon coefficient passed.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--power", type=int, default=9, help="Sobol points per scramble are 2^power")
    args = parser.parse_args()
    tilted_frames()
    eguchi_hanson()
    means = []
    for seed in range(8):
        u = qmc.Sobol(4, scramble=True, seed=37500+seed).random_base2(args.power)
        y = np.vstack([three(u[i:i+64]) for i in range(0, len(u), 64)])
        means.append(y.mean(axis=0))
    mean = np.mean(means, axis=0)
    err = np.std(means, axis=0, ddof=1) / np.sqrt(len(means))
    print("k=3: Euler mass and D moment at FI 1,", 8*len(u), "points")
    print("estimates", mean, "scramble standard errors", err)
    assert np.all(abs(mean - [4/3, 6]) < np.maximum(8*err, [.003, .015]))


if __name__ == "__main__":
    main()
