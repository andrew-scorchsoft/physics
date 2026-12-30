"""P66. Independent synthetic test of FREEZE-SWEEP.md (e2fb596a).

OpenAI Codex. Run OPENBLAS_NUM_THREADS=1 python explorations/bond/witness.py.
"""
import numpy as np
from scipy.sparse import bmat, csr_matrix, diags, kronsum
from scipy.sparse.linalg import eigsh

STEP = 1e-4


def model(L):
    ring = diags([-1., -1., 2., -1., -1.], [1-L, -1, 0, 1, L-1],
                 shape=(L, L))
    kinetic = kronsum(kronsum(ring, ring), ring)
    b = np.zeros((L, L, L))
    b[[1, -1], 0, 0] = b[0, [1, -1], 0] = b[0, 0, [1, -1]] = 1/np.sqrt(6)
    coupling = csr_matrix(0.5 * b.reshape(-1, 1))
    return bmat([[kinetic, coupling], [coupling.T, csr_matrix((1, 1))]],
                format="csr")


def test(L):
    base = model(L)
    molecule = diags(np.r_[np.zeros(L**3), 1.])
    residuals = []
    start = np.random.default_rng(66).standard_normal(L**3 + 1)

    def solve(v):
        matrix = base + v*molecule
        values, vectors = eigsh(matrix, k=1, which="SA", v0=start, tol=0.)
        energy, psi = values[0], vectors[:, 0]
        residuals.append(np.linalg.norm(matrix @ psi - energy*psi))
        return -energy, psi

    def setting(v):
        s, psi = solve(v)
        p = (solve(v-STEP)[0] - solve(v+STEP)[0]) / (2*STEP)
        # The separately fitted insertion -s(v) I acts on the whole state.
        fitted_error = abs(psi @ (-s * psi) + s)
        print(f"  {v=:2d} {s=:.12f} {p=:.12f} {fitted_error=:.4g}")
        return s, p, psi, fitted_error

    print(f"P66  L={L}")
    s1, p1, psi1, err1 = setting(-1)
    s2, p2, psi2, err2 = setting(-2)
    delta = s2 - s1
    overlap = np.sqrt(p1*p2) / delta
    direct = abs(psi1 @ psi2)
    diff = abs(overlap - direct)
    residual = max(residuals)
    W = delta/2 - 3*np.sqrt(1-overlap**2) if 0 <= overlap <= 1 else np.nan
    print(f"  {overlap=:.12f} {direct=:.12f} {diff=:.5g}"
          f" {residual=:.5g} {W=:.12f}")
    return (0 < s1 < 3 and 0 < s2 < 3 and 0 <= overlap <= 1
            and diff <= 3e-7 and residual < 1e-9
            and W > 0.20 and max(err1, err2) <= 1e-8)


if __name__ == "__main__":
    misses = [L for L in (11, 17) if not test(L)]
    if misses:
        raise SystemExit(f"P66 failed at L={misses}")
    print("P66 PASS (synthetic)")
