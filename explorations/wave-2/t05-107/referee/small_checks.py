"""Referee's small checks. (a) sign character: why claim 4 needs the identity component (or an algebraic action).
(b) the g^2 bookkeeping of step 5, done numerically from scratch for lines, sheets and walls."""
import numpy as np
rng = np.random.default_rng(1)
# (a) A = diag(-1,-1,1) on (t,x,y) has det 1 and preserves diag(-1,1,1), but reverses time: it isn't in SO_0(2,1).
A = np.diag([-1., -1, 1]); eta3 = np.diag([-1., 1, 1])
assert np.allclose(A.T @ eta3 @ A, eta3) and np.isclose(np.linalg.det(A), 1) and A[0, 0] < 0
# h -> sign(h_00) is a homomorphism SO(2,1) -> {1,-1}: a 1-d representation with no fixed vector, and the fair coin
# on {+1,-1} is an invariant probability measure that isn't the point mass at 0.
def so21():
    e, a, c = rng.uniform(0, 2), *rng.uniform(0, 2*np.pi, 2)
    R = lambda u: np.array([[1, 0, 0], [0, np.cos(u), -np.sin(u)], [0, np.sin(u), np.cos(u)]])
    B = np.array([[np.cosh(e), np.sinh(e), 0], [np.sinh(e), np.cosh(e), 0], [0, 0, 1]])
    return R(a) @ B @ R(c) @ (A if rng.random() < .5 else np.eye(3))
for _ in range(2000):
    g, h = so21(), so21()
    assert np.sign((g @ h)[0, 0]) == np.sign(g[0, 0])*np.sign(h[0, 0])
print("(a) sign character of the full SO(2,1): confirmed; claim 4 fails for it as worded")
# (b) stretch of the momentum plane D = annihilator of V, times the stretch of R^4/V (seen on the complement N), is 1
ETA = np.diag([-1., 1, 1, 1]); worst = 0
def lorentz():
    M = np.eye(4)
    for i in (1, 2, 3):
        e = rng.normal(); B = np.eye(4); B[0, 0] = B[i, i] = np.cosh(e); B[0, i] = B[i, 0] = np.sinh(e); M = M @ B
    q = np.linalg.qr(rng.normal(size=(3, 3)))[0]; R = np.eye(4); R[1:, 1:] = q*np.sign(np.linalg.det(q))
    return M @ R
null = lambda M: np.linalg.svd(M)[2][np.linalg.matrix_rank(M):].T
for dv in (0, 1, 2, 3):
    for _ in range(200):
        U = lorentz(); V = np.linalg.qr(rng.normal(size=(4, 4)))[0][:, :dv]
        D = null((ETA @ V).T) if dv else np.eye(4); N = null(V.T) if dv else np.eye(4)
        V2 = np.linalg.qr(U @ V)[0] if dv else V; N2 = null(V2.T) if dv else np.eye(4)
        g = np.sqrt(np.linalg.det((U @ D).T @ (U @ D))); gN = abs(np.linalg.det(N2.T @ U @ N))
        worst = max(worst, abs(g*gN - 1))
print("(b) stretch(D) * stretch(N) = 1, worst error %.1e" % worst)
