"""Check 2, sections 2 and 3: invariant forms and metrics on SU(3)/U(1)^2, and the lost constraint in the 8. numpy only, about a second.
Usage: python3 check-2-setup.py
Everything comes from the 3x3 matrices. A tensor in the 8 is a T-invariant element of (adjoint) x (tensors on R^6)."""
import numpy as np, itertools as it
def E(i, j): m = np.zeros((3, 3), complex); m[i, j] = 1; return m
T = [m for i, j in ((0, 1), (1, 2), (2, 0)) for m in (E(i, j) - E(j, i), 1j*(E(i, j) + E(j, i)))]
T += [1j*np.diag([1, -1, 0]).astype(complex), 1j*np.diag([1, 1, -2])/3**.5]
C = np.array([[[np.trace((a@b - b@a)@c.conj().T).real/2 for c in T] for b in T] for a in T])          # [T_a, T_b] = C[a,b,c] T_c
def null(M, tol=1e-9): u, s, v = np.linalg.svd(M); return v[(s > tol).sum():].T
def act(h, k):                                                                                   # isotropy action on k-tensors of R^6
    M = np.zeros((6**k,)*2)
    for i in range(k): M += np.kron(np.kron(np.eye(6**i), C[6+h, :6, :6].T), np.eye(6**(k-1-i)))
    return M
N2 = null(np.vstack([act(0, 2), act(1, 2)])); P = np.eye(36).reshape(6, 6, 36).transpose(1, 0, 2).reshape(36, 36)
for name, s in (("symmetric", 1), ("antisymmetric", -1)):
    B = N2@null(N2.T@(P - s*np.eye(36))@N2); off = max(abs(B[6*a+b]).max() for a in range(6) for b in range(6) if a//2 != b//2)
    print("invariant %s two-tensors: %d, largest entry between different pairs %.0e" % (name, B.shape[1], off))
print("invariant one-forms: %d" % null(np.vstack([act(0, 1), act(1, 1)])).shape[1])
def dtwo(w):                                                                                     # d of an invariant two-form on the coset: -sum C_ab^c w_c.
    c = C[:6, :6, :6]; X = -np.einsum('abe,ec->abc', c, w); return X + X.transpose(1, 2, 0) + X.transpose(2, 0, 1)
d3 = []
for k in range(3): w = np.zeros((6, 6)); w[2*k, 2*k+1] = 1; w[2*k+1, 2*k] = -1; d3.append(dtwo(w))
print("d of the three area forms (same orientation convention for every root): differences %.0e, size %.3f" % (max(abs(d3[0]-d3[1]).max(), abs(d3[0]-d3[2]).max()), abs(d3[0]).max()))

rho = np.array([C[a].T for a in range(8)])                                                       # the 8
rng = np.random.default_rng(2)
def test(A, f, control=False):
    q = np.repeat(np.array(A, float), 2)**-.5; c = np.einsum('abc,a,b,c->abc', C[:6, :6, :6], q, q, 1/q)
    G = .5*(c - np.einsum('bca->abc', c) + np.einsum('cab->abc', c)); e = np.array([q[a]*rho[a] for a in range(6)])
    H = np.vstack([np.kron(rho[6+h], np.eye(6)) + np.kron(np.eye(8), -C[6+h, :6, :6]) for h in range(2)])      # T-invariance of v tensor one-form
    xi = null(H).reshape(8, 6, -1)
    D = np.einsum('avw,wbn->vabn', e, xi) - np.einsum('abc,vcn->vabn', G, xi)                     # nabla_a xi_b
    S = (D + D.transpose(0, 2, 1, 3))/2; div = np.einsum('vaan->vn', D)
    lost = null((S + np.einsum('ab,vn->vabn', np.eye(6), div)/3).reshape(-1, xi.shape[-1])); kil = null(S.reshape(-1, xi.shape[-1]))
    if control: lost = rng.normal(size=(xi.shape[-1], 1))                                        # any one-form instead of the Killing vector
    # flux term for the lost direction: eta = i_xi G must be closed (then exact in the 8, so it's orthogonal to co-closed c)
    w = np.zeros((6, 6))
    for k in range(3): w[2*k, 2*k+1] = f[k]/A[k]; w[2*k+1, 2*k] = -f[k]/A[k]
    eps = np.zeros((6,)*6)
    for p in it.permutations(range(6)): eps[p] = np.linalg.det(np.eye(6)[list(p)])
    F = .5*np.einsum('mn,mnabcd->abcd', w, eps); et = np.einsum('vnk,npqr->vpqrk', xi@lost, F)
    N = np.einsum('avw,wpqrk->vapqrk', e, et)
    for i in range(3): N -= np.moveaxis(np.moveaxis(np.tensordot(G, et, axes=(2, 1+i)), 2, 0), 2, 2+i)
    dN = N - np.moveaxis(N, 1, 2) + np.moveaxis(N, 1, 3) - np.moveaxis(N, 1, 4)
    return xi.shape[-1], lost.shape[1], kil.shape[1], abs(dN).max()/abs(et).max()
print("sizes A, fluxes f (adding up to zero): one-forms in the 8, lost constraint directions, Killing vectors, |d(i_xi G)|")
for A in ([1, 1, 2], [1, 1, 1], [1, 1, 4], [1, 2, 3], [1, 1, 5.784], [1, 2.877, 6.653], list(rng.uniform(.1, 5, 3)), list(rng.uniform(.1, 5, 3))):
    f = rng.normal(size=3); f -= f.mean(); print("  ", np.round(A, 3), "%d %d %d %.0e" % test(A, f))
f = np.array([1., 2., -3.]); print("   control, a random one-form instead of the Killing vector: |d(i_xi G)| = %.2f" % test([1, 2, 3], f, True)[3])
