"""Check 2, section 5. numpy only, a few seconds. Usage: python3 check-2-torus.py
Part A: fibre charges of the Killing spinors of S5 and T(1,1), so which Z_k quotients keep supersymmetry.
Part B: uniform modes of S2 x S2 x T2 with unequal fluxes, against those of T(p,q) in type IIB."""
import numpy as np, itertools as it
np.set_printoptions(precision=5, suppress=True)

# --- Part A. Metric c^2 (dz + A)^2 + base, F = dA parallel on the base, z of period 2 pi, scaled so Ric = 4 g.
X = np.array([[0, 1], [1, 0]], complex); Y = np.array([[0, -1j], [1j, 0]]); Z = np.diag([1, -1]).astype(complex); I = np.eye(2)
g = [np.kron(X, I), np.kron(Y, I), np.kron(Z, X), np.kron(Z, Y)]; g.append(g[0]@g[1]@g[2]@g[3])
assert all(np.allclose(g[a]@g[b] + g[b]@g[a], 2*(a == b)*np.eye(4)) for a in range(5) for b in range(5))
gg = np.array([[(g[a]@g[b] - g[b]@g[a])/2 for b in range(5)] for a in range(5)])
d = np.eye(4)
def planes(a, b): F = np.zeros((4, 4)); F[0, 1], F[1, 0], F[2, 3], F[3, 2] = a, -a, b, -b; return F
J = planes(1, 1)
CP2 = np.einsum('ik,jl->ijkl', d, d) - np.einsum('il,jk->ijkl', d, d) + np.einsum('ik,jl->ijkl', J, J) - np.einsum('il,jk->ijkl', J, J) + 2*np.einsum('ij,kl->ijkl', J, J)
def S2S2(L):
    B = np.zeros((4,)*4)
    for p in (0, 2): B[p, p+1, p, p+1] = B[p+1, p, p+1, p] = L; B[p, p+1, p+1, p] = B[p+1, p, p, p+1] = -L
    return B
def killing(name, base, F, c):
    R = np.zeros((5,)*4); T = c*c/4*F@F.T
    R[:4, :4, :4, :4] = base - c*c/4*(np.einsum('ik,jl->ijkl', F, F) - np.einsum('il,jk->ijkl', F, F) + 2*np.einsum('ij,kl->ijkl', F, F))
    R[4, :4, 4, :4] = R[:4, 4, :4, 4] = T; R[4, :4, :4, 4] = R[:4, 4, 4, :4] = -T
    assert np.allclose(np.einsum('abcb->ac', R), 4*np.eye(5))
    e = np.eye(5); W = R - np.einsum('ac,bd->abcd', e, e) + np.einsum('ad,bc->abcd', e, e)
    # connection beyond the base: w[e][a][b] = (omega_e)^a_b
    w = np.zeros((5, 5, 5)); w[4, :4, :4] = -c/2*F
    for j in range(4): w[j, 4, :4] = c/2*F[:, j]; w[j, :4, 4] = -c/2*F[:, j]
    for s in (1, -1):
        ops = [np.einsum('abmn,mnij->abij', W, gg)]                     # O_ab eta = 0, then differentiate with D eta = s i/2 g eta
        def D(O):                                                                # one more frame index in front
            k = O.ndim - 2; out = np.einsum('...ij,ejk->e...ik', O, .5j*s*np.array(g))
            spin = np.einsum('eab,abij->eij', w, gg)/4                           # spin connection acts on both spinor indices of O
            out += np.einsum('eij,...jk->e...ik', spin, O) - np.einsum('...ij,ejk->e...ik', O, spin)
            for n in range(k): out -= np.moveaxis(np.tensordot(w, O, axes=(1, n)), 1, n+1)
            return out
        for _ in range(3): ops.append(D(ops[-1]))
        M = np.vstack([np.moveaxis(o, -1, 0).reshape(4, -1).T for o in ops])
        u, sv, vh = np.linalg.svd(M, full_matrices=False); r = (sv > 1e-9).sum(); K = vh[r:].conj().T
        first = 4 - np.linalg.matrix_rank(np.moveaxis(ops[0], -1, 0).reshape(4, -1).T, 1e-9)
        q = (.5j*s*c*g[4] + c*c/8*np.einsum('ij,ijkl->kl', F, gg[:4, :4]))/1j    # in this frame d eta/dz = i q eta
        assert np.allclose(q@K, K@(K.conj().T@q@K))
        ch = np.sort(np.linalg.eigvalsh(K.conj().T@q@K)); print("%s, sign %+d: first integrability condition leaves %d, all conditions leave %d; fibre charges %s" % (name, s, first, K.shape[1], ch))
        turn = np.exp(2j*np.pi*ch); assert np.allclose(turn, turn[0])            # what a full turn does to every spinor here
        for k in range(1, 9):
            lifts = [x for x in (1, -1) if abs(x**k*turn[0] - 1) < 1e-9]          # (lift)^k must be the identity
            kept = [(x, int((abs(x*np.exp(2j*np.pi*ch/k) - 1) < 1e-9).sum())) for x in lifts]
            print("   k = %d: %s" % (k, "no spin structure" if not lifts else ", ".join("lift %+d keeps %d" % z for z in kept)))
print("Part A"); killing("S5", CP2, 2*J, 1.); killing("T11", S2S2(6.), planes(3., 3.), 2/3)                 # F = 2 pi per sphere, one unit

# --- Part B. Five-dimensional potentials in the Einstein frame. x = logs of the radii squared of the two spheres and the last factor.
def masses(V, K, x0):
    n = len(x0); h = 1e-4
    def grad(x): return np.array([(V(x + h*e) - V(x - h*e))/(2*h) for e in np.eye(n)])
    def hess(x): return np.array([[(V(x+h*a+h*b) - V(x+h*a-h*b) - V(x-h*a+h*b) + V(x-h*a-h*b))/(4*h*h) for b in np.eye(n)] for a in np.eye(n)])
    x = np.array(x0, float)
    for _ in range(60): x = x - np.linalg.solve(hess(x), grad(x))
    assert abs(grad(x)).max() < 1e-7*abs(V(x)); return np.sort(np.linalg.eigvals(np.linalg.solve(2*K, hess(x))).real*(-12/V(x)))
# L = R - x' K x' - V, V = e^(2a)(...), a = -(sum of dims*log radius)/3
def kin(dims): D = np.array(dims, float); return np.diag(D)/4 + np.outer(D, D)/12
def M(p, q):
    def V(x):
        a1, a2, t = np.exp(x); return (a1*a2*t)**(-2/3)*(-2/a1 - 2/a2 + .5*(1/(a1*a2)**2 + (p/a1/t)**2 + (q/a2/t)**2))
    return V, kin([2, 2, 2])
def B(p, q):
    def V(x):
        a1, a2, c2 = np.exp(x); vol = a1*a2*c2**.5
        return vol**(-2/3)*(-2/a1 - 2/a2 + c2/2*((p/a1)**2 + (q/a2)**2) + .5/vol**2)
    return V, kin([2, 2, 1])
print("Part B: uniform m^2 L^2, S2 x S2 x T2 with fluxes (p, q) against T(p,q)")
for p, q in ((1, 1), (1, .95), (1, .6), (1, .2), (2, 1), (3, 2)):
    out = []
    for f in (M, B):
        V, K = f(p, q); best = None
        for x0 in it.product(np.log([.1, .2, .4, .8, 1.6]), repeat=3):
            try: m = masses(V, K, x0)
            except (AssertionError, np.linalg.LinAlgError, FloatingPointError): continue
            if np.all(np.isfinite(m)): best = m; break
        out.append(best)
    print("  (%g, %g): M-theory %s   IIB %s" % (p, q, *out))
