"""Exact checks on small systems, with kicks that act on both species at once.

Species 1 starts in its ground state |0>. E sends species 2's state to species 1's.
Heisenberg map: Es(X) = <0|_1 Phi*(X x 1) |0>_1, an operator on species 2.

(I1)  |<u|Es(B+ A)|v>|^2 <= <u|Es(A+ A)|u> <v|Es(B+ B)|v>   for non-entangling E
(I0)  the case B = 1 :  Es(X) Es(X)+ <= Es(X+ X)
"""
import numpy as np
rng = np.random.default_rng(1)
g = lambda *s: rng.normal(size=s) + 1j*rng.normal(size=s)

def normalise(Ks):
    S = sum(K.conj().T@K for K in Ks); w, V = np.linalg.eigh(S)
    R = V@np.diag(w**-.5)@V.conj().T
    return [K@R for K in Ks]

def Es(Ks, X, d1, d2):
    "Kraus operators act on H1 x H2"
    O = np.kron(X, np.eye(d2)); Z = sum(K.conj().T@O@K for K in Ks)
    return Z.reshape(d1, d2, d1, d2)[0, :, 0, :]

def choi(Ks, d1, d2):
    "sum_ij E(|i><j|) x |i><j| : state of species 1 and a helper beside species 2"
    C = np.zeros((d1*d2, d1*d2), complex)
    for K in Ks:
        T = K.reshape(d1, d2, d1, d2)[:, :, 0, :]          # out1,out2,in2
        for b in range(d2):
            v = T[:, b, :].reshape(-1); C += np.outer(v, v.conj())
    return C

def pt(C, d1, d2):
    return C.reshape(d1, d2, d1, d2).transpose(0, 3, 2, 1).reshape(d1*d2, d1*d2)
low = lambda C, d1, d2: np.linalg.eigvalsh(pt(C, d1, d2))[0]

def margins(Ks, d1, d2, n=6):
    m0 = m1 = 9
    for _ in range(n):
        A, B, u, v = g(d1, d1), g(d1, d1), g(d2), g(d2)
        A /= np.linalg.norm(A); B /= np.linalg.norm(B)
        u /= np.linalg.norm(u); v /= np.linalg.norm(v)
        x = Es(Ks, A, d1, d2)
        m0 = min(m0, np.linalg.eigvalsh(Es(Ks, A.conj().T@A, d1, d2) - x@x.conj().T)[0])
        l = abs(u.conj()@Es(Ks, B.conj().T@A, d1, d2)@v)**2
        r = (u.conj()@Es(Ks, A.conj().T@A, d1, d2)@u).real*(v.conj()@Es(Ks, B.conj().T@B, d1, d2)@v).real
        m1 = min(m1, r-l)
    return m0, m1

def random_checks():
    for d1, d2 in [(2, 2), (3, 3), (3, 2)]:
        w0 = w1 = 9; worst_pt = 9
        for _ in range(700):                                   # every Kraus operator is A1 x A2, both non-trivial
            # normalise species 2's and species 1's parts so that the product form survives
            M = normalise([g(d2, d2) if rng.random() < .5 else np.outer(g(d2), g(d2)) for _ in range(rng.integers(0, 4))] + [g(d2, d2)])
            Ks = []
            for m in M:
                for U in normalise([g(d1, d1) for _ in range(rng.integers(1, 3))]): Ks.append(np.kron(U, m))
            a, b = margins(Ks, d1, d2); w0, w1 = min(w0, a), min(w1, b)
            worst_pt = min(worst_pt, low(choi(Ks, d1, d2), d1, d2))
        print(f"  d=({d1},{d2}) product joint kicks, 700 maps: least PT eigenvalue {worst_pt:+.1e}; worst margin I0 {w0:+.1e}, I1 {w1:+.1e}")
        w0 = w1 = 9; bad0 = bad1 = n = 0
        for _ in range(700):                                   # entangled Kraus operators, mixed with noise to the edge
            Ks0 = normalise([g(d1*d2, d1*d2) for _ in range(rng.integers(1, 3))])
            a, b = margins(Ks0, d1, d2, 20); bad0 += a < -1e-10; bad1 += b < -1e-10
            C0 = choi(Ks0, d1, d2); I = np.eye(d1*d2)/d1
            lo = low(C0, d1, d2); p = max(0, -lo/(1/d1-lo))    # least white noise that makes E PPT
            dep = [np.sqrt(p/d1)*np.kron(np.outer(np.eye(d1)[i], np.eye(d1)[j]), np.eye(d2)) for i in range(d1) for j in range(d1)]
            Ks = [np.sqrt(1-p)*K for K in Ks0] + dep
            assert low(choi(Ks, d1, d2), d1, d2) > -1e-9
            a, b = margins(Ks, d1, d2, 20); w0, w1 = min(w0, a), min(w1, b)
        print(f"  d=({d1},{d2}) entangled joint kicks at the PPT edge, 700 maps: worst margin I0 {w0:+.1e}, I1 {w1:+.1e}; before the noise they fail in {bad0}, {bad1}")

def swap():
    S = np.eye(4)[[0, 2, 1, 3]].astype(complex); X = np.array([[0, 1], [0, 0]])
    r = Es([S], X, 2, 2)[0, 1]; nu = Es([S], X.T@X, 2, 2)[0, 0].real
    print(f"  swap: response r = {abs(r):.3f}, glow = {nu:.3f}; product stays product, but with a helper the least PT eigenvalue is {low(choi([S],2,2),2,2):+.3f}")

def sdp():
    try: import cvxpy as cp
    except ImportError: print("  (cvxpy not installed, skipped)"); return
    for r in (.05, .1, .3, .45):
        J = cp.Variable((4, 4), hermitian=True)                # Choi, index (out1, in2)
        P = lambda a, b: np.eye(2)[[a]].T@np.eye(2)[[b]]
        el = lambda i, a, j, b: J[2*i+a, 2*j+b]
        JT = cp.bmat([[el(i, b, j, a) for j in (0, 1) for b in (0, 1)] for i in (0, 1) for a in (0, 1)])
        cons = [J >> 0, JT >> 0] + [el(0, a, 0, b)+el(1, a, 1, b) == (a == b) for a in (0, 1) for b in (0, 1)]
        cons += [el(1, 1, 0, 0) == r]
        f = cp.Problem(cp.Minimize(cp.real(el(1, 0, 1, 0))), cons).solve()
        print(f"  r={r}: least glow over ALL non-entangling channels {f:.6f}, r^2 = {r*r:.6f}, (1-sqrt(1-4r^2))/2 = {(1-np.sqrt(1-4*r*r))/2:.6f}")

if __name__ == "__main__":
    print("1. Random maps"); random_checks()
    print("2. Swap"); swap()
    print("3. The bound is the best possible (two-level species, convex programme)"); sdp()
