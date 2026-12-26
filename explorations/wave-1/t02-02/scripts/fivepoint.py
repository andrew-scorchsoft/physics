"""Five points: can the string's amplitude be moved into 11D symmetric form?

For five massless legs with generic momenta (spanning 4 dimensions) the supersymmetric
amplitudes form the 256-dim spinor space of 16 Clifford generators, transforming under the
rotations SO(7) of the unused directions as two real spinors.  When the momenta become
dependent the unused rotation group grows to SO(8), and a regular amplitude must be
invariant under it.  In 4D language states are Lambda^k(C^8), k = 0 (MHV), 4, 8 (anti-MHV).
"""
import numpy as np
from fractions import Fraction as F
from math import sqrt
from scipy.sparse import csr_matrix

def spin9():
    """Real symmetric 16x16 matrices G[0..8], {G,G}=2, product of all = 1."""
    s1 = np.array([[0,1],[1,0]]); s3 = np.diag([1,-1]); e = np.array([[0,1],[-1,0]]); I = np.eye(2)
    k = lambda *a: __import__('functools').reduce(np.kron, a)
    o = [k(e,s1,I), k(e,s3,I), k(I,e,s1), k(I,e,s3), k(s1,I,e), k(s3,I,e), k(e,e,e)]  # 7 real 8x8, square -1
    G = [k(e, a) for a in o] + [k(s1, np.eye(8)), k(s3, np.eye(8))]
    for i in range(9):
        for j in range(9): assert np.allclose(G[i]@G[j]+G[j]@G[i], 2*(i == j)*np.eye(16))
    return G

def fock():
    """Annihilators on Lambda(C^8), 256x256."""
    a = []
    for q in range(8):
        M = np.zeros((256, 256))
        for s in range(256):
            if s >> q & 1: M[s ^ (1 << q), s] = (-1)**bin(s & ((1 << q)-1)).count("1")
        a.append(M)
    return a

def main():
    G = spin9(); a = fock()
    # G[7]G[8] = rotation in the plane (transverse direction 7, special direction 8).
    J = G[7]@G[8]                                   # complex structure, J^2 = -1
    # real 16 generators S_A = (a + a^+), i(a^+ - a); choose pairing by J: e_q and J e_q
    E = np.eye(16)[:, :8]; B = np.hstack([E, J@E]); assert np.allclose(B.T@B, np.eye(16))
    S = [csr_matrix(x+x.T, dtype=complex) for x in a]+[csr_matrix(1j*(x.T-x)) for x in a]
    SS = [[x@y for y in S] for x in S]
    def rep(i, j):                                  # rotation generator on the 256
        W = B.T@(G[i]@G[j])@B
        return sum(W[A, C]*SS[A][C] for A in range(16) for C in range(16) if abs(W[A, C]) > 1e-12)/8
    casimir = lambda idx: sum(-rep(i, j)@rep(i, j) for i in idx for j in idx if i < j)
    C7 = casimir(range(7)); C7 = C7.toarray(); w, v = np.linalg.eigh(C7)
    inv7 = v[:, w < 1e-8]
    C8 = casimir(range(8)); C8 = C8.toarray(); w8, v8 = np.linalg.eigh(C8); T0 = v8[:, w8 < 1e-8]
    n = np.array([bin(s).count("1") for s in range(256)])
    ok = inv7.shape[1] == 3 and T0.shape[1] == 1
    print("SO(7) invariants:", inv7.shape[1], " SO(8) invariants:", T0.shape[1])
    t = T0[:, 0]; wt = [np.linalg.norm(t[n == k])**2 for k in range(9)]
    wt = np.array(wt)/wt[0]; mid = wt[4]
    print("regular amplitude at dependent momenta, |k=4|^2 / |k=0|^2 = %.12f (expected 14/9)" % mid)
    ok &= abs(mid-14/9) < 1e-10 and abs(wt[8]-1) < 1e-10 and abs(wt.sum()-2-14/9) < 1e-10
    # String: SU(4)xSU(4) form L+R has size^2 = 2.  Soft-scalar slopes must agree:
    # d ln f / d(unit scalar), squared: string e^{-(6+2k)phi}, 11D V^{3+k}
    for k in (0, 2, 3, 4, 5):
        s2 = F((6+2*k)**2, 4); m2 = F((3+k)**2)/(2*(F(1, 2)+F(1, 7)))
        ok &= m2/s2 == F(14, 9)/2
    print("volume slope^2 / dilaton slope^2 = 7/9 = (14/9)/2 at every order tested:", ok)
    # planted failure: keep the string's normalisation 2 for the 11D middle term
    x = t.copy(); x[n == 4] *= sqrt(2/mid)
    print("wrong normalisation leaves SO(8) violation", round(float(np.linalg.norm(C8@x)), 3))
    ok &= np.linalg.norm(C8@t) < 1e-8 and np.linalg.norm(C8@x) > 0.1
    return ok & residues()

def residues(top=40, D=11):
    """Virasoro-Shapiro level-n residue ~ prod_{k=1}^{n-1}(t+k)^2: exact Gegenbauer signs."""
    def run(D, top):
        for n in range(1, top+1):
            P = [F(1)]                              # in z, t = n(z-1)/2
            for k in range(1, n):
                for _ in (0, 1):
                    c0, c1 = F(2*k-n, n), F(1); Q = [F(0)]*(len(P)+1)
                    for i, x in enumerate(P): Q[i] += c0*x; Q[i+1] += c1*x
                    P = Q
            a = F(D-3, 2)                           # z^m expansion in C_j^{(a)}, all positive weights
            while P:
                d = len(P)-1
                lead = F(1)
                for i in range(d): lead *= 2*(a+i)/(i+1)
                c = P[-1]/lead
                if d % 2 == 0 and c <= 0: return n, d
                if d % 2 and c != 0: return n, d
                g0, g1 = [F(1)], [F(0), 2*a]        # C_d by recursion
                for m in range(1, d):
                    g = [F(0)]+[2*(m+a)/(m+1)*x for x in g1]
                    for i, x in enumerate(g0): g[i] -= (m+2*a-1)/(m+1)*x
                    g0, g1 = g1, g
                C = g0 if d == 0 else g1
                P = [x-c*y for x, y in zip(P, C)][:-1]
        return None
    r11, r24 = run(D, top), run(24, 6)
    print("D=11: every even spin 0..2n-2 strictly positive to level %d: %s;  D=24 first non-positive at (level, spin) %s"
          % (top, r11 is None, r24))
    return r11 is None and r24 is not None

if __name__ == "__main__":
    print("PASS" if main() else "FAIL")
