"""Exact small systems: is the first-order test really the four inequalities of Lemma 1?

Species i is a random few-level system. X_i = T_i(P) is a random raising matrix (levels are not evenly
spaced and X_i is not an oscillator), so T_i(-P) = X_i^dagger. The step is rho -> rho + g L(rho) with
  jumps  G_i, A_i for T_i(P), T_i(-P);  cross terms M12(P) = n + i q,  M12(-P) = (n - i q)^*;
  Hamiltonian  h^* T1(-P) T2(P) + h.c.
Lemma 1:  output positive  <=>  |n+iq|^2 <= G1 G2 and |n-iq|^2 <= A1 A2
          output PPT       <=>  |n-ih|^2 <= A1 G2 and |n+ih|^2 <= G1 A2   (for the first-order step)
and these give |h+q| <= sqrt(G2)(sqrt(A1)+sqrt(G1)),  |h-q| <= sqrt(G1)(sqrt(A2)+sqrt(G2)).
"""
import numpy as np
rng = np.random.default_rng(5)
dag = lambda a: a.conj().T

def raising(d):
    X = np.triu(rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d)), 1).conj().T
    return X

def step(X1, X2, G1, A1, G2, A2, n, q, h):
    d1, d2 = len(X1), len(X2)
    a, b = np.kron(X1, np.eye(d2)), np.kron(np.eye(d1), X2)
    ops = [a, b, dag(a), dag(b)]                       # T1(P), T2(P), T1(-P), T2(-P)
    u, v = n + 1j * q, np.conj(n - 1j * q)             # M12(P), M12(-P)
    M = np.zeros((4, 4), complex)
    M[:2, :2] = [[G1, u], [np.conj(u), G2]]
    M[2:, 2:] = [[A1, v], [np.conj(v), A2]]
    H = np.conj(h) * dag(a) @ b                         # h is the value at P; T1(-P) T2(P) carries its conjugate
    H = H + dag(H)
    K = 1j * H + .5 * sum(M[i, j] * dag(ops[j]) @ ops[i] for i in range(4) for j in range(4))
    def L(r):
        return sum(M[i, j] * ops[i] @ r @ dag(ops[j]) for i in range(4) for j in range(4) if M[i, j]) - K @ r - r @ dag(K)
    return L

def pt(r, d1, d2):
    return r.reshape(d1, d2, d1, d2).transpose(0, 3, 2, 1).reshape(d1 * d2, d1 * d2)

def lowest(r1, psi):                                   # first-order eigenvalue, at right angles to the input
    Q = np.eye(len(psi)) - np.outer(psi, psi.conj())
    m = Q @ r1 @ Q
    return np.linalg.eigvalsh((m + dag(m)) / 2).min()

def random_state(d):
    v = rng.normal(size=d) + 1j * rng.normal(size=d)
    return v / np.linalg.norm(v)

def worst(L, X1, X2, G1, A1, G2, A2, n=300):
    """Least first-order eigenvalue over random product inputs, plus the inputs the proof uses."""
    d1, d2 = len(X1), len(X2)
    lo_pos = lo_pt = 0
    def test(s1, s2):
        nonlocal lo_pos, lo_pt
        psi = np.kron(s1, s2); r = L(np.outer(psi, psi.conj()))
        lo_pos = min(lo_pos, lowest(r, psi))
        lo_pt = min(lo_pt, lowest(pt(r, d1, d2), np.kron(s1, s2.conj())))
    for _ in range(n):
        test(random_state(d1), random_state(d2))
    for s1 in (np.eye(d1)[0], np.eye(d1)[-1]):
        for s2 in (np.eye(d2)[0], np.eye(d2)[-1]):
            test(s1, s2)
    return lo_pos, lo_pt

if __name__ == "__main__":
    bad = [0, 0, 0]; N = 1500; kept = 0; tight = 9
    for t in range(N):
        X1, X2 = raising(rng.integers(2, 5)), raising(rng.integers(2, 5))
        G1, A1, G2, A2 = rng.uniform(0, 2, 4)
        n = rng.normal(size=2) @ [1, 1j] * rng.uniform(0, .7); q = rng.normal(size=2) @ [1, 1j] * rng.uniform(0, .7)
        h = rng.normal(size=2) @ [1, 1j] * rng.uniform(0, .7)
        L = step(X1, X2, G1, A1, G2, A2, n, q, h)
        p, e = worst(L, X1, X2, G1, A1, G2, A2, 40)
        pos = abs(n + 1j*q)**2 <= G1*G2 and abs(n - 1j*q)**2 <= A1*A2
        ppt = abs(n - 1j*h)**2 <= A1*G2 and abs(n + 1j*h)**2 <= G1*A2
        bad[0] += pos != (p > -1e-10); bad[1] += ppt != (e > -1e-10)
        if pos and ppt:
            kept += 1
            r = min(np.sqrt(G2)*(np.sqrt(A1)+np.sqrt(G1)) - abs(h+q), np.sqrt(G1)*(np.sqrt(A2)+np.sqrt(G2)) - abs(h-q))
            bad[2] += r < 0; tight = min(tight, r)
    print(f"{N} random small systems. Positivity rule wrong {bad[0]} times, PPT rule wrong {bad[1]} times.")
    print(f"{kept} pass both. Pull bound broken {bad[2]} times, least margin {tight:.4f}.")

    print("\nOne-way and two-way pulls, strength 1, no drag: least G1 G2 that passes")
    print("  two-way h=1, q=0: G1 G2 >= 1.   one-way h=q=1/2: G1 G2 >= 1/4.   (from the rule)")

    print("\nIs the rule enough? At the edge (G1 A2 = A1 G2 = |h|^2, n = q = 0), rebuild the step from product operations")
    X, Y = raising(3), raising(4); I1, I2 = np.eye(3), np.eye(4)
    G1, G2, A1, A2 = .5, .8, 1.25, 2.; h = np.exp(.7j)
    Lh = step(X, Y, G1, A1, G2, A2, 0, 0, h)
    a = rng.normal(size=(12, 12)) + 1j*rng.normal(size=(12, 12)); r = a @ dag(a); r /= np.trace(r)
    k1 = .5*(G1*dag(X)@X + A1*X@dag(X)); k2 = .5*(G2*dag(Y)@Y + A2*Y@dag(Y))
    for g in (1e-2, 1e-3, 1e-4):
        out = np.zeros_like(r)
        for t in range(4):                             # random phases: average of alpha*beta is fixed, alpha*beta^* is zero
            w = 1j**t
            for P1, P2, x, y, z in ((dag(X), Y, A1, G2, -1j*np.conj(h)), (X, dag(Y), G1, A2, -1j*h)):
                K1 = I1 + np.sqrt(2*g*x)*w*P1 - g*k1
                K2 = I2 + np.sqrt(2*g*y)*np.conj(w)*z*P2 - g*k2
                K = np.kron(K1, K2); out += K @ r @ dag(K)/8
        print(f"  step g={g:.0e}: (product operations - (1 + gL))/g = {abs((out - r - g*Lh(r))/g).max():.1e}")

    print("\nCold common bath, pure friction D=1 on both (G=0, A=2, n=1, q=i, h=0): vacuum dark")
    X = raising(3); Y = raising(3)
    L = step(X, Y, 0, 2, 0, 2, 1, 1j, 0)
    e0 = np.eye(9)[0]
    v = L(np.outer(e0, e0))
    p, e = worst(L, X, Y, 0, 2, 0, 2)
    print(f"  effect on the vacuum {abs(v).max():.1e}; positive: {p:+.1e}; least partial transpose {e:+.3f}  -> it entangles excited matter")
