"""Two spacelike kicks make a scalar pair: the full amplitude, checked and traced.

Signature (-,+,+,+), hbar = c = 1.  Matter: S = int sqrt(-g)[-(dchi)^2/2 - m^2 chi^2/2 - xi R chi^2/2],
h = 2 phi, so the first-order coupling is phi_ab T^ab.  Kicks p1, p2 are absorbed, the pair q, k comes out.
All tensors below have lower indices unless a name ends in _up.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
eta = np.diag([-1., 1, 1, 1])
rng = np.random.default_rng(5)
dot = lambda a, b: a @ eta @ b
sym = lambda a, b: np.outer(a, b) + np.outer(b, a)

def V(q, l, m, xi):
    """<q|T|l>, l may be off shell."""
    p = q - l
    return sym(q, l) - eta*(dot(q, l) + m*m) + 2*xi*(np.outer(p, p) - eta*dot(p, p))

# second-order (seagull) vertex for minimal coupling, polarised in phi1, phi2
def quad(h, A, B):
    """second-order part of sqrt(-g)(-g^ab A_ab - B)/2, for h_ab, A_ab lower; A=d_a chi d_b chi, B=m^2 chi^2"""
    hu = eta @ h                       # h^a_b
    tr = np.trace(hu); hh = np.trace(hu @ hu)
    Aud = eta @ A                      # A^a_b
    s2 = tr*tr/8 - hh/4
    return -0.5*(s2*(np.trace(Aud) + B) - tr/2*np.trace(hu @ Aud) + np.trace(hu @ hu @ Aud))

def seagull(ph1, ph2, q, k, m):
    A, B = -sym(q, k), 2*m*m
    f = lambda ph: quad(2*ph, A, B)
    return f(ph1 + ph2) - f(ph1) - f(ph2)

BAS = []
for a in range(4):
    for b in range(a, 4):
        e = np.zeros((4, 4)); e[a, b] += .5; e[b, a] += .5; BAS.append(e)

def seagull_tensor(q, k, m):
    """X_{ab,cd} with X(ph1,ph2) = ph1^{ab} X_{ab,cd} ph2^{cd}"""
    X = np.zeros((4,)*4)
    E = np.eye(4)
    for a in range(4):
        for b in range(4):
            e1 = .5*sym(E[a], E[b])
            for c in range(4):
                for d in range(c, 4):
                    e2 = .5*sym(E[c], E[d])
                    v = seagull(eta@e1@eta, eta@e2@eta, q, k, m)
                    X[a, b, c, d] = X[a, b, d, c] = v
    return X

def exchange(p1, p2, q, k, m, xi):
    l1 = q - p1; d1 = dot(l1, l1) + m*m
    l2 = k - p1; d2 = dot(l2, l2) + m*m
    X = np.einsum('ab,cd->abcd', V(q, l1, m, xi), V(k, -l1, m, xi))/d1
    X = X + np.einsum('ab,cd->abcd', V(k, l2, m, xi), V(q, -l2, m, xi))/d2
    return X, d1, d2

def F(p, f2, f0):
    """upper-index response matrix F^{ab,cd} = f2 P2 + f0 P0"""
    th = eta - np.outer(eta@p, eta@p)/dot(p, p)
    P0 = np.einsum('ab,cd->abcd', th, th)/3
    P2 = .5*(np.einsum('ac,bd->abcd', th, th) + np.einsum('ad,bc->abcd', th, th)) - P0
    return f2*P2 + f0*P0

def trace(F1, X, F2, Y=None):
    Y = X if Y is None else Y
    return np.einsum('abcd,cdgh,abef,efgh->', X, F2, F1, np.conj(Y), optimize=True)

def pair(E, m, n):
    k = np.sqrt(E*E/4 - m*m + 0j) if np.iscomplexobj(n) else np.sqrt(E*E/4 - m*m)
    return np.concatenate([[E/2], k*n]), np.concatenate([[E/2], -k*n])

def kicks(E, e1, kk):
    return np.array([e1, 0, 0, kk]), np.array([E - e1, 0, 0, -kk])

def pole_coeff(Q2, m, xi, f2, f0):
    """T.F.T for on-shell scalars at p^2 = Q2 (my formula)"""
    b = 1 - 3*(1 - 4*xi)
    return (2*f2*(4*m*m + Q2)**2 + f0*(4*m*m + b*Q2)**2)/12

if __name__ == '__main__':
    m = 1.
    print('1. Ward identity with seagull, minimal coupling (exact cancellation against <T> at total momentum)')
    for _ in range(3):
        E, e1 = 2.9, rng.uniform(.3, 2.6); kk = 3.1
        p1, p2 = kicks(E, e1, kk)
        n = rng.normal(size=3); n /= np.linalg.norm(n); q, k = pair(E, m, n)
        X = exchange(p1, p2, q, k, m, 0)[0] + seagull_tensor(q, k, m)
        z = rng.normal(size=4); ph2 = rng.normal(size=(4, 4)); ph2 = ph2 + ph2.T   # lower-index
        up = lambda t: eta@t@eta
        ph1 = .5*sym(p1, z)
        lhs = np.einsum('ab,abcd,cd', up(ph1), X, up(ph2))
        zp = ph2 @ eta @ z
        L = dot(z, p2)*ph2 + sym(p1, zp)
        rhs = np.sum(up(L)*V(q, -k, m, 0))
        print('   ', lhs, rhs, 'sum/size', (lhs + rhs)/abs(lhs))

    print('2. pole coefficient: trace*d1^2 as d1 -> 0 (complex direction) against c(Q1^2)c(Q2^2)')
    for xi in (0, 1/6, .4):
        E, e1, kk = 2.9, 1.2, 3.1
        p1, p2 = kicks(E, e1, kk); Q1, Q2 = dot(p1, p1), dot(p2, p2)
        f = rng.normal(size=4)
        qq = np.sqrt(E*E/4 - m*m); c0 = (Q1 + e1*E)/(2*qq*kk)
        for eps in (1e-4, 1e-6):
            c = c0*(1 - eps); n = np.array([np.sqrt(1 - c*c + 0j), 0, c + 0j])
            q, k = pair(E, m, n)
            X, d1, d2 = exchange(p1, p2, q, k, m, xi)
            # holomorphic continuation: X^+ is the same polynomial in n, so use X not conj(X)
            t = np.einsum('abcd,cdgh,abef,efgh->', X, F(p2, f[1], f[3]), F(p1, f[0], f[2]), X, optimize=True)
            print(f'    xi={xi:.3f} cos(pole)={c0:.3f} eps={eps:g}', t*d1**2,
                  pole_coeff(Q1, m, xi, f[0], f[2])*pole_coeff(Q2, m, xi, f[1], f[3]))
