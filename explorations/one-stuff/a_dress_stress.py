"""Exact integer checks (D260, A-DRESS.md): a hopping lattice field with a symmetric, exactly conserved
nearest-neighbour stress tensor, and lattice linear gravity that accepts it as a source.
Staggering: a component sits half a step along each axis in its set `s`. d(f,i) flips axis i."""
import numpy as np
rng = np.random.default_rng(1); N = 5; D = 3
R = lambda: rng.integers(-9, 10, (N,)*D).astype(object)
sh = lambda f, i, n=1: np.roll(f, -n, i)                      # f(x+n e_i)
def d(f, s, i):                                               # exact staggered difference
    return (f - sh(f, i, -1), s - {i}) if i in s else (sh(f, i) - f, s | {i})
def dd(f, s, *ax):
    for i in ax: f, s = d(f, s, i)
    return f
lap = lambda f, s: sum(dd(f, s, i, i) for i in range(D))
S = lambda i, j: frozenset() if i == j else frozenset({i, j})
zero = lambda f: not np.any(f)

# --- matter: H = 1/2 sum [pi^2 + (D phi)^2 + m2 phi^2]
phi, pi, m2 = R(), R(), 3
phid, pid = pi, lap(phi, frozenset()) - m2*phi
g = lambda f, i: sh(f, i) - f                                 # forward difference (bond)
def rho4(p, q):                                               # 4 rho (site)
    return 2*q**2 + 2*m2*p**2 + sum(g(p, i)**2 + sh(g(p, i), i, -1)**2 for i in range(D))
def rho4dot(p, q, pd, qd):
    return 4*q*qd + 4*m2*p*pd + 2*sum(g(p, i)*g(pd, i) + sh(g(p, i)*g(pd, i), i, -1) for i in range(D))
def p2(p, q, i): return -(q + sh(q, i))*g(p, i)               # 2 p_i (bond), = energy flux
def p2dot(i): return -(pid + sh(pid, i))*g(phi, i) - (pi + sh(pi, i))*g(phid, i)
def T4(i, j):                                                 # 4 T_ij: site if i=j, plaquette otherwise
    if i == j:
        return (2*pi**2 - 2*m2*phi**2 + 2*g(phi, i)*sh(g(phi, i), i, -1)
                - sum(g(phi, k)**2 + sh(g(phi, k), k, -1)**2 for k in range(D) if k != i))
    return (g(phi, i) + sh(g(phi, i), j))*(g(phi, j) + sh(g(phi, j), i))
ok = {}
ok['d rho/dt = -div p'] = zero(rho4dot(phi, pi, phid, pid) + 2*sum(dd(p2(phi, pi, i), frozenset({i}), i) for i in range(D)))
ok['d p_i/dt = -div_j T_ij'] = all(zero(2*p2dot(i) + sum(dd(T4(i, j), S(i, j), j) for j in range(D))) for i in range(D))
ok['T_ij = T_ji'] = all(zero(T4(i, j) - T4(j, i)) for i in range(D) for j in range(D))

# --- linear gravity on the same staggering
def sym():
    a = {}
    for i in range(D):
        for j in range(i, D): a[i, j] = a[j, i] = R()
    return a
h, P = sym(), sym()
tr = lambda a: sum(a[i, i] for i in range(D))
divdiv = lambda a: sum(dd(a[i, j], S(i, j), i, j) for i in range(D) for j in range(D))
R1 = lambda a: divdiv(a) - lap(tr(a), frozenset())
def Ein2(a, i, j):                                            # 2 x linearised Einstein tensor
    e = -lap(a[i, j], S(i, j)) - dd(tr(a), frozenset(), i, j)
    e = e + sum(dd(a[k, j], S(k, j), i, k) + dd(a[k, i], S(k, i), j, k) for k in range(D))
    return e - R1(a) if i == j else e
xi = [R() for _ in range(D)]
pure = {(i, j): dd(xi[j], frozenset({j}), i) + dd(xi[i], frozenset({i}), j) for i in range(D) for j in range(D)}
ok['[L_0,L_i]=0 (R1 of pure gauge vanishes)'] = zero(R1(pure))
ok['wave operator gauge invariant'] = all(zero(Ein2(pure, i, j)) for i in range(D) for j in range(D))
ok['wave operator divergence-free'] = all(zero(sum(dd(Ein2(h, i, j), S(i, j), j) for j in range(D))) for i in range(D))
# Constraints: C0 = R1 - k rho, Ci = -2 div pi - k p_i.  hdot = 2(pi - tr/2), pidot = -Ein + k T/2, k = 4
k = 4
hd = {(i, j): 2*P[i, j] - (tr(P) if i == j else 0) for i in range(D) for j in range(D)}
Pd2 = {(i, j): -Ein2(h, i, j) + (k//4)*T4(i, j) for i in range(D) for j in range(D)}        # 2 pidot
C0d = R1(hd) - (k//4)*rho4dot(phi, pi, phid, pid)
C = [-2*sum(dd(P[i, j], S(i, j), j) for j in range(D)) - (k//2)*p2(phi, pi, i) for i in range(D)]
Cd = [-sum(dd(Pd2[i, j], S(i, j), j) for j in range(D)) - (k//2)*p2dot(i) for i in range(D)]
ok['dC0/dt = -div C'] = zero(C0d + sum(dd(C[i], frozenset({i}), i) for i in range(D)))
ok['dC_i/dt = 0'] = all(zero(c) for c in Cd)
for a, b in ok.items(): print(f'{str(b):6s}{a}')
assert all(ok.values())
