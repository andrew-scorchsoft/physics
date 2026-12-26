"""Twelve supercharges: six-field contact terms and what they do to the Levi-Civita part of Z1.
Exact arithmetic modulo 2^31-1. Helpers ff.py and n4.py are copied from wave-1/t02-05."""
import sys
from itertools import combinations, permutations, product
from n4 import *

HALF = inv(2); L6 = range(1, 7)
SM = Sys(2, True); SM.solve()
def pick(a20, a21, q):
    """sixteen-supercharge solution with given four-point data (from wave 1)"""
    T = np.array([v[SM.off[3]:] for v in SM.sol], dtype=object)
    M = np.concatenate([T.T, np.array([[a20], [a21], [q]], dtype=object)], axis=1)
    R, piv = rref(M); assert T.shape[0] not in piv
    c = [0]*T.shape[0]
    for r, p in enumerate(piv): c[p] = int(R[r, -1])
    return [sum(ci*v[j] for ci, v in zip(c, SM.sol)) % P for j in range(SM.n)]
DIRM = np.array([pick(1, 0, 0), pick(0, 1, 0), pick(0, 0, 1)], dtype=object)
def zvals(k): return [int(x) % P for x in DIRM.dot(np.array([int(x) for x in SM.zrow(k)], dtype=object))]

EPSL = {(0, 1): 1, (0, 2): -1, (1, 2): 1}          # epsilon_{ABC} for the two labels carried by a P scalar
def om(k, A):
    """two Qbar's of one flavour acting on eta_a eta_b eta_c: [ab]eta_c + [bc]eta_a + [ca]eta_b"""
    o = [0]*6; a, b, c = A
    o[a-1], o[b-1], o[c-1] = k.b(b, c), k.b(c, a), k.b(a, b)
    return o
def singlets(S):
    """six SU(3) singlets of three P scalars (legs not in S) and three M scalars (legs in S)"""
    Pl = [l for l in L6 if l not in S]; out = []
    for m in permutations(S):
        terms = []
        for miss in product(range(3), repeat=3):
            sg = 1; F = [[], [], []]
            for p, mm, a in zip(Pl, m, miss):
                pr = tuple(x for x in range(3) if x != a); sg *= EPSL[pr]
                for x in pr: F[x].append(p)
                F[a].append(mm)
            T = tuple(tuple(sorted(f)) for f in F)
            if all(len(t) == 3 for t in T): terms.append((T, sg*order_sign(T+(tuple(S),))))
        out.append(terms)
    return out
def dterm(k, S, comps, sing=None):
    """components (T1,T2,T3) of Q^6 Qbar^6 on each singlet: rows components, columns singlets"""
    sing = sing or singlets(S); cache = {}
    def M(A, T):
        if (A, T) not in cache: cache[A, T] = gam(k, T, om(k, A))
        return cache[A, T]
    out = []
    for T in comps:
        sg = order_sign(tuple(T)+(tuple(S),))
        out.append([sg*sum(c*M(X[0], T[0]) % P*M(X[1], T[1]) % P*M(X[2], T[2]) for X, c in terms) % P for terms in sing])
    return out
def odd(f, k): return (np.array(f(k), dtype=object) - np.array(f(k.swap()), dtype=object))*HALF % P

def drop(lab):
    """Z1 with label `lab` not in the supersymmetry: (three kept triples, M legs)"""
    return [Z1T[f] for f in range(4) if f != lab-1], Z1T[lab-1]

if __name__ == "__main__":
    random.seed(3)
    for lab in (1, 2, 3, 4):
        T, S = drop(lab); rows = []; full = []
        for _ in range(30):
            k = kin(6)
            d = odd(lambda q: dterm(q, S, [T])[0], k); z = odd(zvals, k)
            rows.append(list(d)+list(z)); full.append(dterm(k, S, [T])[0])
        M = np.array(rows, dtype=object)
        print(f"drop label {lab}: M legs {S}; rank of six terms in Z1 {rank(np.array(full,dtype=object))}, of odd parts {rank(M[:,:6])}, "
              f"of N=4 odd part {rank(M[:,6:])}, together {rank(M)}")
        N = null(M); 
        for v in rref(np.array(N, dtype=object))[0] if N else []: print("   ", [str(rat(x)) for x in v])
