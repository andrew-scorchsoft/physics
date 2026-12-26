"""Independent count of six-point local terms with twelve supercharges. Shares no code with decide.py beyond arithmetic.
Each term is Q^6 Qbar^6 acting on a six-field operator with any fields (scalars, fermions, field strengths) and
derivatives. Rank of the resulting six components = number of independent terms. Usage: count.py K Mlegs"""
import sys
from itertools import combinations, permutations, combinations_with_replacement as cwr
from n4 import *
TRI = list(combinations(range(1, 7), 3)); BR = [(t, i, j) for t in 'ab' for i, j in combinations(range(1, 7), 2)]
def weights(m):
    w = [0]*6
    for t, i, j in m:
        for x in (i, j): w[x-1] += 1 if t == 'b' else -1
    return tuple(w)
def count(K, S, npts=None):
    table = {}
    for m in cwr(BR, 2*(K-2)): table.setdefault(weights(m), []).append(m)
    base = [1 if l in S else 2 for l in range(1, 7)]; seeds = []
    for A in cwr(TRI, 3):                                     # symmetrised over the three flavours below
        h = tuple(base[i]-sum(i+1 in a for a in A) for i in range(6)); seeds += [(A, m) for m in table.get(h, [])]
    comps = []
    Pl = [l for l in range(1, 7) if l not in S]
    for q in permutations(S):
        F = [[], [], []]
        for j, (p, m) in enumerate(zip(Pl, q)):
            F[j].append(m)
            for x in range(3):
                if x != j: F[x].append(p)
        comps.append(tuple(tuple(sorted(f)) for f in F))
    rows = []
    for _ in range(npts or len(seeds)//6+10):
        k = kin(6); br = {(t, i, j): (k.a if t == 'a' else k.b)(i, j) for t, i, j in BR}; M = {}
        for A in TRI:
            o = [0]*6; a, b, c = A; o[a-1], o[b-1], o[c-1] = k.b(b, c), k.b(c, a), k.b(a, b)
            for T in TRI: M[A, T] = gam(k, T, o)
        val = []
        for _, m in seeds:
            x = 1
            for y in m: x = x*br[y] % P
            val.append(x)
        for T in comps:
            sg = order_sign(T+(tuple(S),)); cache = {}
            for A in {s[0] for s in seeds}: cache[A] = sg*sum(M[A[p[0]], T[0]]*M[A[p[1]], T[1]] % P*M[A[p[2]], T[2]] for p in permutations(range(3))) % P
            rows.append([cache[A]*x % P for (A, _), x in zip(seeds, val)])
    return len(seeds), rank(np.array(rows, dtype=object))
if __name__ == "__main__":
    random.seed(6); S = tuple(int(c) for c in sys.argv[2]); print(f"K={sys.argv[1]} M legs {S}: seeds, independent terms:", count(int(sys.argv[1]), S, 60 if sys.argv[1] == "3" else None))
