"""Eight supercharges, strongest version of the parity condition.
Take the sixteen-supercharge solution with a20, a21, a00^2 all independent. Its six-scalar amplitudes
then contain Levi-Civita terms. Ask whether local six-point terms invariant under only eight
supercharges (flavours 1,2) can remove every one of them, in every colour ordering."""
import sys, time
from itertools import combinations, combinations_with_replacement as cwr
from n4 import *

HALF = inv(2)
SM = Sys(2, True); SM.solve()
def pick(a20, a21, q):
    """solution of the N=4 system with the given four-point data"""
    T = np.array([v[SM.off[3]:] for v in SM.sol], dtype=object)       # rows: solutions
    M = np.concatenate([T.T, np.array([[a20], [a21], [q]], dtype=object)], axis=1)
    R, piv = rref(M); assert T.shape[0] not in piv
    c = [0]*T.shape[0]
    for r, p in enumerate(piv): c[p] = int(R[r, -1])
    return [sum(ci*v[j] for ci, v in zip(c, SM.sol)) % P for j in range(SM.n)]
DIRS = [pick(1, 0, 0), pick(0, 1, 0), pick(0, 0, 1)]
DIRM = np.array(DIRS, dtype=object)

def zvals(k): return [int(x) % P for x in DIRM.dot(np.array([int(x) for x in SM.zrow(k)], dtype=object))]

def six_scalar(k, Ts):
    """N=4 value of each component T (flavour -> legs) for the three data directions"""
    nu = nubasis(k)
    B = np.array([quartic(k, shiftT(Z1T, r), nu) for r in range(5)], dtype=object).T
    Q = np.array([quartic(k, T, nu) for T in Ts], dtype=object).T
    R, piv = rref(np.concatenate([B, Q], axis=1)); assert piv == list(range(5))
    W = R[:, 5:].astype(object)
    Z = np.array([zvals(k.cyc(r)) for r in range(5)], dtype=object)
    return (W.T.dot(Z)) % P                                            # comps x 3

def odd(f, k): return (f(k) - f(k.swap()))*HALF % P

BR = [(t, i, j) for t in 'ab' for i, j in combinations(range(1, 7), 2)]
def wt(m):
    w = [0]*7
    for t, i, j in m:
        for x in (i, j): w[x] += 1 if t == 'b' else -1
    return tuple(w[1:])
SEEDS = {}
for m in cwr(BR, 2): SEEDS.setdefault(wt(m), []).append(m)
TRI = list(combinations(range(1, 7), 3))

def config(v, w, lab):
    """V+ at v, V- at w, hypers elsewhere with label 3 or 4"""
    hyp = [i for i in range(1, 7) if i not in (v, w)]
    T3 = tuple(sorted([w]+[h for h, l in zip(hyp, lab) if l == 3])); T4 = tuple(sorted([w]+[h for h, l in zip(hyp, lab) if l == 4]))
    comps = []
    for pr in combinations(hyp, 2):
        comps.append((tuple(sorted((v,)+pr)), tuple(sorted((v,)+tuple(h for h in hyp if h not in pr))), T3, T4))
    seeds = []
    base = {i: 2 if i == v else 0 if i == w else 1 for i in range(1, 7)}
    for A in TRI:
        for B in TRI:
            h = tuple(base[i]-(i in A)-(i in B) for i in range(1, 7))
            seeds += [(A, B, m) for m in SEEDS.get(h, [])]
    return comps, seeds

def dterm(k, comps, seeds):
    """six-scalar components of Qtilde^4 Q^4 acting on each seed: always local, always invariant"""
    br = {(t, i, j): (k.a if t == 'a' else k.b)(i, j) for t, i, j in BR}
    M = {}
    for A in TRI:
        om = [0]*6; a, b, c = A
        om[a-1], om[b-1], om[c-1] = k.b(b, c), k.b(c, a), k.b(a, b)
        for T in TRI: M[A, T] = gam(k, T, om)
    sv = [br[m[0]]*br[m[1]] % P for _, _, m in seeds]
    out = []
    for T in comps:
        sg = order_sign(T)
        out.append([sg*M[A, T[0]] % P*M[B, T[1]] % P*x % P for (A, B, _), x in zip(seeds, sv)])
    return np.array(out, dtype=np.int64)

def test(v, w, lab, npts=60, control=False):
    comps, seeds = config(v, w, lab); rows = []
    for _ in range(npts):
        k = kin(6)
        t = odd(lambda q: six_scalar(q, comps), k)
        if control:                    # planted failure: a target of the same form with random junk
            t = np.array([[pow(int(x)+j+1, 3, P) for j, x in enumerate(r)] for r in t], dtype=object)
        rows.append(np.concatenate([odd(lambda q: dterm(q, comps, seeds), k), t.astype(np.int64)], axis=1))
    M = np.concatenate(rows); n = len(seeds)
    R, piv = rref(M)
    r = sum(p < n for p in piv)
    nz = rank(M[:, n:]) if M[:, n:].any() else 0
    return n, M.shape[0], r, nz, len(piv)-r

if __name__ == "__main__":
    random.seed(2); t0 = time.time()
    # components using at most four real scalar directions must be free of Levi-Civita terms already
    k = kin(6); ok = True
    full = [T for T in [(A, B, C, D) for A in TRI for B in TRI for C in TRI for D in TRI]
            if all(sum(l in t for t in T) == 2 for l in range(1, 7))]
    random.shuffle(full)
    vals = odd(lambda q: six_scalar(q, full[:400]), k); n0 = n6 = 0
    for T, x in zip(full[:400], vals):
        kinds = {tuple(f for f in range(4) if l in T[f]) for l in range(1, 7)}
        if len(kinds) == 6: n6 += 1; ok &= any(x)
        else: n0 += 1; ok &= not any(x)
    print(f"N=4 theory: Levi-Civita part nonzero in all {n6} six-direction components, zero in the other {n0}: {ok}", flush=True)
    labs = [(3,3,4,4), (3,4,3,4), (3,4,4,3), (4,4,3,3), (4,3,4,3), (4,3,3,4)]
    print("columns: seeds, equations, rank of eight-supercharge terms, rank of target, part of target NOT removable")
    for w in range(2, 7):
        for lab in labs[:3] if len(sys.argv) < 2 else labs:
            print("V- at", w, "labels", lab, test(1, w, lab), f"{time.time()-t0:.0f}s", flush=True)
    print("planted failure:", test(1, 2, labs[0], control=True))
