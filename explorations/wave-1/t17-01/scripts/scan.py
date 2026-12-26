"""Kill test: list embeddings of Lorentz x K in SO(n), branch the half-spinor
exactly, and look for more than one net family.

Usage: python scan.py K nmax     with K one of su5, so10, sm
"""
import sys
import time
from collections import Counter
from core import (dual, half_spinors, lorentz_split, multiple, mul, plus, su2,
                  su5, so10, tensor)


def lor(p, q):
    return tensor(su2(p), su2(q))


def sm_reps(charges):
    """(colour, weak)_y as weights (3*colour in Z^3, twice weak spin, 6y)."""
    t = [(2, -1, -1), (-1, 2, -1), (-1, -1, 2)]
    col = {"1": Counter({(0, 0, 0): 1}), "3": Counter(t)}
    col["6"] = Counter([tuple(x + y for x, y in zip(t[i], t[j])) for i in range(3) for j in range(i, 3)])
    col["8"] = mul(col["3"], dual(col["3"]))
    col["8"][(0, 0, 0)] -= 1
    out = {}
    for c, C in col.items():
        for d in (1, 2, 3, 4):
            for y in charges:
                if c in ("1", "8") and y < 0:
                    continue
                kind = "C" if (c in ("3", "6") or y) else ("R" if d % 2 else "H")
                out[f"({c},{d})_{y}/6"] = (tensor(tensor(C, su2(d)), Counter({(y,): 1})), kind)
    return out


def setup(name, charges=range(-6, 7)):
    if name == "su5":
        r = su5()
        reps = {k: (r[k], "C" if k in ("5", "10", "15") else "R") for k in r}
        ten = plus(r["5"], dual(r["5"]))
    elif name == "so10":
        r = so10()
        # the 16 is stored doubled by half_spinors, which matches weights 2*e_i of the 10
        reps = {"1": (r["1"], "R"), "10": (r["10"], "R"), "16": (r["16"], "C")}
        ten = r["10"]
    else:
        reps = sm_reps(charges)
        ten = plus(reps["(3,1)_-2/6"][0], reps["(1,2)_3/6"][0])
        ten = plus(ten, dual(ten))
    p, m = half_spinors(ten)
    return reps, plus(p, m, -1)


def blocks(reps, nmax):
    """Orthogonal building blocks with no zero weight (a zero weight kills S+ - S-),
    plus the neutral line, kept only through 'even number of zero weights' below."""
    out = []
    for p in range(1, nmax + 1):
        for q in range(1, nmax // p + 1):
            for name, (W, kind) in reps.items():
                ch = tensor(lor(p, q), W)
                if kind == "C":
                    ch = plus(ch, dual(ch))
                elif (kind == "R") != ((p + q) % 2 == 0):
                    ch = Counter({w: 2 * m for w, m in ch.items()})
                n = sum(ch.values())
                if n <= nmax and not any(all(x == 0 for x in w) for w in ch):
                    out.append((n, f"({p},{q})x{name}", ch))
    return sorted(out, key=lambda t: (t[0], t[1]))


def sums(bl, nmax, start=0, used=0, acc=()):
    if acc and used % 4 == 2:
        yield used, acc
    for i in range(start, len(bl)):
        if used + bl[i][0] > nmax:
            break
        yield from sums(bl, nmax, i, used + bl[i][0], acc + (i,))


def excess(V):
    p, m = half_spinors(V)
    D = plus(p, m, -1)          # equals S+ minus its dual when n = 2 mod 4
    assert m == dual(p)
    return Counter({(w[0] // 2, w[1] // 2) + w[2:]: c for w, c in D.items()})


def classify(D, fam):
    """Net left-handed families, and the list of other unpaired Lorentz types."""
    L = lorentz_split(D)
    X, Y = L.pop((1, 0), Counter()), L.pop((0, 1), Counter())
    return multiple(X, fam), multiple(Y, fam), sorted(L), X, Y


def swap_symmetric(label):
    """A real embedding treats the two Lorentz halves alike (K blocks here are self-dual)."""
    parts = label.split(" + ")
    flip = sorted("({1},{0})".format(*x[1:x.index(")")].split(",")) + x[x.index(")") + 1:] for x in parts)
    return flip == sorted(parts)


def planted(fam):
    """Three families put in by hand must be flagged as a clean N = 3."""
    chi = plus(tensor(lor(2, 1), Counter({k: 3 * m for k, m in fam.items()})),
               tensor(lor(1, 2), Counter({k: -3 * m for k, m in fam.items()})))
    N, M, rest, _, _ = classify(chi, fam)
    return N == 3 and M == -3 and rest == []


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    K, nmax = sys.argv[1], int(sys.argv[2])
    charges = [int(x) for x in sys.argv[3].split(",")] if len(sys.argv) > 3 else range(-6, 7)
    reps, fam = setup(K, charges)
    assert planted(fam), "planted failure missed"
    bl = blocks(reps, nmax)
    t0, count, chiral = time.time(), Counter(), Counter()
    clean, dirty = [], []
    for n, idx in sums(bl, nmax):
        V = Counter()
        for i in idx:
            V.update(bl[i][2])
        count[n] += 1
        D = excess(V)
        if not D:
            continue
        chiral[n] += 1
        N, M, rest, X, Y = classify(D, fam)
        if N or M:
            (clean if not rest else dirty).append((n, N, M, " + ".join(bl[i][1] for i in idx), rest))
    print(f"K={K} n<={nmax}: planted failure caught; {len(bl)} blocks")
    print("  embeddings tested by n:", dict(sorted(count.items())))
    print("  with any unpaired piece:", dict(sorted(chiral.items())))
    print("  CLEAN (only spin-1/2 unpaired):")
    for r in clean:
        print("   ", r[:4])
    print("  DIRTY (families plus other unpaired spins):", len(dirty))
    real = [r for r in dirty if r[1] and swap_symmetric(r[3])]
    print("  of these, allowed in some real SO(p,q):", len(real))
    print("  (N counts spin (1/2,0) only. If M = +N the (0,1/2) part cancels it and the true net number is zero.)")
    for r in real:
        print("    n=%d N=%d M=%d  %s" % r[:4])
    print(f"  {time.time()-t0:.1f} s")


if __name__ == "__main__":
    main()
