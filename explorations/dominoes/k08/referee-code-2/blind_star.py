"""Largest chi^C allowed by star graphs, weights up to a cap, for balanced (alpha,1;beta), purifier in B."""
import sys
from itertools import combinations_with_replacement as cwr, product
from common import *


def necklaces(n, m):
    """weights on a cyclic group up to rotation/reflection (all of them, crude)."""
    seen = set()
    for w in product(range(m + 1), repeat=n):
        orb = [tuple(w[(s + e * i) % n] for i in range(n)) for s in range(n) for e in (1, -1)]
        r = min(orb)
        if r not in seen:
            seen.add(r)
            yield r


def thr(al, be, ma, mb, mc):
    I0, gs = balanced_B(al, be, 0)
    I1, _ = balanced_B(al, be, 1)
    best, arg = None, None
    for wa in necklaces(al, ma):
        for wc in necklaces(be, mc):
            for b in range(mb + 1):
                w = dict(zip(gs[0], wa)); w[gs[1][0]] = b; w.update(zip(gs[2], wc))
                d0 = star(I0, w); sl = d0 - star(I1, w)  # D(x)=d0-x*sl
                assert sl >= 0
                if sl == 0:
                    assert d0 >= 0, w
                    continue
                x = d0 / sl
                if best is None or x < best:
                    best, arg = x, (wa, b, wc)
    return best, arg


if __name__ == "__main__":
    for al, be, ma, mb, mc in [(3, 1, 4, 4, 4), (3, 3, 3, 4, 3), (5, 1, 3, 4, 3), (3, 5, 3, 3, 2), (5, 3, 3, 3, 2), (7, 3, 2, 3, 1), (3, 7, 4, 3, 1), (5, 5, 3, 3, 1),(1,3,3,3,3),(1,5,3,3,2)]:
        print((al, be), 'star bound chi^C <=', *thr(al, be, ma, mb, mc), 'guess (a+b)/(b+1)=', F(al + be, be + 1), flush=True)
