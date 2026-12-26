"""Events within r steps (links followed either way) in M_n, exact breadth-first count."""
import sys, time
from grids import *
def balls(e, n, r, cap=1_500_000):
    seen, fr, out = {e}, [e], [1]
    for _ in range(r):
        new = []
        for p in fr:
            for q in neighbours(p, n):
                if q not in seen: seen.add(q); new.append(q)
        fr = new; out.append(len(seen))
        if len(seen) > cap: break
    return out
O = ((), (0, 0, 0, 0)); P = ((), (0, 0, 0, 2))
t = time.time()
for name, e in (("O", O), ("event on one grid only", P)):
    for n in range(0, 7):
        cap = 60_000
        b = balls(e, n, 9, cap)
        print(f"start {name:23s} n={n} grids={ngrids(n):6d} valence(start)={14*len(copies(*e,n)):7d}  ball sizes {b}", flush=True)
print(round(time.time() - t), "s")
