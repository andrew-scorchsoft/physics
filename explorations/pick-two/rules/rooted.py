"""How often do the causal graphs match only by moving shared events around?
Looks at random rules that stop, so every history is listed and the answer is exact."""
import random, time
from itertools import combinations
import networkx as nx
from hyper import System, all_complete, classes, same_over, random_system

rng, t0 = random.Random(11), time.time()
n = agree = moved = rigid = 0
ex = None
while time.time() - t0 < 240:
    rules, init = random_system(rng)
    if len(rules[0][0]) < 2:
        continue
    S = System(rules, init)
    h, _, ok = S.run(rng, max_events=12)
    if not ok or len(h) < 2:
        continue
    H = all_complete(S, limit=1500, max_events=14)
    if H is None or len(H) < 2 or len(H) > 60:
        continue
    n += 1
    if len(classes(S, H, True)) > 1:
        continue
    agree += 1
    bad = [(a, b) for a, b in combinations(sorted(H, key=sorted), 2)
           if a & b and not same_over(S.graph(a), S.graph(b), a & b)]
    if bad:
        moved += 1
        for a, b in bad:
            g = S.graph(a & b)
            if sum(1 for _ in nx.isomorphism.DiGraphMatcher(g, g).isomorphisms_iter()) == 1:
                rigid += 1
                ex = ex or (rules, init, sorted(S.graph(a).edges), sorted(S.graph(b).edges), sorted(a & b))
                break
print(f"systems with 2-60 complete histories: {n}; same causal graph in all: {agree}; "
      f"of those, not the same once shared events are held fixed: {moved}; "
      f"of those, with a shared past that has no symmetry: {rigid}")
print("example:", ex)
