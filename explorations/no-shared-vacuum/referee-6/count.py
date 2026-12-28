"""Power counting for closed 8-step walks with repeated points, every case.

Each of the 4140 ways of making points of a closed 8-step walk coincide gives a graph.
Bounds used (R = link length, mass of one link O(1)):
  sup of a link weight            R^-(D-2)       (a loop or Q-link is no bigger)
  closed k-step cycle through 0   R^-D * R^((8-k)/3)   for 2 <= k <= 8
  tree link, integrated           O(1)
  root point, integrated          R^D
Every spanning choice (tree, one cycle, or two cycles sharing one point) gives a bound.
We print the worst exponent over all graphs of the best bound. Negative means it vanishes.
"""
from fractions import Fraction as Fr
from itertools import combinations
import networkx as nx

def partitions(n):
    def rec(i, lab, m):
        if i == n: yield tuple(lab); return
        for c in range(m + 1):
            yield from rec(i + 1, lab + [c], max(m, c + 1))
    yield from rec(0, [], 0)

def best(lab, D):
    n = len(lab); G = nx.Graph(); G.add_nodes_from(set(lab))
    G.add_edges_from((lab[i], lab[(i+1) % n]) for i in range(n) if lab[i] != lab[(i+1) % n])
    v = G.number_of_nodes(); s = D - 2; m = lambda k: Fr(8 - k, 3)
    out = [Fr(D) - s * (n - (v - 1))]                      # tree + spare links
    cyc = [frozenset(c) for c in nx.simple_cycles(G)]
    for c in cyc: out.append(m(len(c)) - s * (n - v))       # one cycle + trees + spares
    for c, d in combinations(cyc, 2):                      # two cycles sharing <=1 point
        if len(c & d) <= 1: out.append(-Fr(D) + m(len(c)) + m(len(d)) - s * (n - v - 1))
    return min(out), v

for D in range(3, 13):
    w = {}
    for lab in partitions(8):
        if len(set(lab)) == 8: continue
        e, v = best(lab, D)
        if v not in w or e > w[v]: w[v] = e
    print("D =", D, " worst exponent", max(w.values()), "  by number of distinct points",
          {v: str(w[v]) for v in sorted(w, reverse=True)})
