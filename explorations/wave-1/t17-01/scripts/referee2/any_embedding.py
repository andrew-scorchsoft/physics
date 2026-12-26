"""Referee 2, section 8: drop the assumption that C sits inside the standard Spin(k).

List every simple subalgebra C of so(18) that is asymptotically free with one half-spinor of Spin(18)
(all light): this needs (11/3) c > (2/3) 32 j. Then count the C-singlets in the half-spinor.
"""
from collections import Counter
from fractions import Fraction as Q
from hidden_force import subalgebras, spinors

n = 0
for g, names, V in subalgebras(18):
    n += 1
    j, c = g.index(V), g.index(Counter(g.lab.values()))
    if Q(11, 3) * c > Q(2, 3) * 32 * j:
        sp, sm = spinors(V, g.r)
        # a singlet needs a zero weight, so no zero weight means no singlet
        z = sp[(0,) * g.r] + sm[(0,) * g.r]
        print(g.name, names, "vector zeros", V[(0,) * g.r], "j", j, "c", c,
              "singlets in S+ and S-:", (g.singlets(sp), g.singlets(sm)) if z else (0, 0))
print(n, "simple subalgebras of so(18) checked")
