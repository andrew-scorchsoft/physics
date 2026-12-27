"""Superbalanced (3,3,1;1): solve the superbalance conditions, then stars and the linear programme."""
import numpy as np
from itertools import combinations
from common import *
from rcm_lp import solve, group_perms

import sympy as sp
# groups 0=A(3) 1=B(3) 2=c(1) alpha type; 3=d(1) beta type.  Unknown chi for 7 classes of unions
U = [(0,), (1,), (2,), (3,), (0, 1), (0, 2), (0, 3)]
sy = sp.symbols('x0:7')
base, gs = conj([3, 3, 1], [1], {})
eqs = []
for i, j in combinations(range(4), 2):
    e = pair_sum(base, gs[i][0], gs[j][0])
    e = sp.Integer(int(e)) - sum(s for s, u in zip(sy, U) if (i in u) != (j in u))
    eqs.append(e)
sol = sp.solve(eqs, sy, dict=True)[0]
print('superbalanced extra terms chi (free: %s):' % sy[-1], [(u, sp.expand(sol.get(s, s))) for s, u in zip(sy, U)])


def D(x6):
    chi = {u: F(str(sp.sympify(sol.get(s, s)).subs(sy[-1], sp.Rational(str(x6))))) for s, u in zip(sy, U)}
    I, g = conj([3, 3, 1], [1], chi)
    assert superbalanced(I)
    return I, chi


from blind_star import necklaces
I0, _ = D(0); I1, _ = D(1)
lo, hi, al, ah = None, None, None, None
W = list(necklaces(3, 3))
for wa in W:
    for wb in W:
        for c in range(5):
            for d in range(5):
                w = dict(zip(gs[0], wa)); w.update(zip(gs[1], wb)); w[gs[2][0]] = c; w[gs[3][0]] = d
                a = star(I0, w); s = star(I1, w) - a
                if s == 0: assert a >= 0, (w, a)
                elif s > 0 and (lo is None or -a / s > lo): lo, al = -a / s, (wa, wb, c, d)
                elif s < 0 and (hi is None or -a / s < hi): hi, ah = -a / s, (wa, wb, c, d)
print('stars (group weights to 3, singles to 4) allow chi^{Ad} in', lo, al, hi, ah)
for x in range(-2, 4):
    print(x, D(x)[1])
perms = group_perms(gs, swap=[(0, 1)])
for x in (F(-1), F(0), F(1, 2), F(1), F(5, 4), F(3, 2), F(2)):
    I, chi = D(x)
    print('chi_Ad =', x)
    solve(I, perms)
