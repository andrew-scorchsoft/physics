"""Exact finite-range dressing at second order (D260, A-DRESS.md). Free lattice field, D space dimensions.
Rules G_a(x) = div E^a(x) + k q_a(x) + k^2 sum A^b_i(y) X^{ab}_i(x,y), with q_0 = energy, q_i = energy flux.
We build X from b_ab(x,y) = {q_a(x), q_b(y)} and check {G_a(x),G_b(y)} = 0 at order k^2 in exact arithmetic."""
from collections import defaultdict
from fractions import Fraction as F
import itertools

def run(D, m2=F(3)):
    O = (0,)*D; e = [tuple(int(i == j) for j in range(D)) for i in range(D)]
    ad = lambda x, y, s=1: tuple(a + s*b for a, b in zip(x, y))
    clean = lambda o: {k: v for k, v in o.items() if v}
    def add(o, p, c=1):
        for k, v in p.items(): o[k] = o.get(k, 0) + c*v
        return o
    def quad(l1, l2, c):                                      # product of two linear forms {(field,site):coef}
        o = {}
        for a, u in l1.items():
            for b, v in l2.items():
                k = tuple(sorted((a, b))); o[k] = o.get(k, 0) + c*u*v
        return o
    mv = lambda o, s: {tuple((f, ad(x, s)) for f, x in k): v for k, v in o.items()}
    f0, p0 = {('f', O): 1}, {('p', O): 1}
    grad = lambda i, s: {('f', ad(s, e[i])): 1, ('f', s): -1}
    q0 = add(quad(p0, p0, F(1, 2)), quad(f0, f0, m2/2))
    for i in range(D):
        add(q0, quad(grad(i, O), grad(i, O), F(1, 4))); mi = ad(O, e[i], -1); add(q0, quad(grad(i, mi), grad(i, mi), F(1, 4)))
    q = [q0] + [quad({('p', O): 1, ('p', e[i]): 1}, grad(i, O), F(-1, 2)) for i in range(D)]
    def pb(A, B):
        o = {}
        for (a1, a2), u in A.items():
            for (b1, b2), v in B.items():
                for a, a_ in ((a1, a2), (a2, a1)):
                    for b, b_ in ((b1, b2), (b2, b1)):
                        if a[1] == b[1] and a[0] != b[0]:
                            k = tuple(sorted((a_, b_))); o[k] = o.get(k, 0) + (u*v if a[0] == 'f' else -u*v)
        return clean(o)
    # A kernel is {(y, op)}: value of b(0,y); everything else follows by translation.
    box = [y for y in itertools.product(range(-3, 4), repeat=D) if sum(map(abs, y)) <= 4]
    def b(a, c): return {y: v for y in box if (v := pb(q[a], mv(q[c], y)))}
    def path(s):                                              # unit steps from 0 to s: (site, axis, sign), delta_s - delta_0
        x = O; out = []
        for i in range(D):
            while x[i] != s[i]:
                if s[i] > x[i]: out.append((x, i, 1)); x = ad(x, e[i])
                else: x = ad(x, e[i], -1); out.append((x, i, -1))
        return out
    # Convention: div_z W(z) = sum_i W_i(z) - W_i(z - e_i); delta_{z,s} - delta_{z,0} = -div_z of path indicator.
    def split(ker):
        U, V = defaultdict(dict), defaultdict(dict)           # U[i,y], V[i,y]: values at x = 0
        c = {}
        for y, op in ker.items():
            add(c, op)
            for x, i, s in path(y): add(V[i, x], op, -s)
        groups = defaultdict(lambda: defaultdict(F))          # c(0) = sum of translates; same shape must cancel
        for (a1, a2), v in clean(c).items(): groups[a1[0], a2[0], ad(a2[1], a1[1], -1)][a1[1]] += v
        for (t1, t2, r), sh in groups.items():
            assert sum(sh.values()) == 0, 'global charges do not commute: obstructed'
            mono = {((t1, O), (t2, r)): F(1)}
            for s, v in sh.items():                           # m(x+s) - m(x) = sum over path of forward differences
                for x, i, sg in path(s):                      # forward diff of w(z)=m(z+x): w(z+e)-w(z) = div of W(z)=w(z+e)
                    add(U[i, O], mv(mono, ad(x, e[i])), sg*v)
                    add(V[i, ad(O, e[i], -1)], mv(mono, x), sg*v)   # moves the delta_xy along with it
        return {k: clean(v) for k, v in U.items()}, {k: clean(v) for k, v in V.items()}
    n = D + 1; bk = {(a, c): b(a, c) for a in range(n) for c in range(n)}; sp = {k: split(v) for k, v in bk.items()}
    def X(a, c, i, y):                                        # X^{ac}_i(0,y)
        o = {}; add(o, sp[a, c][1].get((i, y), {}), F(-1, 2))
        add(o, mv(sp[c, a][0].get((i, ad(O, y, -1)), {}), y), F(1, 2)); return clean(o)
    bad = 0; reach = 0; size = 0
    big = [y for y in itertools.product(range(-5, 6), repeat=D) if sum(map(abs, y)) <= 6]
    for a in range(n):
        for c in range(n):
            for y in big:
                r = {}
                for i in range(D):                            # div_x X^{ca}(y,x) at x=0, minus div_y X^{ac}(0,y)
                    add(r, mv(X(c, a, i, ad(O, y, -1)), y)); add(r, mv(X(c, a, i, ad(ad(O, e[i], -1), y, -1)), y), -1)
                    add(r, X(a, c, i, y), -1); add(r, X(a, c, i, ad(y, e[i], -1)))
                    o = X(a, c, i, y)
                    if o: size += 1; reach = max(reach, *(max(map(abs, s)) for k in o for _, s in k), max(map(abs, y)))
                add(r, bk[a, c].get(y, {}), -1)
                bad += bool(clean(r))
    print(f'D={D}: {n} rules, brackets failing: {bad}; nonzero dressing blocks {size}; reach {reach} sites')
    return bad
assert all(run(D) == 0 for D in (1, 2, 3))
