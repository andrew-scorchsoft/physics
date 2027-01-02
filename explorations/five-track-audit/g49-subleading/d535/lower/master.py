#!/usr/bin/env python3
"""Exact master correlator for the D535 lower disk.

One literal-order formula.  Every term of every state is evaluated as

  < B_k1 B_k2 ... O_1 O_2 ... O_n >

with the operators in the order in which they are typed.  The only inputs are
b(z)c(0)~1/z, eta(z)xi(0)~1/z, the phi/spin powers of CONVENTIONS.md, and the PCO.
Koszul signs are counted, not chosen.  mu sits at infinity (factor r^0 in total).

Exact arithmetic: nilpotent ring over Q.  e^{2phi} branch:
  -1/4 (d_a + 2 d_A) eta(A) e^{2phi}(a) b(a)|_{A=a}
is obtained as the e-coefficient at a -> a+e, A -> a+2e, e^2=0, times -1/4.
"""
from fractions import Fraction as Fr
from itertools import product

NB = 4                      # nilpotents: 0,1 PCO splits; 2 derivative; 3 spare PCO split
DIM = 1 << NB
class N:
    __slots__ = ('v',)
    def __init__(s, v): s.v = v
    @staticmethod
    def c(x): return x if isinstance(x, N) else N({0: x} if x else {})
    def __add__(s, o):
        o = N.c(o); r = dict(s.v)
        for k, x in o.v.items(): r[k] = r.get(k, 0) + x
        return N(r)
    __radd__ = __add__
    def __neg__(s): return N({k: -x for k, x in s.v.items()})
    def __sub__(s, o): return s + (-N.c(o))
    def __rsub__(s, o): return N.c(o) - s
    def __mul__(s, o):
        o = N.c(o); r = {}
        for k, x in s.v.items():
            for l, y in o.v.items():
                if not k & l: r[k | l] = r.get(k | l, 0) + x * y
        return N(r)
    __rmul__ = __mul__
    def inv(s):
        b = s.v.get(0, 0); assert b != 0
        n = N({k: -x / b for k, x in s.v.items() if k}); t = N({0: Fr(1)}); tot = t
        for _ in range(NB):
            t = t * n; tot = tot + t
        return tot * (1 / b)
    def __truediv__(s, o): return s * N.c(o).inv()
    def __rtruediv__(s, o): return N.c(o) * s.inv()
    def __pow__(s, n):
        if n < 0: return s.inv() ** (-n)
        r = N({0: Fr(1)})
        for _ in range(n): r = r * s
        return r
    def body(s): return s.v.get(0, 0)
def eps(i, coef=1): return N({1 << i: Fr(coef)})

def det(M):
    """Laplace expansion with memo: no pivots, so nilpotent entries are harmless."""
    n = len(M); memo = {}
    def d(i, cols):
        if i == n: return N({0: Fr(1)})
        if cols in memo: return memo[cols]
        tot = N({}); s = 1
        for j in range(n):
            if cols >> j & 1:
                e = N.c(M[i][j])
                if any(e.v.values()): tot = tot + e * d(i + 1, cols & ~(1 << j)) * s
                s = -s
        memo[cols] = tot; return tot
    return d(0, (1 << n) - 1)

def correlator(ops):
    """ops: literal list. entries
    ('B',{ctag:vel}) ('b',pos) ('c',pos,tag) ('dc0',) ('cinf',)
    ('eta',pos) ('dxi',pos) ('Xi',u,y)  ('J',z) ('O',x) ('M',)  ('e',q,pos,label) ('G',pos)
    Parities: everything odd except 'e' and the matter supercurrent pair (treated as even e^phi G)."""
    order = {'B': 0, 'b': 0, 'c': 1, 'dc0': 1, 'cinf': 1, 'eta': 2, 'dxi': 3, 'Xi': 3, 'J': 4, 'O': 5, 'M': 6}
    odd = [(order[o[0]], i, o) for i, o in enumerate(ops) if o[0] in order]
    sgn = 1
    for i in range(len(odd)):
        for j in range(i + 1, len(odd)):
            if odd[i][0] > odd[j][0]: sgn = -sgn
    bs = [o for k, _, o in odd if k == 0]; cs = [o for k, _, o in odd if k == 1]
    et = [o for k, _, o in odd if k == 2]; xs = [o for k, _, o in odd if k == 3]
    if len(cs) - len(bs) != 3 or len(et) != len(xs): return N({})
    eb = lambda m: -1 if (m * (m - 1) // 2) % 2 else 1
    M = []
    for o in bs:
        row = []
        for c in cs:
            if o[0] == 'B':
                row.append(o[1].get('dc0' if c[0] == 'dc0' else ('cinf' if c[0] == 'cinf' else c[2]), 0))
            elif c[0] == 'dc0': row.append(1 / (N.c(o[1]) ** 2))
            elif c[0] == 'cinf': row.append(0)
            else: row.append(1 / (N.c(o[1]) - c[1]))
        M.append(row)
    for k in range(3):
        M.append([(N({0: Fr(1)}) if k == 0 else N.c(c[1]) ** k) if c[0] == 'c'
                  else (1 if k == 1 else 0) if c[0] == 'dc0' else (1 if k == 2 else 0) for c in cs])
    bc = det(M) * eb(len(bs))
    H = []
    for o in et:
        row = []
        for x in xs:
            if x[0] == 'dxi': row.append(1 / (N.c(o[1]) - x[1]) ** 2)
            else: row.append(1 / (N.c(o[1]) - x[1]) - 1 / (N.c(o[1]) - x[2]))
        H.append(row)
    ex = det(H) * eb(len(et))
    # phi/spin: one fixed rational function; reorderings of odd factors only give Koszul signs.
    z = [o[1] for o in ops if o[0] == 'J'][0]; x = [o[1] for o in ops if o[0] == 'O'][0]
    es = [(o[1], N.c(o[2])) for o in ops if o[0] == 'e']
    if sum(q for q, _ in es) + sum(1 for o in ops if o[0] == 'G') - 2 != -2: return N({})
    R = 1 / (N.c(z) - x)
    for q, p in es:
        if q == 2: R = R * (p - z) * (p - x) ** 2
        else: R = R / ((p - z) * (p - x) ** 2)
    for i in range(len(es)):
        for j in range(i + 1, len(es)):
            R = R * (es[i][1] - es[j][1]) ** (-es[i][0] * es[j][0])
    g = [N.c(o[1]) for o in ops if o[0] == 'G']
    if g:
        if len(g) != 2: return N({})
        a, p = g
        br = ((p - z) + (a - z)) * (a - x) * (p - x) * 4 + (p - z) * (a - x) ** 2 + (a - z) * (p - x) ** 2
        R = R * br / ((a - p) ** 4 * 4) * KM
        for q, s in es: R = R * (a - s) ** (-q) * (p - s) ** (-q)
    return bc * ex * R * sgn
KM = 1    # sign of the two-matter-PCO term; fixed (and tested) by closure in check_master.py

def pco(pos, tag, slot, branches=(2, 1, 0)):
    """list of (coef, ops, slot-used)"""
    out = []
    if 2 in branches:
        out.append((Fr(-1, 4), [('eta', N.c(pos) + eps(slot, 2)), ('e', 2, N.c(pos) + eps(slot)), ('b', N.c(pos) + eps(slot))], slot))
    if 0 in branches: out.append((Fr(1), [('c', pos, tag), ('dxi', pos)], None))
    if 1 in branches: out.append((Fr(1), [('G', pos)], None))
    return out
def one(*ops): return [(Fr(1), list(ops), None)]
def expect(Bs, factors):
    """literal product of factors (each a list of terms), B rows at the far left.  Returns {nil: val} reduced."""
    tot = N({})
    for combo in product(*factors):
        co = Fr(1); ops = [('B', b) for b in Bs]; slots = 0
        for c, o, s in combo:
            co *= c; ops += o
            if s is not None: slots |= 1 << s
        v = correlator(ops)
        # pick coefficient of every used PCO split nilpotent
        tot = tot + N({k & ~slots: w * co for k, w in v.v.items() if k & slots == slots})
    return tot
# external states
def D(): return one(('c', Fr(0), 'd'), ('dc0',), ('eta', Fr(0)))
def Yst(y, tag): return one(('c', y, tag), ('dxi', y), ('e', -2, y))
def V(z): return one(('c', z, 'z'), ('J', z))
def W(x): return one(('c', x, 'x'), ('O', x))
def JJ(z): return one(('J', z))
def OO(x): return one(('O', x))
def mu(): return one(('cinf',), ('M',))
def Xi(u, y): return one(('Xi', u, y))
