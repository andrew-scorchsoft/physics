"""Step 2: independent check of the general rule's proof in REPORT.md.
(i) the coefficient table, symbolically in m and n; (ii) rows 1-8 built from the source's definitions, set by set;
(iii) the star; (iv) U1 at t=0 as three superbalanced (3,1;1)."""
import sympy as sp
from common import *

m, n = sp.symbols('m n', positive=True)
al, be, r = 2*m+1, 2*n+1, m/(n+1)
S = lambda s: sp.Symbol('p' + s)
mp, mm, pp, pm, zp, zm, Ap, mC, pC, m0, p0, zC, A0, AC = [S(x) for x in '-+ -- ++ +- 0+ 0- A+ -C +C -0 +0 0C A0 AC'.split()]
rows = [(1, (m+1)*be*(mp-mm) - m*be*(pp-pm) - zC),
        (r, (n+1)*mp + n*zp - n*mm - (n+1)*zm - mC),
        (r, (n+1)*pp + n*zp - n*pm - (n+1)*zm - pC),
        (2*n*r, n*(mp+pp) + Ap - n*(mm+pm) - zm - AC),
        (r, A0 + mC + pC - m0 - p0 - zC - AC),
        (2*n*r, A0 + mp + pp - m0 - p0 - zp - Ap),
        (be*r, m0 + zm - mm), (be*r, p0 + zm - pm)]
chi = (al+be)/(be+1)
target = al*be*(mp-mm) + (al-chi)*A0 - (al-chi)*AC - chi*zC
print('symbolic: sum of rows - target =', sp.simplify(sp.expand(sum(w*e for w, e in rows) - target)))


def toric(I, Pb, Qb, w):
    """w*(sum S(P+Q-) - S(P-Q-) - S(P)); Pb, Qb cyclic lists of blocks (lists of parties)."""
    fl = lambda L: [x for y in L for x in y]
    a, b = len(Pb), len(Qb)
    for i in range(a):
        for j in range(b):
            q = fl(run(Qb, j, (b-1)//2))
            I.add(fl(run(Pb, i, (a+1)//2)) + q, w)
            I.add(fl(run(Pb, i, (a-1)//2)) + q, -w)
    I.add(fl(Pb), -w)


def mmi(I, x, y, z, w):
    for s in (x+y, x+z, y+z): I.add(s, w)
    for s in (x, y, z, x+y+z): I.add(s, -w)


def summed(A_, B_):
    chi = F(A_+B_, B_+1)
    T, gs = balanced_B(A_, B_, chi)
    a, b, c = gs[0], gs[1], gs[2]
    I = Ineq(T.P); M, N = (A_-1)//2, (B_-1)//2; R = F(M, N+1)
    for k in range(A_):
        toric(I, [[x] for x in c], [[x] + (b if i == k else []) for i, x in enumerate(a)], F(1, A_))
    if M:
        for i in range(A_):
            x = run(a, i, M); y = [q for q in a if q not in x]
            for j in range(B_):
                w = F(1, A_*B_)
                def on(d): return [[q] + d.get(l, []) for l, q in enumerate(c)]
                toric(I, on({j: x}), [[]], w*R); toric(I, on({j: y}), [[]], w*R)
                if N: toric(I, on({j: x, (j+N) % B_: y}), [[]], 2*N*R*w)
                mmi(I, x, y, c, R*w)
                cp, cm = run(c, j, N+1), run(c, j, N)
                mmi(I, x, y, cp, 2*N*R*w)
                for z in (x, y):
                    I.add(z, B_*R*w); I.add(cm, B_*R*w); I.add(z+cm, -B_*R*w)
    return dict(I.c) == dict(T.c), T, gs, chi


for A_ in range(1, 12, 2):
    for B_ in range(1, 10, 2):
        if A_*B_ > 70: continue
        ok, T, gs, chi = summed(A_, B_)
        w = {x: 0 for x in T.P}; w[gs[0][0]] = (B_+1)//2; w[gs[1][0]] = (B_-1)//2
        for x in gs[2]: w[x] = 1
        e = F(1, 5); up = balanced_B(A_, B_, chi+e)[0]
        assert ok and star(T, w) == 0 and star(up, w) == -e*(B_+1), (A_, B_)
print('explicit identity and star formula hold for all odd (alpha,beta) tried (alpha<=11, beta<=9, product<=70)')

# superbalanced (3,3,1;1), t=0, equals three superbalanced (3,1;1) with a_i, b_{i+s} merged; same for (al,al,1;1)
for A_ in (3, 5, 7):
    k = (A_-1)//2
    D0, gs = conj([A_, A_, 1], [1], {(2,): k*A_, (3,): (k+1)*A_, (0, 1): -k*A_})
    assert superbalanced(D0)
    I = Ineq(D0.P)
    for s in range(A_):
        E = [[gs[0][i], gs[1][(i+s) % A_]] for i in range(A_)]
        fl = lambda L: [x for y in L for x in y]
        for i in range(A_):
            I.add(fl(run(E, i, k+1)) + gs[2], 1); I.add(fl(run(E, i, k)), -1)
        I.add(fl(E), k); I.add(gs[2], -k); I.add(fl(E) + gs[2], -(k+1))
    print((A_, A_, 1, 1), 't=0 member = alpha copies of superbalanced (alpha,1;1):', dict(I.c) == dict(D0.c))
