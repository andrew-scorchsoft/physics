"""Rank-three matter of SL(n,C) when V has only half-integer spin (NUMERICAL survey, exact algebra).

V = (2,1)A + (1,2)B.  Basis: V, the three rank-three symmetry types, and the products
L2 or S2 with V*, W = V-bar or W*.  Solves "unpaired part = one clean family" together
with cubic cancellation, over the fractions.  A coefficient 1/3584 was read as families coming in
multiples of at least 3584. FALSE: an exact set has 512 (joining-up/one-group/scripts/check_512.py).   Run:  python rank3.py     (about 5 seconds)
"""
from fractions import Fraction as F
from core import *


def psi3(x): return {tuple(3*i for i in k):v for k,v in x.items()}
def third(x,m): 
    assert all(v%m==0 for v in x.values()); return {k:v//m for k,v in x.items()}
def test(name,V):
    n=dim(V); W=conj(V); Vd=dual(V); Wd=dual(W)
    p1=V;p2=adams(V);p3=psi3(V)
    p111=mul(mul(V,V),V); p21=mul(p2,V)
    L3=third(add(p111,scale(-3,p21),scale(2,p3)),6); S3=third(add(p111,scale(3,p21),scale(2,p3)),6)
    M=third(sub(p111,p3),3); L2=alt2(V); S2=sym2(V)
    B=[('V',V,1),('L3',L3,F((n-3)*(n-6),2)),('S3',S3,F((n+3)*(n+6),2)),('M',M,n*n-9),
     ('L2V*',mul(L2,Vd),(n-4)*n-F(n*(n-1),2)),('S2V*',mul(S2,Vd),(n+4)*n-F(n*(n+1),2)),
     ('L2W',mul(L2,W),(n-4)*n+F(n*(n-1),2)),('S2W',mul(S2,W),(n+4)*n+F(n*(n+1),2)),
     ('L2W*',mul(L2,Wd),(n-4)*n-F(n*(n-1),2)),('S2W*',mul(S2,Wd),(n+4)*n-F(n*(n+1),2))]
    D=[excess(real(b[1])) for b in B]+[scale(-1,CLEAN)]
    keys=set().union(*D); rows=[[F(d.get(k,0)) for d in D] for k in keys]
    rows=[list(r) for r in set(map(tuple,rows)) if any(r)]+[[F(b[2]) for b in B]+[F(0)]]
    r=0;piv=[]
    m=len(D)
    for c in range(m):
        p=next((i for i in range(r,len(rows)) if rows[i][c]),None)
        if p is None: continue
        rows[r],rows[p]=rows[p],rows[r]; q=rows[r][c]; rows[r]=[x/q for x in rows[r]]
        for i in range(len(rows)):
            if i!=r and rows[i][c]:
                f=rows[i][c]; rows[i]=[x-f*y for x,y in zip(rows[i],rows[r])]
        piv.append(c); r+=1
    free=[c for c in range(m) if c not in piv]
    if m - 1 not in free:
        print(f'{name}: n = {n}, no families possible')
        return
    sol = {B[c][0]: -rows[i][m - 1] for i, c in enumerate(piv) if rows[i][m - 1]}
    note = '' if free == [m - 1] else ' (one of many solutions)'
    print(f'{name}: n = {n}, per family ' + ', '.join(f'{a} {b}' for a, b in sol.items()) + note)
N1=k('1',1,0); F16=add(FAMILY,N1)

N1 = k('1', 1, 0)
F16, F5 = add(FAMILY, N1), add(k('3', 1, -2), k('1', 2, 3))
F10 = add(k('3', 2, 1), k('3b', 1, -4), k('1', 1, 6))
P4, DW = add(k('3', 1, 1), k('1', 1, -3)), k('1', 2, 0)
R2 = add(k('1', 1, 3), k('1', 1, -3))
PSL, PSR = mul(P4, DW), mul(dual(P4), R2)
for name, A, B_ in [
        ('A = 16', F16, {}), ('A = 15', FAMILY, {}), ('A = 16, B = 1', F16, N1),
        ('A = 16, B = 1 + 1', F16, scale(2, N1)), ('A = 16 + 1', add(F16, N1), {}),
        ('A = 16 + 16', scale(2, F16), {}), ('A = 16 + 16 + 16', scale(3, F16), {}),
        ('A = (4,2,1)', PSL, {}), ('A = (4,2,1) + (4bar,1,2)', add(PSL, PSR), {}),
        ('A = (4,2,1), B = (1,1,2)', PSL, R2), ('A = 5', F5, {}), ('A = 5 + 1', add(F5, N1), {}),
        ('A = 10', F10, {}), ('A = 10, B = 5', F10, F5), ('A = 10, B = 5bar', F10, dual(F5))]:
    test(name, add(mul(LA, A), mul(LB, B_)))
