"""Exact rational rank witness for all-scalar projections on six-point R-invariant
linear (2,0) Ward solutions; uses D359's exterior fixture and quotient basis.
No assumption about local supervertex classification. Runs in scratch or repo."""
from itertools import product, combinations, combinations_with_replacement
from fractions import Fraction as F
from functools import lru_cache
import sys
from pathlib import Path
root=Path.cwd()
for p in (root/'physics-audit/explorations/five-track-audit/g49-subleading/d359', root/'explorations/five-track-audit/g49-subleading/d359', Path(__file__).resolve().parent.parent/'d359'):
    if (p/'check_m5_six_contact.py').is_file():
        sys.path.insert(0,str(p));break
from check_m5_six_contact import fixture,add,mul,scale,shift,s
seed=4420
L,P,N,eta,Q,z=fixture(seed)
D=s.Matrix(4,8,lambda A,j:(1 if N[j]%2 else -1)*L[A,N[j]^1])
ns=D.nullspace();assert len(ns)==4
forms=[{1<<orig:F(vec[k]) for k,orig in enumerate(N) if vec[k]} for vec in ns]
forms_q=[{1<<k:F(vec[k]) for k in range(8) if vec[k]} for vec in ns]
two_q=[mul(forms_q[i],forms_q[j]) for i,j in combinations(range(4),2)]
DQ={0:F(1)}
for A in range(4):DQ=mul(DQ,{1<<a:F(L[A,a]) for a in range(12) if L[A,a]})
basis=[mul(DQ,mul(forms[i],forms[j])) for i,j in combinations(range(4),2)]
cols=list(combinations_with_replacement(range(6),2))
sbasis=[add(mul(two_q[i],shift(two_q[j],8)),mul(two_q[j],shift(two_q[i],8))) if i!=j else mul(two_q[i],shift(two_q[j],8)) for i,j in cols]
R=[add(*z),shift(add(*z),8),add(*[add(mul(eta[2*i],shift(eta[2*i+1],8)),scale(mul(eta[2*i+1],shift(eta[2*i],8)),-1)) for i in range(6)])]
p=1000000007
piv={}; chosen=[]
def fp(x):x=F(x);return x.numerator*pow(x.denominator,-1,p)%p
def insert(row,label):
    w=[fp(x) for x in row]
    for i,b in sorted(piv.items()):
        if w[i]:w=[(x-w[i]*y)%p for x,y in zip(w,b)]
    if any(w):
        j=next(i for i,x in enumerate(w) if x)
        inv=pow(w[j],-1,p)
        piv[j]=[(x*inv)%p for x in w];chosen.append((label,row))
for k,r in enumerate(R):
    pp=[mul(r,b) for b in sbasis]
    for mask in sorted(set().union(*pp)):
        insert([a.get(mask,F(0)) for a in pp],(k,mask))
Rrank=len(piv);assert Rrank==7
# Per-leg scalar state polynomial, fixed local order (a,b,c,d) with a,b in R1.
# 0=1, 1=ab, 2=cd, 3=ad-bc, 4=abcd.
opt=[[(0,0,1)],[(3,0,1)],[(0,3,1)],[(1,2,1),(2,1,-1)],[(3,3,1)]]
@lru_cache(None)
def coef(a):return [poly.get(a,F(0)) for poly in basis]
def scalarrow(states):
    row=[F(0)]*len(cols)
    for ls in product(*(opt[k] for k in states)):
        A=B=0;weight=1;btotal=0;atotal=0
        for i,(a,b,w) in enumerate(ls):
            # Rearrange legwise (R1_i,R2_i) into (all R1,all R2),
            # giving crossing sign for each earlier R2 vs later R1.
            weight*=w*(-1)**(btotal*a.bit_count())
            btotal+=b.bit_count(); atotal+=a.bit_count()
            A|=a<<(2*i); B|=b<<(2*i)
        if atotal!=6 or btotal!=6:continue
        r=coef(A);t=coef(B)
        for k,(i,j) in enumerate(cols):row[k]+=weight*(r[i]*t[j]+(r[j]*t[i] if i!=j else 0))
    return row
# Test all 5^6; stop only at full rank.
for states in product(range(5),repeat=6):
    if sum([0,2,2,2,4][k] for k in states)!=12:continue
    insert(scalarrow(states),states)
    if len(piv)==21:break
print('R constraint rank',Rrank,'combined scalar rank',len(piv),'scalar pivots', [lab for lab,_ in chosen[Rrank:]])
assert len(piv)==21
det=s.Matrix([x for _,x in chosen]).det(method='domain-ge')
assert det!=0
print('Exact rational nonzero minor:',det)
