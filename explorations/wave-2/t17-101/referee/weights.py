"""Referee code, written before opening PROOF.md.  Characters as weight multisets.
Weight = (2*m_left, 2*m_right, SU3 T3-type a, SU3 b, SU2 2*T3, 6Y).  No library, no author's code."""
from collections import Counter
from itertools import product
def add(*cs):
    r=Counter()
    for c in cs:
        for k,v in c.items(): r[k]+=v
    return Counter({k:v for k,v in r.items() if v})
def scale(c,n): return Counter({k:n*v for k,v in c.items() if n*v})
def mul(a,b):
    r=Counter()
    for (k,v),(l,w) in product(a.items(),b.items()): r[tuple(x+y for x,y in zip(k,l))]+=v*w
    return Counter({k:v for k,v in r.items() if v})
def dual(c): return Counter({tuple(-x for x in k):v for k,v in c.items()})
def bar(c):  # complex conjugate rep: swap the two Lorentz spins, K compact so its weights flip
    return Counter({(k[1],k[0])+tuple(-x for x in k[2:]):v for k,v in c.items()})
def psi2(c): return Counter({tuple(2*x for x in k):v for k,v in c.items()})
def half(c):
    assert all(v%2==0 for v in c.values()); return Counter({k:v//2 for k,v in c.items() if v})
def L2(c): return half(add(mul(c,c),scale(psi2(c),-1)))
def S2(c): return half(add(mul(c,c),psi2(c)))
def dim(c): return sum(c.values())
def lor(j1,j2,R): return mul(Counter({(m,n,0,0,0,0):1 for m in range(-j1,j1+1,2) for n in range(-j2,j2+1,2)}),R)
def K(c3,c2,y6):
    T={1:[(0,0)],3:[(1,0),(-1,1),(0,-1)],-3:[(-1,0),(1,-1),(0,1)]}[c3]
    D={1:[0],2:[1,-1]}[c2]
    return Counter({(0,0)+t+(d,y6):1 for t in T for d in D})
one=K(1,1,0)
fam16=add(K(3,2,1),K(-3,1,-4),K(-3,1,2),K(1,2,-3),K(1,1,6),one)
def unpaired(U):
    """U complex multiplet content; real rep W has W_C=U+bar U.  Return W_C - W_C^*."""
    W=add(U,bar(U)); return add(W,scale(dual(W),-1))
F=unpaired(lor(1,0,fam16))
def families(U):
    d=unpaired(U)
    if not d: return 0
    k=next(iter(F)); n=d[k]/F[k]
    return int(n) if n==int(n) and d==scale(F,int(n)) else None
