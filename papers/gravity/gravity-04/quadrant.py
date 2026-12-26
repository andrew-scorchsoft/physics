"""Independent second check using polynomial substitution to a positive quadrant."""
from math import comb,lcm
from functools import lru_cache
import numpy as np
import all_k as src
from sympy import QQ
@lru_cache(None)
def trans(n,a,b,c,d):
    """Columns contain coefficients of (a+bx)^i(c+dx)^(n-i)."""
    M=np.zeros((n+1,n+1),dtype=object)
    M[:,0]=[comb(n,r)*c**(n-r)*d**r for r in range(n+1)]
    for i in range(n):
        last=0
        for j in range(n+1):
            # multiply previous column by (a+bx)/(c+dx) via power series
            val=a*M[j,i]+(b*M[j-1,i] if j else 0)-d*last
            last,rem=divmod(val,c)
            assert rem==0
            M[j,i+1]=last
    return M
def mobius(poly):
    den=lcm(*(int(c.denominator) for c in poly.values()))
    n,k=poly.degree(src.b),poly.degree(src.m)
    P=np.zeros((n+1,k+1),dtype=object)
    for (i,j),c in poly.items():P[i,j]=int(c.numerator)*(den//int(c.denominator))
    def box(a,L,r,H):
        # b=(a+(a+1)x)/(L(1+x)), m=35*(r+(r+1)y)/(H-r+(H-r-1)y)
        T=trans(n,a,a+1,L,L)@P@trans(k,35*r,35*(r+1),H-r,H-r-1).T
        if T.min()>=0:
            assert T[-1,0]>0 and T[-1,-1]>0 and T[0,-1]>0
            if a or r: assert T[0,0]>0
            return 1
        assert L*H<=2**20
        if 5*H>3*L: return box(a*2,2*L,r,H)+box(a*2+1,2*L,r,H)
        return box(a,L,2*r,2*H)+box(a,L,2*r+1,2*H)
    return box(0,1,0,1)
for e in (0,QQ(1,10)):
    for p in src.build(e):
        print(e,p.degree(src.b),p.degree(src.m),mobius(p),flush=True)
