"""Claim 6 with matter as defined in the claim (any rank<=2 multiplets, no spin-statistics filter)."""
from weights import *
from math import gcd
f15=add(fam16,scale(one,-1))
def test(name,V,g,l,s,d):
    n=dim(V); H=mul(V,bar(V))
    pick=lambda m,f: scale(f(V) if m>0 else f(dual(V)),abs(m))
    W=add(pick(g,lambda x:x),pick(l,L2),pick(s,S2)); W=add(W,bar(W)) 
    if d: h=H if d>0 else dual(H); W=add(W,scale(h,abs(d)))
    D=add(W,scale(dual(W),-1)); k=next(iter(F)); N=D[k]//F[k]
    ok=D==scale(F,N)
    whole=all((k[0]+k[1])%2==0 for k in mul(V,dual(V)))
    print(f"{name}: n={n} cubic={g+l*(n-4)+s*(n+4)+d*n} gauge whole-spin={whole} N={N if ok else 'not clean'}")
V=lor(1,0,fam16)
test("28 V + L2V*",V,28,-1,0,0)
test("4 V + L2 V - VxVbar",V,4,1,0,-1)
test("32 V - VxVbar",V,32,0,0,-1)
test("30 V - VxVbar, 15 states",lor(1,0,f15),30,0,0,-1)
# SL(16,C) with V=(2,1)(4,2,1)
# parity: n=2(alpha+beta) is even, so the V count g=-(l(n-4)+s(n+4)+d n) is even and N=g*k is even
print("gcd of possible V counts for even n:",[ (n,gcd(gcd(n-4,n+4),n)) for n in range(8,40,2)][:6],"... always even")
# higher-rank one/three family sets quoted in the README
from itertools import combinations
def Lr(V,r):
    e=[Counter({(0,)*6:1})]+[Counter() for _ in range(r)]
    for k,m in V.items():
        for _ in range(m):
            for i in range(r,0,-1): e[i]=add(e[i],Counter({tuple(x+y for x,y in zip(q,k)):v for q,v in e[i-1].items()}))
    return e
def cub(n,r):
    from math import comb
    x=[1]*(n-1)+[-(n-1)]; t=(n-1)-(n-1)**3
    return (comb(n-1,r)*r**3+comb(n-1,r-1)*(r-1-(n-1))**3)//t
five=add(K(3,1,-2),K(1,2,3))
def anti(s,ms):
    V=add(lor(1,0,one),five,scale(one,s)); n=dim(V); E=Lr(V,max(ms)); U=Counter()
    for r,m in ms.items(): U=add(U,scale(E[r] if m>0 else dual(E[r]),abs(m)))
    print("  n",n,"cubic",sum(m*cub(n,r) for r,m in ms.items()),"families",families(U))
anti(0,{1:1,2:-1,3:1}); anti(9,{1:1,2:1,3:1,4:1,5:-2,6:1})
