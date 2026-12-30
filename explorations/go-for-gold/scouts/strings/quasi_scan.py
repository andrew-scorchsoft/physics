"""Heterotic on T^4 at 'quasicrystalline' points, twisted on a circle.  Gamma^{20,4}=Gamma^{10,2}_m + Gamma^{10,2}_n or Gamma^{18,2}_m+Gamma^{2,2}_n
g acts irreducibly on each block, so no lattice vector is purely left-moving: massless left states are only the 24 oscillators.
right phases: vectors 0,+-(a+b),+-(a-b); spinors +-a,+-b (each integer lift tried). SUSY kept <-> a or b = 0 mod 1."""
from math import gcd,lcm
from fractions import Fraction as F
import itertools
phi=lambda n:sum(gcd(i,n)==1 for i in range(1,n+1))
U=lambda n:[F(i,n) for i in range(n) if gcd(i,n)==1]
def ok(n):          # even unimodular needs Phi_n(1)=Phi_n(-1)=1 (n not p^k or 2p^k)
    def pk(m):
        ps=[p for p in range(2,m+1) if m%p==0 and all(p%r for r in range(2,p))];return len(ps)<=1
    return not pk(n) and not(n%2==0 and pk(n//2))
def kof(S,N): return next(k for k in range(1,N+1) if N%k==0 and all(x in S for x in range(0,N,k)))
D12=[n for n in range(3,200) if phi(n)==12 and ok(n)];D16=[n for n in range(3,200) if phi(n)==20 and ok(n)]
print('order with phi=12 usable',D12,' phi=20:',D16)
rows=[]
def model(name,left,x,y):   # x,y right-plane angles
    for s in (F(0),F(1,2)):
        a=((x+y)/2+s)%1;b=((x-y)/2+s)%1
        R={F(0)}|{z%1 for z in(a,-a,b,-b,a+b,-a-b,a-b,b-a)}
        N=1
        for z in list(left)+[a,b]:N=lcm(N,z.denominator)
        S={int((l+r)%1*N) for l in left|{F(0)} for r in R}
        rows.append((kof(S,N),N,len(S),8*((a==0)+(b==0)),name,str(x),str(y)))
for m,n in itertools.combinations_with_replacement(D12,2):
    for x in U(m):
        for y in U(n):
            if x>F(1,2): continue
            left=(set(U(m))-{x,1-x})|(set(U(n))-{y,1-y})
            model((m,n),left,x,y)
for su in (8,0):
    r=sorted({(k,N,l,nm) for k,N,l,s,nm,*_ in rows if s==su},reverse=True)
    print('supercharges kept',su,':',r[:14], '... min phases fraction',min((F(l,N),nm,k,N) for k,N,l,nm in r) if r else '')
