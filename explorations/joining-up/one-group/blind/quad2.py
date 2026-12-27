import itertools
from math import gcd
def N(m,mp,k,kp,p,q):
    u=m-mp; v=k-kp; n0=u-v
    if n0==0: return None
    A=m*m-mp*mp-k*k+kp*kp; C=m*kp-mp*k; al=p*u-q*v; be=q*u-p*v; n=32*(m+mp+k+kp)+2*(p+q)
    if al==0 and be==0: return None
    g=gcd(al,be); z=al//g; X=-be//g; t=X*A+2*z*C
    # need s with s*t = 0 mod n0, D=-s t/n0 = s X mod 2
    for s in range(1,2*abs(n0)+1):
        if s*t%n0==0 and (-s*t//n0-s*X)%2==0:
            D=-s*t//n0; return abs(n0*(n*(X+z)*s+4*D)),n
res=set()
for t in itertools.product(range(5),repeat=4):
    if sum(t)==0 or sum(t)>8: continue
    for p in range(80):
        for q in range(80):
            r=N(*t,p,q)
            if r and 0<r[0]<=8: res.add((r[0],r[1],t,p,q))
from collections import Counter
print(Counter(r[0] for r in res)); 
for v in (2,6): print(sorted(r for r in res if r[0]==v)[:6])
