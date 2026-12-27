"""V=(2,1)[m F+m' Fb+p]+(1,2)[k F+k' Fb+q], F=16. T = r V + x S2 V + y L2 V + z V.Vbar. closed form for N."""
import itertools
from math import gcd
best={}
def lat(m,mp,k,kp,p,q):
    u=m-mp; v=k-kp; n0=u-v; A=m*m-mp*mp-k*k+kp*kp; C=m*kp-mp*k; al=p*u-q*v; be=q*u-p*v
    n=32*(m+mp+k+kp)+2*(p+q); g=0; sol=None
    if n0==0: return None
    R=range(-12,13)
    for X in R:
        for z in R:
            if X*al+z*be: continue
            t=X*A+2*z*C
            if t%n0: continue
            D=-t//n0
            if (X-D)%2: continue
            r=-(n*(X+z)+4*D); 
            if r: 
                if g==0 or gcd(g,r*n0)<g: g=gcd(g,abs(r*n0))
    return g,n
res=[]
for t in itertools.product(range(4),repeat=6):
    if sum(t)>9: continue
    x=lat(*t)
    if x and x[0] and x[0]<=6: res.append((x[0],x[1],t))
res.sort(); print(len(res)); print(res[:30])
