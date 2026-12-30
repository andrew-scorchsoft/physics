# The last step of the second proof, in plain Python with whole numbers. Run: python3 check-trial.py
# trial quotient q(m)=N(m)/D(m) is m^2L^2 for the trial fluctuation. Show D has one sign and N+4.07D the other, on each allowed interval.
import json,os
from fractions import Fraction as F
Q=json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'t1','simpleq.json')))
def signs(p,lo,hi):                       # coefficients of (1+y)^n p((lo+hi y)/(1+y)), y>=0
    n=len(p)-1; out=[F(0)]*(n+1)
    mul=lambda a,b:[sum(a[i]*b[k-i] for i in range(len(a)) if 0<=k-i<len(b)) for k in range(len(a)+len(b)-1)]
    A=[[F(1)]];B=[[F(1)]]
    for _ in range(n): A.append(mul(A[-1],[lo,hi])); B.append(mul(B[-1],[F(1),F(1)]))
    for k,c in enumerate(p):
        for i,t in enumerate(mul(A[k],B[n-k])): out[i]+=c*t
    s={(c>0)-(c<0) for c in out if c}; return s.pop() if len(s)==1 else None
for name,cuts in {'triangle':(F(2913,100),F(68)),'boomerang':(F(2),F(68645,10000))}.items():
    N,D=[[F(c) for c in p] for p in Q[name]]; L=max(len(N),len(D)); N+=[F(0)]*(L-len(N)); D+=[F(0)]*(L-len(D)); T=[a+F(407,100)*b for a,b in zip(N,D)]
    def cover(lo,hi,depth=0):             # split until every coefficient has one sign
        a,b=signs(T,lo,hi),signs(D,lo,hi)
        if a and b: return [(a,b)]
        assert depth<12,'no certificate'; mid=(lo+hi)/2; return cover(lo,mid,depth+1)+cover(mid,hi,depth+1)
    r=cover(*cuts); print(name,'m from',cuts[0],'to',cuts[1],': pieces',len(r),'| q < -4.07 everywhere:',all(a*b<0 for a,b in r) and len({b for a,b in r})==1)
