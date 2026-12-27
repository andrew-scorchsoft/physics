"""D=2, density 1. Convolution over causal intervals: V^i/(i!)^2 * V^j/(j!)^2 = V^(i+j+1)/((i+j+1)!)^2, so kernels are
power series and (1-K)^-1 is exact. Prints mean G and, for constant weights U=a, the exact second moment and rate."""
import sys
from mpmath import mp,mpf,factorial as F,sqrt,log
mp.dps=120
def resolvent(k):           # k[i]: coefficient of V^i/(i!)^2 ; returns same for K+K*K+...
    n=len(k);g=[mpf(0)]*n
    for i in range(n): g[i]=k[i]+sum(k[j]*g[i-1-j] for j in range(i))
    return g
def ev(g,V): return sum(c*mpf(V)**i/F(i)**2 for i,c in enumerate(g))
def fromU(U,N):             # mean of U(n): e^-V sum U(n)V^n/n!
    c=[sum(U(n)*(-1)**(i-n)/(F(n)*F(i-n)) for n in range(i+1)) for i in range(N)]
    return [c[i]*F(i)**2 for i in range(N)]
def sork(e):
    e=mpf(e)
    if e==1: return lambda n:[2,-4,2][n] if n<3 else 0
    return lambda n:2*e*(1-e)**n*(1-2*e*n/(1-e)+e*e*n*(n-1)/(2*(1-e)**2))
if __name__=="__main__":
    N=170
    for a in (-1,-.5,.3):
        a=mpf(a); g=[a**(i+1) for i in range(N)]   # mean G = a sum (aV)^i/(i!)^2
        c=[a**(i+2) /F(i)**2 for i in range(N)]    # as power series coefficients of g/sqrt(.)
        p=[a**(i+1)/F(i)**2 for i in range(N)]
        sq=[sum(p[j]*p[i-j] for j in range(i+1))*F(i)**2 for i in range(N)]
        M=resolvent(sq)
        lam=sqrt(2*abs(a)*(sqrt(4+a*a)+(-2 if a<0 else 2)))
        print("const a=",a," predicted rate per proper time",mp.nstr(lam,6))
        prev=None
        for V in (5,20,50,100,200,300):
            t=sqrt(2*mpf(V)); m=ev(M,V)
            r="" if prev is None else mp.nstr((log(m*sqrt(t))-log(prev[1]*sqrt(prev[0])))/(t-prev[0]),6)
            print("  V",V,"mean",mp.nstr(ev(g,V),6),"E G^2",mp.nstr(m,8),"local rate (t^-1/2 removed)",r); prev=(t,m)
    for name,U in [("sork2 1",sork(1)),("sork2 .3",sork('.3')),("sork2 .1",sork('.1')),("link -1",lambda n:-1 if n==0 else 0),("expo -1",lambda n:-mpf('.5')**n)]:
        g=resolvent(fromU(U,120)); print(name,"mean G:",[(V,mp.nstr(ev(g,V),5)) for V in (2,5,10,20)])
