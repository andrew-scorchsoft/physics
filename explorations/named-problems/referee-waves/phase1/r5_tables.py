"""write operator tables for sprinkle.c. ops: list of (member, eps, kind, src)"""
import numpy as np, sys
from math import factorial
from scipy.special import gammaln
from r1_zeros import L5,BD,pi,C
NT,NJ=4000,2000
def btilde(b,eps):
    n=np.arange(NT); out=np.zeros(NT)
    for m,bm in enumerate(b):
        if eps==1: out[m]=bm; continue
        k=n>=m; lb=np.full(NT,-np.inf); lb[k]=gammaln(n[k]+1)-gammaln(m+1)-gammaln(n[k]-m+1)+(n[k]-m)*np.log1p(-eps)+(m+1)*np.log(eps)
        out+=bm*np.exp(lb)
    return out
def wv(b,v): return sum(bn*v**n/factorial(n) for n,bn in enumerate(b))*np.exp(-v)
xg,wg=np.polynomial.legendre.leggauss(200)
def Jh(a,b):
    """J(t) = a + int_{0<t'<t} w d^4y, lk units; inner: 4pi int_0^t' tau sqrt(t'^2-tau^2) w dtau"""
    t=np.arange(NJ)*.02; k=np.zeros(NJ)
    for i,tt in enumerate(t):
        top=min(tt,5.); 
        if tt==0: continue
        # tau = top*sin-like map to soften the sqrt end
        th=(xg+1)*np.arcsin(top/tt)/2; ta=tt*np.sin(th); W=wg*np.arcsin(top/tt)/2*tt*np.cos(th)
        k[i]=4*pi*np.sum(W*ta*np.sqrt(np.maximum(tt*tt-ta*ta,0))*wv(b,C*ta**4))
    # Simpson-ish cumulative
    from scipy.interpolate import CubicSpline
    return a+CubicSpline(t,k).antiderivative()(t)
def write(fn,ops):
    with open(fn,"w") as f:
        f.write("%d\n"%len(ops))
        for (a,b),eps,kind,src in ops:
            tab=btilde(b,eps) if kind==0 else eps*wv(b,np.arange(NT)*.01)
            J=Jh(a,b) if src==1 else np.zeros(NJ)
            f.write("%.17g %.17g %d %d\n"%(a,eps,kind,src)+" ".join("%.15g"%x for x in tab)+"\n"+" ".join("%.15g"%x for x in J)+"\n")
if __name__=="__main__":
    S=sys.argv[1]
    E=[1,.3,.1,.03]
    write(S+"/D.tab",[(L5,e,0,0) for e in E]+[(L5,e,1,0) for e in E]+[(L5,e,0,2) for e in E]+[(BD,e,0,0) for e in E])
    write(S+"/H.tab",[(L5,e,0,1) for e in E]+[(L5,e,1,1) for e in E])
    j=Jh(*L5); print("J(t) homogeneous:",j[::50][:12])
