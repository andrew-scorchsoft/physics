# same family, but fix A0 and bisect phi0 (gets past the fold in phi0)
import sys; av=sys.argv[:]; sys.argv=['x','8','1']
from zero2 import *
D,q,f0,A0,dA=map(float,av[1:6]); n=int(av[6]); hist=[]; w0=3e-5
def side(f,A): return run(D,q*D,f,A,xmax=14)[0]
def bis(A,g):
    for w in (1e-6,1e-5,1e-4,4e-4):
        lo,hi=g-w,g+w; a,b=side(lo,A),side(hi,A)
        if a!=b:
            for _ in range(60):
                m=.5*(lo+hi)
                if m in(lo,hi): break
                c=run(D,q*D,m,A)[0]
                if (c>0)==(a>0): lo=m
                else: hi=m
            return lo,hi
A=A0
while len(hist)<n and abs(dA)>1e-7:
    g=f0 if len(hist)<2 else hist[-1][1]+(hist[-1][1]-hist[-2][1])/(hist[-1][0]-hist[-2][0])*(A-hist[-1][0])
    c=bis(A,g)
    if c:
        best=None
        for f in c:
            s=run(D,q*D,f,A)[1]; x=s.t; gg=np.exp(x)*s.y[3]/s.y[2]; w=np.where((x>0)&(gg>0))[0]; i=w[np.argmin(gg[w])]
            if i<len(x)-3 and (best is None or gg[i]<best[1][best[2]]): best=(s,gg,i)
        if best is None: best=(s,gg,i)
        s,gg,i=best
        r=s.y[2][i]; n2=nu2(D,q*D,r); y=s.y[1][i]*r*r/(1+6*r*r)/2; ph=s.y[6][i]; dl=y*s.y[7][i]; v=np.sqrt(abs(n2))
        print('A0=%.6f f0=%.8f r=%.5f gmin=%.1e x=%.1f nu2=%.4f nodes=%d A=%.3g slope=%.3f phi=%.2g'%(A,c[0],r,gg[i],x[i],n2,np.sum(np.diff(np.sign(s.y[6][:i+1]))!=0),(dl+(.5+v)*ph)*y**(.5-v)/(2*v) if n2>0 else np.nan,dl/ph,ph),flush=True)
        hist.append((A,c[0],r)); A+=dA
    else: A-=dA; dA/=2; A+=dA
