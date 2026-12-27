"""Does self-gravity ever LOWER the absorbed fraction of a GIVEN pulse?  second-order coefficient of (M/I)(A)."""
import sys;sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','numerics'))
import numpy as np
from g27_nonlinear import bondi
rng=np.random.default_rng(3)
J=8;nb=24
for d in (1.,3.,6.,12.,25.):
  for delay in (0.,12.):
    C=rng.normal(size=(nb,J)); C[:J]=np.eye(J)
    j=np.arange(1,J+1); nrm=np.sqrt(.25*d*(C**2).sum(1))   # I=1 for sum c sin(j pi t)
    C=C/nrm[:,None]
    def news(eps):
        return lambda v: eps*(C@np.sin(np.pi*j*min(v,d)/d) if v<d else np.zeros(nb))
    T=d+delay; out=[]
    for e2 in (1e-6,4e-3,2e-2):
        I,M=bondi(news(np.sqrt(e2)),T,N=110,nt=int(60*T)+600,xmax=1.02); out.append(M/I); 
    a,b,c=out; s=(b-a)/4e-3; s2=(c-a)/2e-2
    k=np.argsort(s)[:4]
    print(f'd={d} delay={delay} neg {np.sum(s<0)}/{nb} worst slopes',[(int(q),round(a[q],4),round(s[q],4),round(s2[q],4)) for q in k],flush=True)
