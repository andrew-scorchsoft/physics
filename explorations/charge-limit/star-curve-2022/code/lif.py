import numpy as np
from scipy.optimize import fsolve
al=.1;Lam=-1/6
def lif(e,s0=.7):
    def F(v):
        psi,a,k=v; s=psi*psi; A2=np.exp(-s);U=1-A2;E2=k*k*A2/e**2
        return [a*k-e*e*s, 1.5*a*a+Lam/2+al*(U+A2*s+E2/2), 2*k*a+a*a+Lam-2*al*(A2*s-U-E2/2)]
    v,i,ok,m=fsolve(F,[s0,.2,.4],full_output=1,xtol=1e-13); return v,ok
for e in (.42,.44,.45,.455,.46,.465,.47,.48,.5,.6,.8,1,2):
    best=set()
    for s0 in (.1,.2,.4,.7,1,1.5,2):
        v,ok=lif(e,s0)
        if ok==1 and v[1]>1e-6: best.add(tuple(np.round(np.abs(v),6)))
    print(e,[(b,'z=%.4f'%(b[2]/b[1]),'A=%.5f'%np.exp(-b[0]**2/2)) for b in best])
