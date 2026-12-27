import numpy as np
from sol import *
P=Prob(nw=30,ns=1); u=P.vac(); a=0.
for a in [.3,.5,.6]: u,ok=P.newton(u,a,0.,hair=False)
T=P.tangent(u,a,0.,'a',False); 
if T[1]<0: T=(-T[0],-T[1])
ds=0.03; amax=(0,None); S=[]
for k in range(40):
    u1,a1,_,ok=P.arcstep(u,a,0.,T,ds,'a',False)
    if not ok: ds/=2; continue
    u,a=u1,a1; T=P.tangent(u,a,0.,'a',False,ref=T); d=P.diag(u)
    S.append((a,u.copy()))
    if k%3==0: print('a=%.6f K=%.2f F2=%.3f xi2=%.1e gtt=%.3f'%(a,d[...,1].max(),d[...,2].min(),d[...,0].max(),u[0,-1,0]))
    if a>amax[0]: amax=(a,u.copy())
print('amax',amax[0])
print('scalar q1 (rho^0) and qBF (rho^{+1/2}) over q_W on bare scale-inv background')
for aa in [.1,.2,.3,.4,.5,.6,.65,.67,amax[0]]:
    if aa==amax[0]: ub=amax[1]
    else:
        ub=P.vac() if aa==.1 else ub; ub,ok=P.newton(ub,aa,0.,hair=False)
    row=[]
    for Dl in [2,3,4,5,6,8]:
        o=Prob(nw=30,ns=1,Dl=float(Dl)); 
        e1,_=o.scalar_eig(ub,lam=0.); e2,_=o.scalar_eig(ub,lam=.5); row.append('%.4f/%.4f'%(np.sqrt(e1[0])/Dl,np.sqrt(e2[0])/Dl))
    print('%.4f'%aa,row)
