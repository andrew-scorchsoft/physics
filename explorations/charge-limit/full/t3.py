# scale-invariant hairy branches, Delta=2: start from q1 zero mode on bare solution, continue in q2 then a
import numpy as np, sys
from sol import *
nw=int(sys.argv[1]) if len(sys.argv)>1 else 36
P=Prob(nw=nw,ns=1,Dl=2.); u=P.vac(); 
for a in [.3,.5,.6,.65]: u,ok=P.newton(u,a,0.,hair=False)
e,v=P.scalar_eig(u,lam=0.); q2=e[0]; print('q1/qW at .65',np.sqrt(q2)/2)
v=v/v[np.argmax(np.abs(v))]
# seed at fixed a, move q2 above
u2=u.copy(); u2[0,:,6]=.15*v
T=(np.zeros(u.size),0.); t=np.zeros_like(u); t[0,:,6]=v; N=u.size/7; nn=np.sqrt((t**2).sum()/N); T=((t/nn).reshape(-1),0.)
u1,a1,q21,ok=P.arcstep(u,a,q2,T,.1,'q2',True); print(ok,np.sqrt(q21)/2,np.abs(u1[...,6]).max())
u=u1;q2=q21
seeds={}
for qq in [.95,1.,1.05]:
    u,ok=P.newton(u,a,(2*qq)**2); d=P.diag(u); print(qq,ok,'phi',np.abs(u[...,6]).max(),'K',d[...,1].max()); seeds[qq]=u.copy()
def run(qq,u,a0,amaxt=60,ds=.05,nmax=160,pr=True):
    q2=(2*qq)**2; T=P.tangent(u,a0,q2,'a'); 
    if T[1]<0: T=(-T[0],-T[1])
    a=a0; out=[]
    for k in range(nmax):
        u1,a1,_,ok=P.arcstep(u,a,q2,T,ds,'a')
        if not ok: 
            ds/=2
            if ds<1e-4: break
            continue
        u,a=u1,a1; T=P.tangent(u,a,q2,'a',ref=T); d=P.diag(u); ds=min(ds*1.25,1.5)
        out.append((a,np.abs(u[...,6]).max(),d[...,1].max(),-d[...,2].min(),d[...,0].max(),u.copy()))
        if a>amaxt or a<0.02: break
    return out
if __name__=='__main__':
  for qq in [1.,.9,.8,.75,.7,.65,.6]:
    # get to this q at a larger a=1 where hair is robust
    if qq==1.: o=run(1.,seeds[1.],.65)
    else:
        u,ok=P.newton(ulast,1.0,(2*qq)**2); 
        if not ok: print('no newton at',qq); break
        o=run(qq,u,1.0)
    us=[r for r in o if r[0]>=1.0]; ulast=us[0][5]; ulast,ok=P.newton(ulast,1.0,(2*qq)**2)
    print('q/qW',qq)
    for r in o[::6]+[o[-1]]: print('  a=%.4f phi=%.4f K=%.4g F2=%.4g xi2=%.1e gttaxis=%.4g'%(r[:5]+(r[5][0,-1,0],)))
