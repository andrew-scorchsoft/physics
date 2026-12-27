# bare branch: Newton in a then pseudo-arclength through the fold
import numpy as np, sys, time
from sol import *
n=float(sys.argv[1]); nw=int(sys.argv[2]); ns=int(sys.argv[3]); s0=float(sys.argv[4]); s1=float(sys.argv[5]); av=[float(x) for x in sys.argv[6].split(',')]; ds=float(sys.argv[7]); nst=int(sys.argv[8]); tag=sys.argv[9]
P=Prob(nw=nw,ns=ns,s0=s0,s1=s1,n=n,ir='N' if n==1 else 'D'); u=P.vac()
def rep(a,u,ok):
    d,_=P.diagx(u); w=np.append(P.w,1.); i,j=np.unravel_index(d[2:-1,:,1].argmax(),d[2:-1,:,1].shape); 
    print('a=%.5f ok=%s xi2=%.1e Kmax=%.6g (s=%.2f w=%.3f) K_IRaxis=%.5g F2max=%.6g gIR=%.4f maxA/N=%.6f'%(a,ok,np.abs(d[2:-2,:-1,0]).max(),d[2:-1,:,1].max(),P.s[i+2],w[j],d[-1,-1,1],-d[2:-1,:,2].min(),u[-1,-1,0],np.sqrt(-d[...,3].min())),flush=True)
sols=[]
for a in av:
    u,ok=P.newton(u,a,0.,hair=False); rep(a,u,ok); sols.append((a,u.copy()))
    if not ok: sys.exit()
T=P.tangent(u,a,0.,'a',False)
if T[1]<0: T=(-T[0],-T[1])
for k in range(nst):
    u1,a1,_,ok=P.arcstep(u,a,0.,T,ds,'a',False,tol=1e-8)
    if not ok:
        ds/=2; print('halve',ds,flush=True)
        if ds<1e-4: break
        continue
    u,a=u1,a1; T=P.tangent(u,a,0.,'a',False,ref=T); rep(a,u,ok); ds*=1.2; sols.append((a,u.copy()))
    np.savez('bare_%s.npz'%tag,a=[x[0] for x in sols],u=[x[1] for x in sols],par=[n,nw,ns,s0,s1])
