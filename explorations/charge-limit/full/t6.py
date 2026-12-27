import numpy as np, sys, time
from sol import *
n=float(sys.argv[1]); nw=int(sys.argv[2]); ns=int(sys.argv[3]); s0=float(sys.argv[4]); s1=float(sys.argv[5]); av=[float(x) for x in sys.argv[6].split(',')]
P=Prob(nw=nw,ns=ns,s0=s0,s1=s1,n=n,ir='N' if n==1 else 'D'); u=P.vac(); up=None
R,_=P.pt(u,0.); print('vac',np.abs(R).max())
for a in av:
    t0=time.time(); u,ok=P.newton(u,a,0.,hair=False); d=P.diag(u); i,j=np.unravel_index(d[...,1].argmax(),d.shape[:2])
    print('a=%.4f ok=%s xi2=%.1e Kmax=%.6g at s=%.2f w=%.3f F2max=%.6g gtt(ax,IR)=%.5f maxA/sqrt(gtt)=%.6f t=%.1f'%(a,ok,np.abs(d[2:-2,:,0]).max(),d[...,1].max(),P.s[i],P.w[j],-d[...,2].min(),u[-1,-1,0],np.sqrt(-d[...,3].min()),time.time()-t0),flush=True)
    if not ok: break
np.save('bg_n%g_a%g.npy'%(n,a),u)
