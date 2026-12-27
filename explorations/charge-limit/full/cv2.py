from hair import *
import sys
f=sys.argv[1]
for spec in sys.argv[2:]:
    nw,ns,kap,L,s0,s1=[float(x) for x in spec.split(',')]
    Po,u,a,q2=load(f); d,_=Po.diagx(u); sc=Po.s[2+d[2:-3,:,1].max(1).argmax()]
    P=Prob(nw=int(nw),ns=int(ns),s0=s0,s1=s1,n=Po.n,Dl=Po.D,kap=kap,ir=Po.ir,sc=sc,L=L); t=time.time()
    u=regrid(Po,u,P); u,ok=P.newton(u,a,q2,tol=1e-8,itmax=20); rep(P,a,q2,u,ok,spec+' t%.0f'%(time.time()-t))
    if ok: np.savez('CC_a%.3f_q%.4f_%s.npz'%(a,np.sqrt(q2)/P.D,spec.replace(',','_')),u=u,a=a,q2=q2,par=[P.n,P.nw,P.ns,P.s[0],P.s[-1],P.D],kap=P.kap,sc=P.sc,L=P.L)
