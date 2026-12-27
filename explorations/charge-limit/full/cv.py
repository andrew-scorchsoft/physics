from hair import *
import sys
f=sys.argv[1]
for spec in sys.argv[2:]:
    nw,ns,kap,sc,L,s0,s1=[float(x) for x in spec.split(',')]
    Po,u,a,q2=load(f); P=Prob(nw=int(nw),ns=int(ns),s0=s0,s1=s1,n=Po.n,Dl=Po.D,kap=kap,ir=Po.ir,sc=sc,L=L); t=time.time()
    u=regrid(Po,u,P); u,ok=P.newton(u,a,q2,tol=1e-8,itmax=15); rep(P,a,q2,u,ok,spec+' t%.0f'%(time.time()-t))
    d,_=P.diagx(u); D=d[2:-1]; i=np.unravel_index(D[...,1].argmax(),D[...,1].shape)[0]; w=np.append(P.w,1); o=np.argsort(w); print('   K(w) at that s:',[(round(float(w[k]),4),float(np.round(D[i,k,1],1))) for k in o[-9:]],flush=True)
    np.savez('cv_%s_%s.npz'%(f[:-4],spec.replace(',','_')),u=u,a=a,q2=q2,par=[P.n,P.nw,P.ns,P.s[0],P.s[-1],P.D],kap=P.kap,sc=P.sc,L=P.L)
