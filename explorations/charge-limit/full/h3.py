from hair import *
import sys
# usage: file nw ns s0 s1 kap tag path   path "a:q,a:q"
f,nw,ns,s0,s1,kap,tag,path=sys.argv[1:9]
Po,u,a,q2=load(f); P=Prob(nw=int(nw),ns=int(ns),s0=float(s0),s1=float(s1),n=Po.n,Dl=Po.D,kap=float(kap),ir=Po.ir)
u=regrid(Po,u,P); t=time.time(); u,ok=P.newton(u,a,q2,tol=1e-8,itmax=15); rep(P,a,q2,u,ok,tag+' regrid t%.0f'%(time.time()-t))
if ok: np.savez((tag+'_a%.3f_q%.3f.npz')%(a,np.sqrt(q2)/P.D),u=u,a=a,q2=q2,par=[P.n,P.nw,P.ns,P.s[0],P.s[-1],P.D],kap=P.kap)
if ok and path!='-': march(P,u,a,q2,[tuple(float(x) for x in p.split(':')) for p in path.split(',')],tag,save=tag+'_a%.3f_q%.3f.npz',minstep=2e-4)
