# auto-regridding march at fixed a (q down) or fixed q; recentres the s grid on max K
from hair2 import *
import sys
f,nw,ns,s0,s1,kap,L,tag,path=sys.argv[1:10]; nw,ns=int(nw),int(ns); s0,s1,kap,L=map(float,(s0,s1,kap,L))
Po,u,a,q2=load(f); pts=[tuple(float(x) for x in p.split(':')) for p in path.split(',')]
def cen(P,u): d,_=P.diagx(u); D=d[2:-3]; i,j=np.unravel_index(D[...,1].argmax(),D[...,1].shape); return P.s[i+2]
def sv(P,u,a,q2): np.savez((tag+'_a%.3f_q%.4f.npz')%(a,np.sqrt(q2)/P.D),u=u,a=a,q2=q2,par=[P.n,P.nw,P.ns,P.s[0],P.s[-1],P.D],kap=P.kap,sc=P.sc,L=P.L)
def newP(sc): return Prob(nw=nw,ns=ns,s0=s0,s1=s1,n=Po.n,Dl=Po.D,kap=kap,ir=Po.ir,sc=sc,L=L)
P=newP(cen(Po,u)); u=regrid(Po,u,P); u,ok=P.newton(u,a,q2,tol=1e-8,itmax=15); rep(P,a,q2,u,ok,tag+' start'); assert ok; sv(P,u,a,q2)
for pt in pts:
    u,a,q2,ok=march(P,u,a,q2,[pt],tag,minstep=2e-4)
    if not ok: rep(P,a,q2,u,ok,tag+' last'); sv(P,u,a,q2); break
    sv(P,u,a,q2); c=cen(P,u)
    if abs(c-P.sc)>.15:
        Pn=newP(c); un=regrid(P,u,Pn); un,ok=Pn.newton(un,a,q2,tol=1e-8,itmax=12)
        if ok: P,u=Pn,un; P.setref(u); print('  recentred',round(c,2),flush=True)
