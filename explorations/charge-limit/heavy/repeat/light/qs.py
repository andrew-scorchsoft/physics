import sys; sys.path.insert(0,'../x')
from ad import *
# fixed amplitude, scan charge downward by arclength in (u,q^2); Delta=2, n=8
A=float(sys.argv[1]); res=float(sys.argv[2]); tag=sys.argv[3]; opt=opts(sys.argv[4]) if len(sys.argv)>4 else {}
src={8.5:13,9.:14,9.5:14,10.:15,11.:15,12.:16}[A]; f='../x/sol_B2_%03d.npz'%src
P,u,a,q2=start(f); z=np.load(f); P2.cut=.45; P2.knot=2.5; N,_,_=newgrid(P,u,q2,res); v=rg(P,u,N); P=N; P.setref(v); u=v; L=LU(); L.its=(0,0); n=max(2,int(abs(A-a)/.12)+1); T=(np.zeros(u.size),1.); up=None
for t in np.linspace(a,A,n+1)[0:]:
    g=u if up is None else 2*u-up; r=arck(P,g,t,q2,T,0.,'a',L,itmax=14)
    if not r[3]: r=arck(P,u,t,q2,T,0.,'a',L,itmax=20)
    assert r[3],t; up,u=(u if t!=a else None),r[0]; P.setref(u)
# regrid on the target and re-solve to get the q_W entry
N,_,_=newgrid(P,u,q2,res); v=rg(P,u,N); P=N; P.setref(v); L=LU(); T=(np.zeros(v.size),1.); r=arck(P,v,A,q2,T,0.,'a',L,itmax=15); assert r[3]; u=r[0]; P.setref(u); r=arck(P,u,A,q2,T,0.,'a',L); u=r[0]; rep(P,u,A,q2,tag+' qW'); save('sol_%s_qW.npz'%tag,P,u,A,q2,u0=u,a0=q2,c7=P.c7,ref=P.ref)
dq=opt.pop('dq',.004); r1=arck(P,u,A,q2-dq,T,0.,'a',L,itmax=14); assert r1[3]; rep(P,r1[0],A,q2-dq,tag+' step')
kw=dict(which='q2',qlim={'a':A},res=res,dlim=.6,nmax=40,K_max=3e5); kw.update(opt); track(P,(q2,u),(q2-dq,r1[0]),q2,None,tag,**kw)
