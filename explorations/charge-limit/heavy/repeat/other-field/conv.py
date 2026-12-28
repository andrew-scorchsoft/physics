from dt import *
import sys
f,out=sys.argv[1:3]; nc=int(sys.argv[3]); hs=float(sys.argv[4]); P0,u0,a,q2=old.load(f); u0=u0.copy(); u0[...,2]*=np.exp(.5*u0[...,4]); smp=sample_old(P0,u0)
d=P0.diag(u0,q2); I=slice(5,-5); k=(-d['gtt'][I,-1]*np.exp(2*P0.s[I])).argmin()+5; c=np.polyfit(P0.s[k-2:k+3]-P0.s[k],np.log(-d['gtt'][k-2:k+3,-1]*np.exp(2*P0.s[k-2:k+3])),2); s0=P0.s[k]-c[1]/2/c[0]
eps=.3
for it in range(2):
    P=Disc(nR=int(round(np.arcsinh(1/eps)/hs))+8,nc=nc,z0=np.exp(s0),eps=eps,n=P0.n,Dl=P0.Dl); u=P.build(smp); P.c7=.02; P.setref(u); W0,Rc,lm=geom(P,u,q2); print('z0 %.4f W0 %.3g Rc %.3g lapse %.3g'%(P.z0,W0,Rc,lm)); eps=min(.3,.6*Rc)
P.setref(np.concatenate([u[...,:5],0*u[...,5:]],-1),direct=True); rep(P,u,a,q2,'interp ownref'); r,J,_,_=P.resj(u,a,q2); print('res own ref',np.abs(r).max((0,1)).round(4),flush=True)
L=LU(); z=(np.zeros(u.size),1.); r=arck(P,u,a,q2,z,0.,'a',L,itmax=14,verb=True); print(r[3],flush=True)
v=settle(P,u,a,q2,'a',L); assert v is not None; u=v; rep(P,u,a,q2,'settled'); save(out,P,u,a,q2,u0=u,a0=a-.01)
