from dt import *
f=sys.argv[1] if False else None
import sys
for f,nc,hs in [(sys.argv[1],int(sys.argv[2]),float(sys.argv[3]))]:
    P0,u0,a,q2=old.load(f); u0=u0.copy(); u0[...,2]*=np.exp(.5*u0[...,4]); smp=sample_old(P0,u0); z0=float(sys.argv[4]); eps=float(sys.argv[5]); P=Disc(nR=int(round(np.arcsinh(1/eps)/hs))+8,nc=nc,z0=z0,eps=eps,n=P0.n,Dl=P0.Dl); u=P.build(smp); P.c7=.02; P.setref(np.concatenate([P.smooth(u)[...,:5]*0+u[...,:5],0*u[...,5:]],-1),direct=True); rep(P,u,a,q2,'interp'); L=LU(); r=arck(P,u,a,q2,(np.zeros(u.size),1.),0.,'a',L,itmax=14); print(r[3],'change',np.abs(r[0]-u).max((0,1)).round(5)); rep(P,r[0],a,q2,'disc re-solve %dx%d'%(P.nR,P.nc)); W0,Rc,_=geom(P,r[0],q2); print('Rc',Rc,'W0',W0)
