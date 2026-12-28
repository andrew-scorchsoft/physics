from disc import *
P0,u0,a,q2=old.load(V+'../v/sol_E8_102_002.npz'); z=np.load(V+'sol_E8_102_002.npz'); print(a,q2,P0.nw,P0.ns); old.rep(P0,u0,a,q2)
P=Disc(nR=60,nc=20,z0=1.6,eps=.3,Dl=P0.Dl); u=P.build(sample_old(P0,u0)); P.c7=.02
print('fields max',np.abs(u).max((0,1))); P.setref(None); r,J,_,_=P.resj(u,a,q2); print('init res',np.abs(r).max((0,1))); rep(P,u,a,q2,'interp')
t=time.time(); L=LU(); refac(P,u,a,q2,L); print('factor',time.time()-t)
P.setref(u); u,ok=newt(P,u,a,q2,L); rep(P,u,a,q2,str(ok))
