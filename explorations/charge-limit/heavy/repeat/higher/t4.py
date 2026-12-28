from dt import *
P,u,a,q2,z=load('s_X102_001.npz'); rep(P,u,a,q2,'orig')
for sh,eps in ((0,P.eps),(.02,P.eps),(-.066,P.eps),(-.066,.163)):
    nR=int(round(np.arcsinh(1/eps)/.08))+8; B=mk(P,nR,44,sh,eps); v=mv(P,u,B); base=v.copy(); base[...,5:]=0; B.setref(base,direct=True); r,J,_,_=B.resj(v,a,q2); rep(B,v,a,q2,'sh %.3f'%sh); print('  res',np.abs(r).max((0,1)).round(6),'at R',B.R[np.abs(r).max((1,2)).argmax()])
    L=LU(); r=arck(B,v,a,q2,(np.zeros(v.size),1.),0.,'a',L,verb=True,itmax=12); print(r[3], np.abs(r[0]-v).max((0,1)).round(3))
