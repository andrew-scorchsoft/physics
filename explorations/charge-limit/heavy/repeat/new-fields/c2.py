from dt import *
P0,u0,a,q2=old.load('../x/sol_N3_1.05_006.npz'); u0=u0.copy(); u0[...,2]*=np.exp(.5*u0[...,4]); smp=sample_old(P0,u0); eps=.05
P=Disc(nR=int(round(np.arcsinh(1/eps)/.06))+8,nc=40,z0=3.248,eps=eps,n=3.,Dl=8.); u=P.build(smp); P.c7=.02; P.setref(u); r,J,_,_=P.resj(u,a,q2)
for f in range(7): 
    x=np.abs(r[...,f]); i,j=np.unravel_index(x.argmax(),x.shape); print(f,'res %.2e at R %.4f c %.4f'%(x[i,j],P.R[i],P.c[j]),' field range',u[...,f].min(),u[...,f].max(),'R=1 mismatch %.1e'%(np.abs(x[-1]).max()))
print(P.prof[[0,1,2,-3,-2,-1]],u[-1,[0,1,2,-3,-2,-1],5]/a)
print(np.abs(r).max((1,2))[::6]); print(P.c[-3:], np.sort(np.abs(r[...,:5]).max((0,2)))[-5:])
