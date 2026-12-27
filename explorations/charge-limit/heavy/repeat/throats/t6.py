from dt import *
P,u,a,q2,z=load('s_X102_001.npz')
for sh,eps,hs in ((-.066,P.eps,.08),(-.02,.163,.08),(-.04,.163,.06)):
    nR=int(round(np.arcsinh(1/eps)/hs))+8; B=mk(P,nR,44,sh,eps); v=mv(P,u,B); B.setref(v); print(sh,eps,hs)
    L=LU(); u1=v.copy()
    for it in range(7):
        r,J,Ra,Rq=B.resj(u1,a,q2); refac(B,u1,a,q2,L); x,k,ok=ksolve(B,J,-r,L,1e-6); y=np.abs(x.reshape(u1.shape))*B.om().reshape(u1.shape); i,j,f=np.unravel_index(y.argmax(),y.shape); print('%.2e k%d at R=%.4f c=%.3f f%d'%(y.max(),k,B.R[i],B.c[j],f), 'res',np.abs(r).max((0,1)).round(4)); u1=u1+min(1,.7/y.max())*x.reshape(u1.shape)
        if y.max()<1e-8: break
