from dt import *
P,u,a,q2,z=load(sys.argv[1]); print(P.par()); P.setref(u); a+=float(sys.argv[2]); L=LU(); u1=u.copy()
for it in range(8):
    r,J,Ra,Rq=P.resj(u1,a,q2); refac(P,u1,a,q2,L); x,k,ok=ksolve(P,J,-r,L,1e-6); y=np.abs(x.reshape(u1.shape))*P.om().reshape(u1.shape); i,j,f=np.unravel_index(y.argmax(),y.shape); print('%.2e k%d %s at R=%.5f(%d) c=%.4f f%d'%(y.max(),k,ok,P.R[i],i,P.c[j],f), 'res',np.abs(r).max((0,1)).round(5),flush=True); u1=u1+min(1,.7/y.max())*x.reshape(u1.shape)
    if y.max()<1e-9: break
