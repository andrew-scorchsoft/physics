from disc import *
P0,u0,a,q2=old.load(V+'sol_E8_102_002.npz'); smp=sample_old(P0,u0); prev=None
for nR,nc,z0,eps in ((60,20,1.6,.3),(60,30,1.6,.3),(90,20,1.6,.3)):
    P=Disc(nR=nR,nc=nc,z0=z0,eps=eps,Dl=P0.Dl); u=P.build(smp); P.c7=.02; P.setref(u); u,ok=newt(P,u,a,q2,verb=False); rep(P,u,a,q2,str((nR,nc,ok)))
    d=P.diag(u,q2); x=d['xi2'][:-1].copy()
    for _ in range(3): i,j=np.unravel_index(x.argmax(),x.shape); print('  xi2 %.1e R %.3f c %.3f'%(x[i,j],P.R[i],P.c[j])); x[max(0,i-3):i+4]=0
    Vm=lg.legvander(P.c,nc-1)
    for F in range(7): c=np.abs(np.linalg.solve(Vm,u[:,:,F].T)); i=c[-3:].max(0).argmax(); print('  f%d tail %.1e R=%.3f'%(F,c[-3:].max(),P.R[i]),' '.join('%.0e'%q for q in c[::3,i]))
