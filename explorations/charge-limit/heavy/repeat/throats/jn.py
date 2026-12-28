from th import *
P,u,a,q2,z=load('q_QD10_10.00.npz'); L=LU(); up=None; ap=None
for t in (7.97,7.912596,7.85,7.79,7.728346):
    g=u if up is None else u+(u-up)*(t-a)/(a-ap); w,ok=newt(P,g,t,q2,L,verb=False,itmax=25); print(t,ok,flush=True); assert ok
    up,ap=u,a; u,a=w,t; rep(P,u,a,q2,'JN'); lag=np.abs(P.smooth(u)-P.refu)[...,:5].max(); W0,Rc,_=geom(P,u,q2); print('  lag %.2f Rc/eps %.2f'%(lag,Rc/P.eps),flush=True)
save('q_JN10.npz',P,u,a,q2,u0=up,a0=ap)
