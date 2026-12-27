# which angular grid resolves the scale-invariant hairy solution at low q?
from hair2 import *
P0,u0,a,q2=load('D2_a5.000_q0.8700.npz')
for nw,kap in ((44,9.),(44,7.5)):
    P=Prob(nw=nw,ns=1,kap=kap,Dl=2.); X=Prob(nw=nw,ns=P0.ns,s0=P0.s[0],s1=P0.s[-1],kap=kap,Dl=2.); u=regrid(P0,u0,X)[-1:]
    x=q=.87; ok=True; st=.01; up=None; res=[]
    u,ok=P.newton(u,5.,(2*q)**2,tol=1e-8,itmax=25)
    while ok and q>.62 and st>2e-4:
        g=u if up is None else u+(u-up[0])*st/up[1]
        un,o2=P.newton(g,5.,(2*(q-st))**2,tol=1e-7,itmax=12)
        d=P.diag(un); 
        P.setref(un) if o2 else None
        if o2 and d[...,0].max()<.5: up=(u,st); u=un; q-=st; st*=1.3; 
        else: st/=2
        res.append((round(q,4),o2,float(np.round(d[0,-1,1],1)),float("%.1e"%d[...,0].max())))
    print(nw,kap,ok,'min q',q,res[:4]+res[-8:],'Q4max',np.abs(u).max(1).max(0)[3],flush=True)
