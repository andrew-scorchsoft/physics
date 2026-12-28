from sv import *
import sys
def seed(P,q,avals,near=None,da=None,size=.1):
    """scalar-free march then bisection for the onset amplitude at charge q, then branch switch"""
    u=P.vac(); f=lambda e:np.sqrt(e)/P.Dl; prev=None; qq=q/P.Dl
    for a in avals:
        g=u if prev is None else u+(u-prev[1])*(a-prev[0][0])/(prev[0][0]-prev[2])
        un,ok=P.newton(u,a,0.,hair=False); assert ok,a
        e,V=P.qmin(un,near=q*q*.98); m=f(np.sort(e)[0]); print('  a',a,'qmin/qW',m,flush=True)
        if m<qq: break
        u0,a0,m0=un,a,m; u=un
    lo,hi=(a0,m0),(a,m)
    for it in range(12):
        x=lo[0]+(qq-lo[1])*(hi[0]-lo[0])/(hi[1]-lo[1]); un,ok=P.newton(u0,x,0.,hair=False); e,V=P.qmin(un,near=q*q*.99); m=f(np.sort(e)[0]); V=V if e[0]==np.sort(e)[0] else V
        if abs(m-qq)<1e-9: break
        if m>qq: lo=(x,m)
        else: hi=(x,m)
    print('onset a=%.6f'%x,m); t=np.zeros_like(un); t[...,6]=V*np.sign(V.flat[np.abs(V).argmax()]); d=P.diag(t+P.vac(),q*q); P.c7=min(1.,2*np.abs(d['phi'][2:-2]).max()/np.abs(V).max()); print('c7',P.c7); nn=np.sqrt((t**2).sum()/P.nrm())*P.c7; T=((t/nn).reshape(-1),0.)
    return un,x,T
if __name__=='__main__':
    P=P2(nw=24,ns=64,Dl=2.,s1=7,kap=5,sc=.5); u,a,T=seed(P,2.,[3.,5.,6.,6.5]); q2=4.
    u,a,q2,ok,T=P.arc(u,a,q2,T,.1,verb=True); rep(P,u,a,q2,'n8 D2 '+str(ok))
    if T[1]<0: T=(-T[0],-T[1])
    for at in (7.,8.,8.5):
        u,ok=P.newton(u,at,4.,verb=False); rep(P,u,at,4.,str(ok))
        d=P.diag(u,4.); I=slice(2,-2); W2=d['K']-2*d['Ric2']+d['Ric']**2/3; print('  other scalars: Weyl^2 max %.5g, Ric2 max %.5g, K-24 max %.5g'%(W2[I].max(),d['Ric2'][I].max(),d['K'][I].max()-24)); save('D2_a%g.npz'%at,P,u,at,4.)
