from ad import *
def relax(P,u,a,q2,L=None,verb=False,hair=True):
    """fixed (a,q): homotopy of the reference metric to the near-isotropic one"""
    L=L or LU(); L.its=(0,0); T=(np.zeros(u.size),1.); lam=0.; st=.25; uref=u
    P2.iso=0.; P.setref(u); base=P.smooth(u)
    while lam<1-1e-9:
        l1=min(1.,lam+st); P2.iso=1.; tgt=P.smooth(uref); rf=(1-l1)*base+l1*tgt; P.ref=np.ascontiguousarray(P.jets(rf).reshape(-1,42)).copy(); P2.iso=1.
        r=arck(P,u,a,q2,T,0.,'a',L,verb=verb,itmax=14)
        if r[3]: u=r[0]; uref=u; lam=l1; st*=1.6; print('   iso',lam,'max|Q3| %.2f'%np.abs(u[...,2]).max(),flush=True)
        else: st/=2; print('   iso fail',l1); assert st>.01
    return u
if __name__=='__main__':
    P,u,a,q2=start(sys.argv[1]); d=rep(P,u,a,q2,'before'); print(core(P,u,q2)); u=relax(P,u,a,q2); P.setref(u); L=LU(); L.its=(0,0)
    r=arck(P,u,a,q2,(np.zeros(u.size),1.),0.,'a',L); print(r[3]); u=r[0]; rep(P,u,a,q2,'after'); print(core(P,u,q2),tails(P,u)); save(sys.argv[2],P,u,a,q2,c7=P.c7,ref=P.ref,T0=np.zeros(1),T1=0.)
