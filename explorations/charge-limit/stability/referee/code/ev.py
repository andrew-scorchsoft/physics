# time evolution from random data (no assumption on rates) + shift-invert eigenvalues at complex shifts
from op import *
import time
def evolve(o,dt=.1,T=60,nv=2,seed=0,flat=False,verb=True,every=5.):
    """BDF2 for M2 u''+M1 u'+M0 u=0 written first order: v=u'."""
    M0,M1,M2=o.mats();n=M0.shape[0];rng=np.random.default_rng(seed)
    g=1.5/dt; L=LU(*shift(o,g))
    # random but band-limited data: random numbers smoothed by one implicit solve
    x=rng.normal(size=(n,nv));u=L.solve(np.asarray(M2@x));u/=np.abs(u).max(0);v=L.solve(np.asarray(M2@rng.normal(size=(n,nv))));v/=np.abs(v).max(0)
    um,vm=u-dt*v,v.copy();out=[];t=0.;k=0;last=None
    while t<T-1e-9:
        # u_n+1 = (4u-um)/3 + (2dt/3) v_n+1 ; same v
        a=(4*u-um)/(2*dt); c=(4*v-vm)/(2*dt)         # u'= g u - a ; v'= g v - c , v=g u - a
        rhs=M2@(g*a+c)+M1@a
        un=L.solve(np.asarray(rhs));vn=g*un-a
        um,vm,u,v=u,v,un,vn;t+=dt;k+=1
        if abs(t/every-round(t/every))<dt/2/every:
            nr=np.linalg.norm(u,axis=0);r=None if last is None else np.log(nr/last)/every;last=nr;out.append((t,nr,r))
            if verb: print('  t=%.1f |u| %s rate %s'%(t,np.array2string(nr,precision=3),None if r is None else np.round(r,4)),flush=True)
    return u,v,out
def eigs_near(o,sig,k=8):
    from scipy.sparse.linalg import eigs,LinearOperator
    M0,M1,M2=o.mats();n=M0.shape[0];L=LU(*shift(o,sig));cx=isinstance(sig,complex)
    # x=(u,v=lam u); (lam-sig)^-1: solve P(sig) u = -(M1+sig M2)a... from lam u=v, lam M2 v=-M1 v-M0 u
    def mv(x):
        a,b=x[:n],x[n:]   # want (A-sig B)^-1 B x, B=diag(1,M2): v - sig u = a ; -M0u-M1v-sig M2 v = M2 b
        u=-L.solve(M2@b+M1@a+sig*(M2@a));return np.concatenate([u,sig*u+a])
    A=LinearOperator((2*n,2*n),matvec=mv,dtype=complex if cx else float)
    w,V=eigs(A,k=k,which='LM',tol=1e-7,v0=np.random.default_rng(1).normal(size=2*n)+0j*(0 if cx else 0) if cx else np.random.default_rng(1).normal(size=2*n));l=sig+1/w;j=np.argsort(-l.real);return l[j],V[:n,j]
if __name__=='__main__':
    f=sys.argv[1];Ns,Nx,m=[int(x) for x in sys.argv[2].split(',')];T=float(sys.argv[3]);sh=[complex(x) for x in sys.argv[4].split(',')] if len(sys.argv)>4 else [];kw=eval('dict(%s)'%sys.argv[5]) if len(sys.argv)>5 else {}
    dt=kw.pop("dt",.4);t0=time.time();b=Bg(f if '/' in f else D_+f+'.npz')
    if kw.pop('ads',0): b.u=0*b.u;b.J=0*b.J
    print(f,'De',b.De,'q/qW %.5f a %.5f z0 %.4f'%(b.q/b.De,b.a,b.z0),'grid',Ns,Nx,'m',m,kw,flush=True)
    import op;op.DAMP[:]=kw.pop('damp',[0.,0.])
    o=(Op if 'smin' in kw else Op2)(b,Ns,Nx,m,**kw);print('op built %.0fs'%(time.time()-t0),flush=True)
    for s in sh:
        s=s if s.imag else s.real
        l,V=eigs_near(o,s);print(' shift',s,'eigs',np.round(l,4),'%.0fs'%(time.time()-t0),flush=True)
        X=np.abs(V[:,0]).reshape(o.Ns,o.Nx,o.nf);print('   top mode: by field',dict(zip(o.names,np.round(X.max((0,1))/X.max(),3))),'peak s %.2f xi %.2f'%(o.s[X.max((1,2)).argmax()],o.xi[X.max((0,2)).argmax()]),flush=True)
    if T: evolve(o,T=T,dt=dt);print('done %.0fs'%(time.time()-t0))
