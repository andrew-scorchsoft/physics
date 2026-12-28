from cont import *
def remesh(C,X,n2):
    from scipy.interpolate import CubicHermiteSpline as H
    Y,L,e=C.P.split(X);f=rhs(Y,e);t=C.P.s*L;Z=H(t,Y,f,axis=1)(mesh(n2)*L);Z[:,0]=Y[:,0]
    return np.concatenate([Z.T.ravel(),[L,e]])
def trace(C,X,t=None,p0=None,ds=.05,dsmax=.15,nmax=400,stop=None,hmax=.05,out=None,verb=20,tmax=1500):
    rows=[];sols=[];T0=time.time()
    if t is None: t=C.tangent(X,p0=p0)
    for i in range(nmax):
        o=C.obs(X);o['ds']=ds;o['tpsi']=t[2];rows.append(o)
        if i%verb==0: print(C.e,i,' '.join(f"{k}={o[k]:.7g}" for k in ('psi0','b0','Om','QN','M','Nmin','rmin','lnh0','L','nod','ds')),flush=True); sols.append((i,C.n,X.copy()))
        if stop and stop(o): break
        if time.time()-T0>tmax: print('time');break
        ok=False
        while ds>1e-6:
            Z=C.step(X,t,ds,tol=1e-9,maxit=7)
            if Z is not None:
                t2=C.tangent(Z,prev=t);cs=(C.wt*t*t2).sum()
                if cs>.93: ok=True;break
            ds/=2
        if not ok: print('stuck');break
        X=Z;t=t2
        if cs>.99: ds=min(ds*1.4,dsmax)
        if X[-2]/C.n>hmax:
            n2=int(C.n*1.4);p=t.copy();Y0=X.copy()
            C2=Cont(C.e,C.R,n2);X=remesh(C,X,n2)
            # tangent interp linear
            tt=np.array([np.interp(C2.P.s,C.P.s,p[:-2].reshape(-1,7)[:,j]) for j in range(7)]).T.ravel()
            pt=np.concatenate([tt,p[-2:]]);C=C2
            X=C.step(X,np.zeros(C.nx)+pt,0,tol=1e-9);t=C.tangent(X,prev=pt)
    o=C.obs(X);rows.append(o);print('END',C.e,o)
    if out: pickle.dump(dict(rows=rows,sols=sols,last=(C.n,X,t),R=C.R),open(out,'wb'))
    return C,X,t,rows
if __name__=='__main__':
    e=float(sys.argv[1]);R=float(sys.argv[2]);tag=sys.argv[3]
    C=Cont(e,R,1000);X=guess(.1,e,R,1000);X=C.fixpsi(X,.1)
    p0=np.zeros(C.nx);p0[2]=1
    trace(C,X,p0=p0,stop=lambda o:o['lnh0']<-45 or o['rmin']>.3*R or o['QN']>6e4 or o['psi0']>12,out=f'../out/{tag}.pkl',nmax=int(sys.argv[4]) if len(sys.argv)>4 else 400,tmax=float(sys.argv[5]) if len(sys.argv)>5 else 1500)
