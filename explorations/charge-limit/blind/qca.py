# fixed amplitude a, step delta=ln(A/B)_axis, q free: finds lowest charge q_end(a) reached as delta -> -infinity
from deep import *
def fixa(s,q0,atar,dmax=20,every=1e9):
    # get to a=atar at q0
    n=s.n; L,a,r=start(s,q0); r=s.newton(r[0],q0,r[2],cond=(np.eye(5*n)[4*n],0.,.05))
    c=np.zeros(5*n); c[0]=1; c[n]=-1; de=c@r[0]; prev=None; h=-.1
    while r[2]<atar:
        X=r[0] if prev is None else r[0]+(r[0]-prev)*h/hp
        rn=s.newton(X,q0,r[2],cond=(c,0.,de+h),itmax=12)
        if rn is None: h/=2; assert abs(h)>1e-5; continue
        prev,hp=r[0],h; r=rn; de+=h; h=max(-.25,h*1.3)
    r=s.newton(r[0],q0,atar); assert r is not None
    X=r[0]; q=q0; de=c@X; hist=[(de,X,q)]; out=[(de,q)]; h=-.05
    while -de<dmax:
        dn=de+h; H=hist[-3:]; w=[np.prod([(dn-H[j][0])/(H[i][0]-H[j][0]) for j in range(len(H)) if j!=i]) for i in range(len(H))]
        def pos(Y): Z=Y.copy(); Z[3*n:]=np.log(np.abs(Y[3*n:])); return Z
        Yg=sum(wi*pos(Hi[1]) for wi,Hi in zip(w,H)); Yg[3*n:]=np.exp(Yg[3*n:]); qg=sum(wi*Hi[2] for wi,Hi in zip(w,H))
        r=s.newton(Yg,qg,atar,free='q',cond=(c,0.,dn),itmax=10)
        if r is None or r[0][3*n:].min()<=0:
            h/=2
            if abs(h)<1e-4: break
            continue
        de=dn; hist.append((dn,r[0],r[1])); d=s.diag(r[0],r[1]); out.append((de,r[1],d['Kax'],max(d['Kax'],d['Kmax']),d['phi0'],d['zz'])); h=max(-.25,h*1.4)
    return out
if __name__=='__main__':
    De=int(sys.argv[1]); q0=float(sys.argv[2]); 
    for a in map(float,sys.argv[3].split(',')):
        s=P(int(sys.argv[4]),De,float(sys.argv[5]))
        try: o=fixa(s,q0,a,float(sys.argv[6]))
        except AssertionError: print('a',a,'fail'); continue
        qs=np.array([x[1] for x in o]); ds=np.array([x[0] for x in o]); 
        g=lambda D0: np.interp(D0,ds[::-1],qs[::-1]) if ds.min()<=D0 else np.nan
        print('De',De,'a',a,' q/qW at delta -5,-10,-15,-20:',*['%.5f'%(g(-k)/De) for k in(5,10,15,20)],' last delta %.2f q %.5f q/qW %.5f Kax %.1f phi0 %.4f zz %.1e'%(ds[-1],qs[-1],qs[-1]/De,o[-1][2],o[-1][4],o[-1][5]),'monotone',bool(np.all(np.diff(qs)<0)),flush=True)
