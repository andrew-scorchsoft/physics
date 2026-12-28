from th import *
# change the charge holding the central lapse (inner ring ln Q1) fixed, amplitude free
f,tg,tag=sys.argv[1],[float(x) for x in sys.argv[2].split(',')],sys.argv[3]; d=float(sys.argv[4]) if len(sys.argv)>4 else 1.
P,u,a,q2,z=load(f); L=LU(); rep(P,u,a,q2,tag)
for t in tg:
    t2=(t*P.Dl)**2; sg=np.sign(t2-q2)
    while abs(t2-q2)>1e-12:
        q1=t2 if abs(t2-q2)<=d else q2+sg*d; r=sol(P,u,a,q1,L,12)
        if not r[3] or np.abs(r[0])[...,6].max()<.5*np.abs(u[...,6]).max(): d/=2; L.fac=None; print('half',d,flush=True); assert d>1e-3; continue
        u,a,q2=r[0],r[1],q1; d*=1.4; W0,Rc,_=geom(P,u,q2); lag=np.abs(P.smooth(u)-P.refu)[...,:5].max(); rep(P,u,a,q2,'%s W0/Rc=%.2f Rc/eps=%.2f lag %.2f'%(tag,W0/Rc,Rc/P.eps,lag))
        if abs(W0)>.6*Rc or P.eps>.8*Rc or P.eps<.3*Rc:
            N=newP(P,W0 if abs(W0)>.6*Rc else 0.,.5*Rc,.055,P.nc); v=mv(P,u,N); L=LU(); rf=mv(P,P.refu,N); rf[...,5:]=0; N.setref(rf,direct=True); r=sol(N,v,a,q2,L); print('regrid',r[3]); assert r[3]; P,u,a=N,r[0],r[1]
        if lag>.7: u,a,ok=mref(P,u,a,q2,L)
    save('q_%s_%.4f.npz'%(tag,t),P,u,a,q2,u0=u,a0=a-.01)
