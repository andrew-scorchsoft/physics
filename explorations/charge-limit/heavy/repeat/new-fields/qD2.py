from th import *
f,Dt,tag=sys.argv[1],float(sys.argv[2]),sys.argv[3]; P,u,a,q2,z=load(f); Dl=P.Dl; ra=np.sqrt(q2)/Dl; sg=np.sign(Dt-Dl); d=.1; L=LU(); rep(P,u,a,q2,tag)
def setD(P,D): P.Dl=D; P.rob=.5-D
while abs(Dl-Dt)>1e-12:
    D1=Dt if abs(Dt-Dl)<=d else Dl+sg*d; setD(P,D1); r=sol(P,u,a,(ra*D1)**2,L,12)
    if not r[3] or np.abs(r[0])[...,6].max()<.5*np.abs(u[...,6]).max(): d/=2; L.fac=None; setD(P,Dl); print('half',d,flush=True); assert d>1e-3; continue
    u,a,Dl,q2=r[0],r[1],D1,(ra*D1)**2; d*=1.4; W0,Rc,_=geom(P,u,q2); lag=np.abs(P.smooth(u)-P.refu)[...,:5].max(); rep(P,u,a,q2,'%s Dl=%.3f W0/Rc=%.2f Rc/eps=%.2f lag %.2f'%(tag,Dl,W0/Rc,Rc/P.eps,lag))
    if abs(W0)>.6*Rc or P.eps>.8*Rc or P.eps<.3*Rc:
        N=newP(P,W0 if abs(W0)>.6*Rc else 0.,.5*Rc,.055,P.nc); v=mv(P,u,N); L=LU(); rf=mv(P,P.refu,N); rf[...,5:]=0; N.setref(rf,direct=True); r=sol(N,v,a,q2,L); print('regrid',r[3]); assert r[3]; P,u,a=N,r[0],r[1]
    if lag>.7: u,a,ok=mref(P,u,a,q2,L)
save('q_%s_%.2f.npz'%(tag,Dt),P,u,a,q2,u0=u,a0=a-.01)
