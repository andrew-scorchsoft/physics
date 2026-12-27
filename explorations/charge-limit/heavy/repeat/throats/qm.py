from dt import *
def mr1(P,u,a,q2,L):
    old_=P.refu.copy(); tg=P.smooth(u); lag=np.abs(tg-old_)[...,:5].max()
    if lag<.5: return u
    cap=.4
    while cap>.02:
        P.setref(old_+min(1,cap/lag)*(tg-old_),direct=True); r=arck(P,u,a,q2,(np.zeros(u.size),1.),0.,'a',L,itmax=10)
        if r[3]: return r[0]
        cap/=2; L.fac=None
    P.setref(old_,direct=True); print('  mr1 stuck',lag); return u

# move to other charges at fixed a, saving a solution at each target, then track in a both ways
f,Dl,tg=sys.argv[1],float(sys.argv[2]),[float(x) for x in sys.argv[3].split(',')]; tag=sys.argv[4]
P,u,a,q2,z=load(f)
for t in tg:
    t2=(t*P.Dl)**2; sg=np.sign(t2-q2); k=0; L=LU()
    d=1.; 
    while abs(t2-q2)>1e-12:
        q1=t2 if abs(t2-q2)<=d else q2+sg*d; r=arck(P,u,a,q1,(np.zeros(u.size),1.),0.,'a',L,itmax=12)
        if not r[3] or np.abs(r[0]-u)[...,6].max()*P.c7>.5*np.abs(u[...,6]).max(): d/=2; print('half',d); assert d>1e-3; continue
        u=r[0]; q2=q1; d*=1.4; W0,Rc,_=geom(P,u,q2); rep(P,u,a,q2,'%s W0=%.1e Rc=%.4f'%(tag,W0,Rc))
        if abs(W0)>.5*Rc or P.eps>.8*Rc or P.eps<.3*Rc:
            eps=min(.3,.5*Rc); N=mk(P,int(round(np.arcsinh(1/eps)/.055))+8,P.nc,W0,eps); v=mv(P,u,N); L=LU(); rf=mv(P,P.refu,N); rf[...,5:]=0; N.setref(rf,direct=True); r=arck(N,v,a,q2,(np.zeros(v.size),1.),0.,'a',L,itmax=14); assert r[3]; P,u=N,r[0]
        u=mr1(P,u,a,q2,L)
    save('q_%s_%.4f.npz'%(tag,t),P,u,a,q2,u0=u,a0=a-.01)
