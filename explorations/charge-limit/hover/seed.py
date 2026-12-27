from nh import *
def interp(d,Rp,th):
    """Q's of a smooth-solution pickle at Poincare polar points (Rp, theta)"""
    U=d['U']; y0=d['y']; nt=d['nt']; al=d.get('al',1.5); N=2*nt-1; vf=np.cos(np.pi*np.arange(N+1)/N); w=np.array([1/np.prod(4*(vf[i]-np.delete(vf,i))) for i in range(N+1)])
    v=np.arcsinh(th*2/np.pi*np.sinh(al))/al; t=Rp/np.sqrt(1+Rp**2); yy=np.sqrt(1-np.sqrt(1-t**2)) # t=y sqrt(2-y^2) => t^2=1-(1-y^2)^2
    out=np.empty((len(Rp),nf))
    for k in range(len(Rp)):
        dd=v[k]-vf
        if np.abs(dd).min()<1e-13: W=np.zeros(N+1); W[np.abs(dd).argmin()]=1
        else: W=w/dd; W=W/W.sum()
        W=W[:nt]+W[::-1][:nt]; j=np.clip(np.searchsorted(y0,yy[k])-4,0,len(y0)-8); c=fornberg(yy[k],y0[j:j+8],0)[:,0]; out[k]=np.einsum('i,j,ijf->f',c,W,U[j:j+8])
    return out
def seed(d,De,q,rplus,nt=20,ny=48,ep=.6,sg=1.,dl=.3,wR=1.,n=8.,zc=None,s=None,bl=1.):
    """hole of areal radius rplus at height zc on the axis of smooth solution d"""
    ax=interp(d,np.array([zc]),np.array([0.]))[0]; N=np.sqrt(ax[0])/zc; ph=ax[5]/zc/N; Nn=N*zc # units: hole at height 1 -> lapse*zc
    s=s or (ax[1]*ax[2]**2)**(1/6); au,av=np.log(s/np.sqrt(ax[1])),np.log(s/np.sqrt(ax[2])); rh=rplus/s; b=1+3*rh**2-Nn*(1-ph**2)/s
    print('centre: N %.4f phi %.4f s %.4f stretch %.3f %.3f rh %.4f b %.4f extremal b %.4f'%(Nn,ph,s,np.exp(au),np.exp(av),rh,b,1+3*rh**2))
    g=HN(nt,ny,De,q,rh,b,zc,d['a'],ep,sg,dl,n)
    ps=2*rh+0*0
    def psi(R,be):  # hole chart (R,beta) -> smooth chart (s=-ln Rp, z=cos th), Rp in units of zc; beta=0 is toward the Poincare point (c=+1)
        w=1/(1+(R/wR)**2)**2; u=R*np.cos(be)*np.exp(au*w); v=R*np.sin(be)*np.exp(av*w)   # u along axis (toward c=+1)
        # hyperboloid X0=sqrt(1+u^2+v^2); 1/Z=X0-u (c=+1 far): Z=1/(X0-u), rho=v Z
        X0=np.sqrt(1+u*u+v*v); iZ=np.where(u>0,(1+v*v)/(X0+u),X0-u); Z=1/iZ; rho=v*Z; Rp=np.hypot(Z,rho); return -np.log(Rp),Z/Rp
    Y,CC=np.meshgrid(g.y[:-1],g.C,indexing='ij'); Rr=lambda y:rh+sg*y*y/(1-y*y)
    def be(C): t=np.sqrt(ep**2*(1-C)/(1+C)); return 2*np.arctan(t)
    f=lambda y,C:np.array(psi(Rr(y),be(C)))
    hy=1e-4*np.minimum(1-Y,1); hc=1e-4*(1-CC**2); D=lambda F,h:(8*(F(h)-F(-h))-(F(2*h)-F(-2*h)))/12/h
    S=f(Y,CC); Jy=D(lambda h:f(Y+h,CC),hy); Jc=D(lambda h:f(Y,CC+h),hc); Rp=np.exp(-S[0])*zc; z=S[1]
    Q=interp(d,Rp.ravel(),np.arccos(np.clip(z.ravel(),0,1))).reshape(ny-1,nt,nf)
    ga,gb,gc=Q[...,1]/z**2,Q[...,2]/(z*z*(1-z*z)),Q[...,3]/z**2
    gyy=ga*Jy[0]**2+2*gc*Jy[0]*Jy[1]+gb*Jy[1]**2; gCC=ga*Jc[0]**2+2*gc*Jc[0]*Jc[1]+gb*Jc[1]**2; gyC=ga*Jy[0]*Jc[0]+gb*Jy[1]*Jc[1]+gc*(Jy[0]*Jc[1]+Jy[1]*Jc[0])
    gpp=(1-z*z)/z**2*Q[...,4]; gtt=-Q[...,0]/z**2/(Rp/zc)**2; At=Q[...,5]/(Rp/zc); Phi=z**(d.get('De',8.)-1)*Q[...,6]
    R=Rr(Y); fr=(1-rh/R)*(1-ph**2*rh/R*1.) ; P=[g.P[k][0].reshape(ny-1,nt) for k in range(7)]; U=g.ads(); 
    U[:-1,:,0]=gtt*fr/P[0]; U[:-1,:,1]=gyy/fr/P[1]; U[:-1,:,2]=gCC/P[2]; U[:-1,:,3]=gyC/P[3]; U[:-1,:,4]=gpp/P[4]; U[:-1,:,5]=At*(1-rh/R)/P[5]; U[:-1,:,6]=Phi/P[6]; U[-1]=g.bdy()
    hb=np.exp(-((R-rh)/(bl*rh))**2); k0=s*Nn
    for k in (0,1): U[:-1,:,k]*=1+(k0/np.tensordot(g.w0,U[:4,:,k],1)[None]-1)*hb
    g.s=s; return g,U
def dip(g,U=None):
    """gauge condition: l=1 part of log-ish Q2 on the first row kept at its reference value; fixes z0 (chart height)"""
    w=np.zeros(g.shape); w[0,:,2]=fejer(g.nt)*g.c*4*g.ep**2/((1+g.C)+g.ep**2*(1-g.C))**2; return w
def hom(g,U,dl=.25,lmin=0.,verb=1,itmax=10,tmax=1e9):
    """F(U)=lam F(U0): walk lam 1->0"""
    g.hom=None; R0=g.F(U)[0]; lam=1.; V=U; Vp=lp=None; w=dip(g); val=(w*(g.Ur if g.Ur is not None else g.ads())).sum(); z=g.p['z0']; zp=None; k=0; t0=time.time()
    while lam>lmin and time.time()-t0<tmax:
        l=max(lam-dl,0.); g.hom=(l,R0); G=V if Vp is None else V+(V-Vp)*(l-lam)/(lam-lp)
        g.set(z0=z if zp is None else z+(z-zp)*(l-lam)/(lam-lp))
        try: X=g.newton(G,free='z0',con=(w,0.,val),itmax=itmax)
        except Exception as e: X=None
        if X is not None and X[...,[0,1,2,4]].min()>0:
            Vp,lp,zp=V,lam,z; z=g.p['z0']; V,lam=X,l; k+=1; dl*=1.5; 
            if verb: g.hom=None; print('  lam %.5f z0 %.4f'%(lam,z),fmt(g.info(V)),flush=True)
        else:
            g.set(z0=z); dl/=2.5
            if dl<1e-5: print('hom stuck at',lam); g.hom=None; return V,lam
    g.hom=None; return V,lam
if __name__=='__main__':
    H='../cl-heavy/'; f,rp,zc,nt,ny=sys.argv[1],float(sys.argv[2]),float(sys.argv[3]),int(sys.argv[4]),int(sys.argv[5]); d=pickle.load(open(H+f,'rb')); De=8.
    g,U=seed(d,De,8.,rp,nt,ny,zc=zc); U[...,6]*=float(sys.argv[7]) if len(sys.argv)>7 else 0.
    print('guess',fmt(g.info(U))); R=g.F(U)[0]; print('res by eq',np.abs(R).max((0,1))); print('res by row',np.array2string(np.abs(R[...,:6]).max((1,2)),precision=2))
    if '-r' in sys.argv: g.setref(U); print('own ref',fmt(g.info(U))); R=g.F(U)[0]; print('res by eq',np.abs(R).max((0,1))); print('res by row',np.array2string(np.abs(R[...,:6]).max((1,2)),precision=2))
    V,l=hom(g,U,tmax=float(sys.argv[8]) if len(sys.argv)>8 else 2000); 
    if l==0: g.save(V,sys.argv[6]); print('SOLVED',fmt(g.info(V)))
