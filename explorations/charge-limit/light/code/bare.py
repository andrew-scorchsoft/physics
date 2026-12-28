from fd2 import *; import sys,pickle
def part(g,U):  # particle: min of sqrt(-gtt)/A_t, position, on all nodes and axis
    q0=np.sqrt(np.abs(U[1:-1,1:,0]))/g.z[None,1:]/U[1:-1,1:,5]; ax=g.ax(U)[1:-1]; r=np.sqrt(ax[:,0])/ax[:,5]; i=r.argmin()
    # parabola refine in y
    k=slice(max(i-2,0),i+3); p=np.polyfit(g.y[1:-1][k],r[k],2 if len(r[k])<5 else 4); yy=np.linspace(g.y[1:-1][k][0],g.y[1:-1][k][-1],400); v=np.polyval(p,yy); j=v.argmin()
    return v[j],yy[j]*np.sqrt(2-yy[j]**2)/(1-yy[j]**2),q0.min()
def qmin(g,U,De,nm=1):
    sv=(g.q,g.De); V=U.copy(); V[...,6]=0; g.De=De; ny,nt=g.ny,g.nt
    def blk(q):
        g.q=q; J=g.jets(V); v=np.moveaxis(J[:,1:-1,1:],3,1).reshape(6,nf,-1); z=np.tile(g.z[1:],ny-2); out=np.zeros((6,v.shape[2])); vc=v.astype(complex)
        for k in range(6): vc[k,6]+=1e-30j; out[k]=eqs(z,vc,q,De)[0][6].imag/1e-30; vc[k,6]-=1e-30j
        return out.reshape(6,ny-2,nt-1)
    c0=blk(0.); M=-(blk(1.)-c0)[0]   # c(q)=c0-q^2 M
    I=np.arange((ny-2)*(nt-1)).reshape(ny-2,nt-1); N=I.size; A=np.zeros((N,N)); Dz,Dzz=g.Dz[1:,1:],g.Dzz[1:,1:]; E=np.eye(nt-1)
    for i in range(1,ny-1):
        lo,hi,w1,w2=g.st[i]; C=c0[:,i-1]
        for b in range(max(lo,1),min(hi,ny-2)+1):
            B=w1[b-lo]*(C[2][:,None]*E+C[4][:,None]*Dz)+w2[b-lo]*C[5][:,None]*E
            if b==i: B=B+C[0][:,None]*E+C[1][:,None]*Dz+C[3][:,None]*Dzz
            A[np.ix_(I[i-1],I[b-1])]=B
    sc=1/np.abs(A).max(1); lu=sla.lu_factor(A*sc[:,None],check_finite=False); m=M.ravel()*sc
    x=np.repeat(np.exp(-(np.log(g.R[1:-1]))**2),nt-1)*np.tile(g.z[1:],ny-2); lam=0
    for it in range(400):
        y=sla.lu_solve(lu,m*x,check_finite=False); l=(x@y)/(x@x); x=y/np.abs(y).max()
        if abs(l/lam-1 if lam else 1)<1e-11: break
        lam=l
    # A x = q^2 m x (sign: c0 - q^2 M =0) => x = q^2 A^-1 M x
    g.q,g.De=sv; return np.sqrt(1/l) if l>0 else np.nan
if __name__=='__main__':
    from g3 import G3
    n=float(sys.argv[1]); da=float(sys.argv[2]); amax=float(sys.argv[3]); NY=int(sys.argv[4]); NT=int(sys.argv[5]); tag=sys.argv[6]
    prof=lambda R:(1+R*R)**(-n/2)
    al=float(sys.argv[8]) if len(sys.argv)>8 else 1.5
    g=G3(NT,ygrid(NY,.6,.15,1.5),2,2.,al,prof=prof); U=g.ads(); a=0.; Up=None; ap=None; kp=24
    if len(sys.argv)>7 and sys.argv[7]!='0':
        d=pickle.load(open(sys.argv[7],'rb')); g0=G3(d['nt'],d['y'],2,2.,d.get('al',1.5),prof=prof); a=d['a']; g=G3(NT,ygrid(NY,*map(float,sys.argv[9].split(','))),2,2.,al,prof=prof); g0.setref(d.get('Ur')); g.setref(regrid(g0,g0.Ur,g) if g0.Ur is not None else None); U=g.newton(regrid(g0,d['U'],g),a)[0]; kp=60
    while da>2e-4 and a<amax-1e-9:
        an=min(a+da,amax); G=U if Up is None else U+(U-Up)*(an-a)/(a-ap)
        try: r=g.newton(G,an,itmax=9)
        except Exception as e: r=None
        if r is not None:
            d=g.diag(*r); 
            if d['Q0min']<=0 or d['xi2']>1e-2: r=None
        if r is None: da/=2; print('halve',an,da,flush=True); continue
        Up,ap=U,a; U,a=r; g.setref(U.copy()); r2=g.newton(U,a); U=r2[0] if r2 else U; Up=None if (Up is None) else Up; p=part(g,U); print('a %.5f xi2 %.1e K %.5g at %.3f Q0min %.5f particle min sqrt(-gtt)/A %.6f at R %.3f (%.4f)'%(a,d['xi2'],d['Kmax'],d['Kpos'],d['Q0min'],*p),flush=True)
        pickle.dump(dict(U=U,Ur=g.Ur,a=a,n=n,y=g.y,nt=NT,al=g.al),open('bare_%s_n%g_last.pkl'%(tag,n),'wb'))
        if abs(a*16-round(a*16))<1e-9: pickle.dump(dict(U=U,Ur=g.Ur,a=a,n=n,y=g.y,nt=NT,al=g.al),open('bare_%s_n%g_a%.4f.pkl'%(tag,n,a),'wb'))
        if d['Kmax']>1.25*kp and d['Kmax']>60: # adapt
            kp=d['Kmax']; q0=g.ax(U)[1:-1,0]; y0=g.y[1:-1][q0.argmin()]; w=max(.05,.2*np.ptp(g.y[1:-1][q0<2*q0.min()+.05]))
            h=G3(NT,ygrid(NY,y0,w,4.),2,2.,al,prof=prof); V=U; U=regrid(g,V,h); h.setref(regrid(g,g.Ur,h)); Up=None; g=h; r=g.newton(U,a); 
            if r is None: print('regrid fail'); break
            U=r[0]; print('  regrid y0 %.3f w %.3f'%(y0,w))
