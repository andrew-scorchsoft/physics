"""G28: two-ramp protocol with adversarial Hessian error and adversarial readout noise.
Spectral (Chebyshev) solution of (a) the PHYSICAL equation phi_uv+(R_u phi_v+R_v phi_u)/R=0
for the readings, (b) the reconstruction from Mhat.  The worst Mhat is found from the
numerical derivative of the estimate w.r.t. every nodal value of Mhat (sign attack)."""
import numpy as np
n=9
yy=np.cos(np.pi*np.arange(n+1)/n); c=np.r_[2,np.ones(n-1),2]*(-1)**np.arange(n+1); Y=np.tile(yy,(n+1,1)).T
D0=np.outer(c,1/c)/((Y-Y.T)+np.eye(n+1)); D0-=np.diag(D0.sum(1)); t=(yy-1)/2; Dt=2*D0      # t in [0..-1], t[0]=0
I0=np.zeros((n+1,n+1)); I0[1:,1:]=np.linalg.inv(Dt[1:,1:])          # int_0^t
Im=np.zeros((n+1,n+1)); Im[:-1,:-1]=np.linalg.inv(Dt[:-1,:-1])      # int_{-1}^t
N=n+1; one=np.eye(N)
def radius(kind):
    # returns callables R,Ru,Rv,Ruu,Ruv,Rvv and s,su,sv
    if kind==0: # flat-Hessian free example with curvature
        g=lambda u,v:-.30*u-.42*v+.5*u*v-.6*u*u+.35*v*v+.4*u*u*v
        gu=lambda u,v:-.30+.5*v-1.2*u+.8*u*v; gv=lambda u,v:-.42+.5*u+.7*v+.4*u*u
        guu=lambda u,v:-1.2+.8*v; guv=lambda u,v:.5+.8*u; gvv=lambda u,v:.7+0*u
        s=lambda u,v:(.6*u-.8*v+.9*u*v); su=lambda u,v:.6+.9*v; sv=lambda u,v:-.8+.9*u
        return g,gu,gv,guu,guv,gvv,su,sv
def true(h,k=0):
    g,gu,gv,guu,guv,gvv,su,sv=radius(k); U,V=np.meshgrid(h*t,h*t,indexing='ij'); a,b=gu(U,V),gv(U,V)
    M=np.array([guu(U,V)+a*a-2*su(U,V)*a,guv(U,V)+a*b,gvv(U,V)+b*b-2*sv(U,V)*b]); return U,V,a,b,M,su(U,V)+0*U,sv(U,V)+0*U,np.array([gu(0,0),gv(0,0)])
def readings(h,which,amp=1.,k=0):
    U,V,a,b,*_=true(h,k); Du=np.kron(Dt,one)/h; Dv=np.kron(one,Dt)/h; L=Du@Dv+np.diag(a.ravel())@Dv+np.diag(b.ravel())@Du
    ramp=amp*(1+t); A=ramp if which==0 else 0*t; B=0*t if which==0 else ramp; rhs=np.zeros(N*N); idx=np.arange(N*N).reshape(N,N)
    for i in range(N):
        for q,val in ((idx[i,-1],A[i]),(idx[-1,i],B[i])): L[q]=0; L[q,q]=1; rhs[q]=val
    return np.linalg.solve(L,rhs)[0]
def transport(h,M,su,sv):
    # columns for initial (1,0,0),(0,1,0),(0,0,1): r along v=0 in u, then in v
    def ode(A):   # A (N,3,3): Y'=A Y, Y(0)=I ; returns (N,3,3)
        S=np.eye(3*N)-h*np.einsum('ij,jab->iajb',I0,A).reshape(3*N,3*N); return np.linalg.solve(S,np.tile(np.eye(3),(N,1))).reshape(N,3,3)
    z=np.zeros(N); o=np.ones(N); Muu,Vm,Mvv=M
    Au=np.array([[z,o,z],[Muu[:,0],2*su[:,0],z],[Vm[:,0],z,z]]).transpose(2,0,1); Yu=ode(Au); r=np.empty((N,N,3))
    for i in range(N):
        Av=np.array([[z,z,o],[Vm[i],z,z],[Mvv[i],z,2*sv[i]]]).transpose(2,0,1); r[i]=(ode(Av)@Yu[i])[:,0,:]
    return r
def affine(h,M,su,sv,amp=1.):
    r=transport(h,M,su,sv); K=np.eye(N*N)-h*h*np.kron(Im,Im)@np.diag(M[1].ravel()); out=[]
    for w in (0,1):
        f=(r[:,-1:,:]*(1+t)[:,None,None]*np.ones((1,N,1))) if w==0 else (r[-1:,:,:]*(1+t)[None,:,None]*np.ones((N,1,1)))
        out.append(amp*np.linalg.solve(K,f.reshape(N*N,3))[0])
    P=np.array(out); return P[:,0],P[:,1:]
def est(h,M,su,sv,d,amp=1.):
    a,L=affine(h,M,su,sv,amp); return np.linalg.solve(L,d-a)
def worst(h,delta,eta,amp=1.,seedlin=1e-6):
    U,V,a,b,M,su,sv,z=true(h); d=np.array([readings(h,0,amp),readings(h,1,amp)]); base=est(h,M,su,sv,d,amp); _,L=affine(h,M,su,sv,amp); Li=np.linalg.inv(L); w=0
    if eta>0:
        J=np.empty((2,3*N*N))
        for q in range(3*N*N):
            E=np.zeros(3*N*N); E[q]=1e-4; J[:,q]=(est(h,M+E.reshape(3,N,N),su,sv,d,amp)-base)/1e-4
    for comp in (0,1):
        for sg in (1,-1):
            Mh=M+(eta*sg*np.sign(J[comp])).reshape(3,N,N) if eta>0 else M
            dd=d+sg*delta*np.sign(Li[comp]); w=max(w,abs(est(h,Mh,su,sv,dd,amp)-z).max())
    return w,abs(base-z).max()
if __name__=='__main__':
    print('exact inversion error (no noise): ',[ '%.1e'%worst(h,0,0)[1] for h in (.4,.2,.05)])
    print('worst error /(delta/h+eta h):',[(h,e,round(worst(h,e*h*h,e)[0]/(2*e*h),3)) for h in (.4,.2,.1,.05,.02) for e in (1.,.1,.01)])
    print('rate E=delta+sqrt(delta eta)+eta h0, h=min(.4,max(h0,sqrt(delta/eta)))')
    for q,sig in ((None,0.),(1,0.),(2,.5),(np.inf,1.)):
        p=1/(2+sig); tab=[]
        for eta in (1.,1e-1,1e-2):
            for de in (1e-3,1e-4,1e-5,1e-6,1e-7):
                h=min(.4,(de/eta)**p); tab.append((eta,de,worst(h,de,eta,amp=h**sig)[0]))
        X=np.array([(np.log(de),np.log(et),1) for et,de,e in tab if de<et*.01]); y=np.array([np.log(e) for et,de,e in tab if de<et*.01]); co=np.linalg.lstsq(X,y,rcond=None)[0]
        rat=[e/(de+de**p*et**(1-p)) for et,de,e in tab]
        print('  budget q=%s fitted exponents delta^%.4f eta^%.4f  theory delta^%.4f eta^%.4f ; err/E in [%.2f,%.2f]'%(q,co[0],co[1],p,1-p,min(rat),max(rat)))
    h0=.1; print('  min-size regime h0=.1: err/(eta h0)=',[round(worst(h0,1e-9,e)[0]/(e*h0),3) for e in (1,.1,.01)])
    # is another h better? minimise worst error over h, still same power
    for eta,de in ((1.,1e-4),(1.,1e-6),(1e-2,1e-6),(1e-2,1e-8)):
        hh=np.geomspace(.02,3,15)*np.sqrt(de/eta); e=[worst(min(.4,x),de,eta)[0] for x in hh]; i=int(np.argmin(e)); print('  best h/sqrt(delta/eta)=%.2f  error/sqrt(delta eta)=%.3f'%(hh[i]/np.sqrt(de/eta),e[i]/np.sqrt(de*eta)))
    # lower-bound pair, checked with the full physical equation for random bounded inputs
    rng=np.random.default_rng(5); a_=1/40; print('lower-bound pairs: max |output difference|/(2 delta), separation/sqrt(delta eta), max|M|/eta, min f<0')
    m=24; y=np.cos(np.pi*np.arange(m+1)/m); c=np.r_[2,np.ones(m-1),2]*(-1)**np.arange(m+1); Yb=np.tile(y,(m+1,1)).T; Db=np.outer(c,1/c)/((Yb-Yb.T)+np.eye(m+1)); Db-=np.diag(Db.sum(1)); tb=(y-1)/2; Db=2*Db
    for de,eta in ((1e-3,1.),(1e-4,1e-1),(1e-5,1e-1)):
        l=np.sqrt(de/eta); mx=0
        for h in (l/2,l,3*l,8*l):
            if h>1: continue
            u=h*tb; out=[]
            inp=[(np.cos(rng.uniform(0,6)*tb+rng.uniform(0,6)),rng.uniform(-1,1)) for _ in range(6)]+[(np.ones(m+1),-1.)]
            for sg in (1,-1):
                f=-a_*eta*u*u+sg*a_*de*np.expm1(u/l); fp=-2*a_*eta*u+sg*a_*de/l*np.exp(u/l)
                R=1-u[None,:]/8+f[:,None]; Ru=fp[:,None]/R; Rv=-.125/R; e=np.eye(m+1); Du=np.kron(Db,e)/h; Dv=np.kron(e,Db)/h; L=Du@Dv+np.diag(Ru.ravel())@Dv+np.diag(Rv.ravel())@Du
                ix=np.arange((m+1)**2).reshape(m+1,m+1); rows=np.r_[ix[:,-1],ix[-1,:-1]]; L[rows]=0; L[rows,rows]=1; rhs=np.zeros(((m+1)**2,len(inp)))
                for k,(A,am) in enumerate(inp): B=A[-1]*(1+tb)*1.-A[-1]*0+0; B=A[-1]+(am-A[-1])*(1+tb); rhs[ix[:,-1],k]=A; rhs[ix[-1,:],k]=B
                out.append(np.linalg.solve(L,rhs)[0])
            mx=max(mx,abs(out[0]-out[1]).max())
        print('   delta=%g eta=%g : %.3f'%(de,eta,mx/(2*de)),'%.4f'%(2*a_*de/l/np.sqrt(de*eta)),'%.3f'%(3*a_/(1-1/40)))
