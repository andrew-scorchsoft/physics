"""G27: three separate nonlinear Einstein-scalar codes (r_h=1), none taken from the authors.
 dn : double-null, prescribed incident news I'(v).  Unknowns live on outgoing rays;
      only u-quadratures and v-ODEs, no spatial derivative of any field.
 tube: evolution OUTWARD from the marginal tube.  Prescribed theta=r L phi on the tube;
      tube-normalised lapse (D=1 at R), proper v recovered from dv=D_inf dV.
 bondi: spectral collocation of the ingoing Bondi system (for long durations).
Every run returns d, M=(R-1)/2, I from the mass aspect and I from the integrated flux."""
import numpy as np
np.seterr(all='ignore')
def cheb(N):
    y=np.cos(np.pi*np.arange(N+1)/N); c=np.r_[2,np.ones(N-1),2]*(-1)**np.arange(N+1)
    Y=np.tile(y,(N+1,1)).T; D=np.outer(c,1/c)/((Y-Y.T)+np.eye(N+1)); D-=np.diag(D.sum(1)); return y,D
def ops(N,beta):
    """x in[0,1] with exp clustering at 0. returns x (x[0]=1..x[-1]=0), d/dx, I0=int_0^x, I1=int_x^1"""
    y,D=cheb(N); u=(y+1)/2; E=np.expm1(beta); x=np.expm1(beta*u)/E; xu=beta*np.exp(beta*u)/E
    Du=2*D; Dx=Du/xu[:,None]
    I0=np.zeros((N+1,N+1)); I0[:-1,:-1]=np.linalg.inv(Du[:-1,:-1]); 
    I1=np.zeros((N+1,N+1)); I1[1:,1:]=-np.linalg.inv(Du[1:,1:])
    # inverses solve F'=f at the kept rows with F=0 at the dropped row
    return x,Dx,I0*xu[None,:],I1*xu[None,:]
def rk4(f,z,t,h):
    a=f(t,z); b=f(t+h/2,z+h/2*a); c=f(t+h/2,z+h/2*b); d=f(t+h,z+h*c)
    return z+h/6*(a+2*b+2*c+d)

def tube(a,V,N=64,nt=None,beta=None):
    """a(t) vectorised: returns array (batch,) for scaled time t in[0,1] ; V=total tube time (batch or scalar)"""
    beta=beta or max(2.,np.log(4+np.max(V))+1); x,Dx,I0,I1=ops(N,beta)
    nt=nt or int(np.ceil(np.max(V)*8))+100; nb=len(a(0.)); V=np.ones(nb)*V
    w0=np.zeros((nb,N+1+3)); w0[:,N+1]=1.           # phi, R, d, Iflux
    def rad(t,z):
        ph=z[:,:N+1]; R=z[:,N+1]; A=a(t); p=ph@Dx.T
        D=np.exp((x*p*p/2)@I1.T); c=.5*(D-x*(1+.5*(D*p*p)@I1.T))
        th=A[:,None]+(c*p)@I1.T
        return p,R,A,D,c,th
    def f(t,z):
        p,R,A,D,c,th=rad(t,z); o=np.empty_like(z); R_=R[:,None]
        o[:,:N+1]=x*th/R_+(x*x*c-x*(A**2)[:,None])/R_*p
        o[:,N+1]=A**2; o[:,N+2]=D[:,-1]; o[:,N+3]=.5*th[:,-1]**2/D[:,-1]
        return o*V[:,None]
    z=w0
    for i in range(nt): z=rk4(f,z,i/nt,1/nt)
    p,R,A,D,c,th=rad(1.,z)
    I=.5*(R*(1+.5*(D*p*p)@I1[-1])/D[:,-1]-1)
    return dict(d=z[:,N+2],M=(R-1)/2,I=I,Iflux=z[:,N+3])

def bondi(news,T,N=96,nt=None,beta=None,xmax=1.0,amp=1.):
    """news(v)->(batch,). phi(v,x) with D=1 at x=0. x to xmax>1/..; tube found by root."""
    beta=beta or max(2.,np.log(4+T)+1); x,Dx,I0,I1=ops(N,beta); x=x*xmax; Dx=Dx/xmax; I0=I0*xmax
    nt=nt or int(np.ceil(T*8))+200; nb=len(news(0.)); 
    def rad(v,z):
        p=z[:,:N+1]@Dx.T; I=z[:,N+1]; D=np.exp(-(x*p*p/2)@I0.T)
        mu=(I[:,None]-((1-x)*D*p*p/4)@I0.T)/D; c=D*((1-x)/2-x*mu); th=news(v)[:,None]-(c*p)@I0.T
        return p,D,mu,c,th
    def f(v,z):
        p,D,mu,c,th=rad(v,z); o=np.empty_like(z); o[:,:N+1]=x*th+x*x*c*p; o[:,N+1]=news(v)**2/2; return o
    z=np.zeros((nb,N+2)); h=T/nt
    for i in range(nt): z=rk4(f,z,i*h,h)
    p,D,mu,c,th=rad(T,z)
    return z[:,N+1],tubemass(x,mu)
def bondi_auto(news,T,**k):
    """excise deeper regions only if the run inside the trapped region blows up"""
    for xm in (1.02,1.,.9,.8,.7,.6,.5,.4):
        try: I,M=bondi(news,T,xmax=xm,**k)
        except ValueError: continue
        if np.isfinite(M).all(): return I,M
    return np.array([np.nan]),np.array([np.nan])
def tubemass(x,mu):
    # solve (1-x)/2 = x mu(x) : R=1/x, M=(R-1)/2
    from scipy.optimize import brentq
    out=[]
    for m in mu:
        from scipy.interpolate import CubicSpline
        s=CubicSpline(x[::-1],m[::-1]); g=lambda y:(1-y)/2-y*s(y)
        xs=x[::-1]; G=g(xs); j=np.where(G<=0)[0]
        if len(j)==0: out.append(np.nan); continue
        j=j[0]; r=brentq(g,xs[j-1],xs[j],xtol=1e-15); out.append((1/r-1)/2)
    return np.array(out)

def dn(news,T,N=120,nt=None,beta=None,dmin=0.0,full=False):
    """double null, labels = initial 1-x0, exp clustered at the horizon ray, from x0=0 to 1+dmin"""
    beta=beta or T/2+3; q,Dq,J0,J1=ops(N,beta)   # q[0]=1 (infinity) .. q[-1]=0 (horizon)
    y0=q*(1+dmin)-dmin                            # y=1-x initially; label q ; infinity at q=1
    nt=nt or int(np.ceil(T*40))+400; nb=len(news(0.)); n=N+1
    # u-integrals from infinity: int_{q}^{1} dq = J1 ; orientation: d/dq
    def rad(v,z):
        y,xi,W=z[:,:n],z[:,n:2*n],z[:,2*n:3*n]; x=1-y; I=z[:,3*n]   # xi=dx/dq<0, W=dphi/dq
        k=.5*np.exp((x*W*W/(2*xi))@J1.T)              # log kappa_q=-xW^2/(2xi), kappa=1/2 at q=1
        # mu_q=-(1-2mx)W^2/(4xi), 1-2mx=y-2 mu x ; integrating factor uses kappa
        mu=(I[:,None]+(2*k*y*W*W/(4*xi))@J1.T)/(2*k)
        lam=k*(y-2*mu*x); th=news(v)[:,None]+(lam*W)@J1.T
        return y,x,xi,W,k,mu,lam,th
    def f(v,z):
        y,x,xi,W,k,mu,lam,th=rad(v,z); o=np.empty_like(z)
        o[:,:n]=lam*x*x; o[:,n:2*n]=xi*((1+2*mu)*k*x*x-2*lam*x); o[:,2*n:3*n]=-lam*x*W+th*xi
        o[:,3*n]=news(v)**2/2; return o
    z=np.zeros((nb,3*n+1)); z[:,:n]=y0; z[:,n:2*n]=-(1+dmin); h=T/nt
    for i in range(nt): z=rk4(f,z,i*h,h)
    y,x,xi,W,k,mu,lam,th=rad(T,z)
    if not np.isfinite(z).all() or x.max()>1.3: return 'deep',z[:,3*n]
    if not (lam[:,-1]<=0).all(): return 'outside',z[:,3*n]
    from scipy.interpolate import CubicSpline
    from scipy.optimize import brentq
    M=[]
    for b in range(nb):
        o=slice(None,None,-1); s=np.log(q*np.expm1(beta)+1)/beta
        L=CubicSpline(s[o],lam[b][o]); mm=CubicSpline(s[o],mu[b][o]); j=np.where(lam[b][o]>0)[0][0]
        if j==0: M.append(mm(0.)); continue
        M.append(mm(brentq(L,s[o][j-1],s[o][j],xtol=1e-15)))
    return z[:,3*n],np.array(M)
def dn_auto(news,T,**k):
    """bisect the innermost initial label so that it ends just inside the tube"""
    lo,hi=0.,.9; e=0.
    for _ in range(60):
        r=dn(news,T,dmin=-e,**k)
        if not isinstance(r[0],str): return r
        if r[0]=='deep': lo=e
        else: hi=e
        e=np.sqrt(max(lo,1e-9)*hi)
    return np.array([np.nan]),np.array([np.nan])
if __name__=='__main__':
    pap={1:.9999036,4:.9949708,12:.9337218,60:.0618711}
    print('Table of the manuscript (fraction M/I)')
    for T in (1,4,12,60):
        sh=(lambda v:np.array([.04*np.sin(np.pi*v/T)**6*np.cos(np.pi*v/T)])) if T<60 else (lambda v:np.array([.01*np.sin(np.pi*v/T)**6]))
        r=[]
        for N,nt in ((110,None),(160,None)):
            I,M=bondi(sh,T,N=N,beta=5.,xmax=1.02); r.append((M/I)[0])
        q=[]
        if T<60:
            for N in (80,140):
                I,M=dn(sh,T,N=N); q.append((M/I)[0])
        print(T,'paper',pap[T],'bondi',['%.8f'%a for a in r],'double-null',['%.8f'%a for a in q])
    print('longer / stronger pulses, sin^p: double-null vs spectral Bondi')
    for T,amp,p,kw in ((20,.04,6,{}),(30,.04,6,{}),(6,.3,4,dict(beta=5)),(6,1.,4,dict(beta=5))):
        sh=lambda v:np.array([amp*np.sin(np.pi*v/T)**p])
        I,M=dn_auto(sh,T,N=160,**kw); I2,M2=bondi_auto(sh,T,N=120,nt=1500)
        print('  T=%g amp=%g I=%.4g  dn %.9f  bondi %.9f'%(T,amp,I[0],(M/I)[0],(M2/I2)[0]))
