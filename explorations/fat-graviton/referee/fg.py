"""Fat-graviton torque for 1-exp(-(0.914 r/L)^3), own kernel; off-centre done exactly by J0(k d)."""
import sys,numpy as np
sys.path.insert(0,"../scripts")
sys.dont_write_bytecode=True
import model as M, fit as F
from scipy.interpolate import CubicSpline, RectBivariateSpline
from scipy.special import j0
from scipy.optimize import least_squares, brentq
K,W=M.K,M.W
R2=3.3
def make_v(cut=lambda x:np.exp(-(.914*x)**3), rmax=R2, qmax=45, n=700):
    r=np.linspace(.02,rmax,60001); g=cut(r)/r**2
    c=np.concatenate([[0],np.cumsum((g[1:]+g[:-1])/2*np.diff(r))]); Vs=CubicSpline(r,(c[-1]-c)*r)
    z=np.linspace(.12,rmax,220); q=np.linspace(0,qmax,500)
    x,w=np.polynomial.legendre.leggauss(n); rho=(x+1)/2*rmax; w=w*rmax/2
    J=j0(np.outer(q,rho))*w*rho
    d=np.sqrt(rho[:,None]**2+z**2); f=np.where(d<rmax,Vs(np.minimum(d,rmax))/d,0)
    return RectBivariateSpline(q,z,J@f)
v=make_v()
GX,GW=np.polynomial.legendre.leggauss(12)
def kern(L,s,tp,ta):
    """int dz overlap(z) v(k,s+z)"""
    a,b=min(tp,ta),max(tp,ta); e=np.array([0,a/2,a,b,b+a/2,a+b]); h=np.diff(e)/2;c=(e[1:]+e[:-1])/2
    z=(c[:,None]+h[:,None]*GX).ravel(); wz=(h[:,None]*GW).ravel()*np.minimum(np.minimum(z,a),a+b-z)
    ze=(s+z)/L; ok=ze<R2
    if not ok.any(): return np.zeros(len(K))
    o=np.argsort(ze[ok]); return L*(v(np.minimum(K*L,45),ze[ok][o])@wz[ok][o])
GR=np.geomspace(.045,3.6,60)
DS=np.array([0,.03,.06,.09,.12,.16,.2,.26])
def newton_tab(rA=.0075):
    out=np.zeros((2,len(DS),len(GR),3))
    for h,(N,m) in enumerate(M.HARM):
        p=M.PAT[N]; ker=np.exp(-np.outer(GR,K))*(1-np.exp(-K*p["tp"]))*(1-np.exp(-K*p["ta"]))/K**3
        for e,eps in enumerate((F.E0,F.E1)):
            g=M.geometry(m,N,eps)*K*W*j0(K*rA)
            for d,D in enumerate(DS): out[e,d,:,h]=ker@(g*j0(K*D))
    return out
def fat_tab(L,rA=.0075):
    out=np.zeros((2,len(DS),len(GR),3))
    for h,(N,m) in enumerate(M.HARM):
        p=M.PAT[N]; ker=np.array([kern(L,s,p["tp"],p["ta"]) for s in GR])
        for e,eps in enumerate((F.E0,F.E1)):
            g=-M.geometry(m,N,eps)*K*W*j0(K*rA)
            for d,D in enumerate(DS): out[e,d,:,h]=ker@(g*j0(K*D))
    return out
def yuk_tab(lams,wts,rA=.0075):
    out=np.zeros((2,len(DS),len(GR),3))
    for h,(N,m) in enumerate(M.HARM):
        p=M.PAT[N]; ker=0
        for l,w in zip(lams,wts):
            al=np.sqrt(K**2+1/l**2); ker=ker+w*np.exp(-np.outer(GR,al))*(1-np.exp(-al*p["tp"]))*(1-np.exp(-al*p["ta"]))/al**3
        for e,eps in enumerate((F.E0,F.E1)):
            g=M.geometry(m,N,eps)*K*W*j0(K*rA)
            for d,D in enumerate(DS): out[e,d,:,h]=ker@(g*j0(K*D))
    return out
def outside_tab(L,n=16):
    x,w=np.polynomial.legendre.leggauss(n);u=(x+1)/2;w=w/2;l=[];ww=[]
    for a,k in M.SHAPE:
        l+=list(u*L/(.914*a)); ww+=list(w*k)
    l=np.array(l);ww=np.array(ww);k=l>.0015
    return yuk_tab(l[k],ww[k])
LG=np.log(GR)
class T:
    def __init__(s,tab): s.f=CubicSpline(np.log(GR),CubicSpline(DS**2,tab,axis=1)(DS**2)*1.0,axis=2); s.t=tab; s.c={}
    def at(s,gap,eps,d):
        """d: distance for each run"""
        out=np.empty((len(gap),3)); x=np.log(gap)
        for D in np.unique(d):
            D=float(D)
            if (key:=D) not in s.c:
                if len(s.c)>400: s.c.clear()
                s.c[key]=[CubicSpline(LG,CubicSpline(DS**2,s.t[e],axis=0)(D**2)) for e in (0,1)]
            a,b=s.c[key]; k=d==D; A=a(x[k]); out[k]=A+(b(x[k])-A)*(eps-F.E0)/(F.E1-F.E0)
        return out
ERA=np.digitize(F.D["run"],[6500,6722,6795])
def solve(tab=None,d0=None,sd=None,mask=None,N=None,shift0=0.,free=False,eranum=ERA,sig=F.SIG,errf=1.,gaperr=True):
    """float: gap, scale, edge, four distances (prior d0 +- sd; sd None = fixed)"""
    N=F.D["N"] if N is None else N; d0=F.ERAS if d0 is None else d0; nd=len(d0) if sd is not None else 0
    mask=np.ones((95,3),bool) if mask is None else mask; pr=np.array([shift0,1,.0002])
    def unpack(z):
        p=pr+z[:3]*sig; d=np.abs(d0+(z[3:3+nd]*.05 if nd else 0)); return p,np.minimum(d,.26)[eranum]
    def mod(p,d,a,h=0):
        t=NEW.at(F.S+p[0]+h,p[2],d)
        if tab is not None: t=t+a*tab.at(F.S+p[0]+h,p[2],d)
        return p[1]*t
    def res(z):
        p,d=unpack(z); a=z[-1] if free else 1; m=mod(p,d,a); e2=(errf*F.D["dN"])**2
        if gaperr: e2=e2+(F.dS[:,None]*(mod(p,d,a,1e-4)-m)/1e-4)**2
        r=((N-m)/np.sqrt(e2))[mask]
        pen=[z[:3]]+([z[3:3+nd]*.05/sd] if nd and np.isfinite(sd) else [])
        return np.concatenate([r]+pen)
    best=None
    x0=np.concatenate([np.zeros(3),np.zeros(nd),[1.] if free else []])
    jac=lambda z:np.array([(res(z+h)-res(z-h))/2e-3 for h in np.eye(len(z))*1e-3]).T
    o=least_squares(res,x0,jac=jac,x_scale='jac')
    p,d=unpack(o.x); return 2*o.cost,p,np.array([d[eranum==i][0] for i in range(len(d0))]),o
NEW=T(newton_tab())
