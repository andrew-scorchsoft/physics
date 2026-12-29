"""Averaged equations in D=4, solved on their own (no sprinkling), mode by mode in space.
Units M=1. Density rho=(M l)^-4.  Retarded wave of  d_t^2 - Laplacian + mu(t).
Mode kernel of an invariant kernel k(s), s=proper time:  k^(t;q)= (4 pi/q) int_0^t s k(s) sin(q sqrt(t^2-s^2)) ds.
Frozen rule averaged:  phi(t)=(J*kb_{mu(t)})(t) - int (mu(t')-mu(t)) kb_{mu(t)}(t-t') phi(t') dt'
Step rule averaged:    phi(t)=(J*lb)(t) - int mu(t') lb(t-t') phi(t') dt'."""
import numpy as np
from scipy.special import j1, gammaln
from scipy.interpolate import CubicSpline
C=np.pi/24
def fcount(n,mu,rho):
    m=np.sqrt(mu); tau=(24*np.asarray(n,float)/(np.pi*rho))**.25
    x=m*tau
    return np.where(x>1e-9, m*m*j1(np.maximum(x,1e-12))/(4*np.pi*np.maximum(x,1e-12)), m*m/(8*np.pi))
def fbar(V,mu,rho,power=1):
    """Poisson(V) average of fcount**power"""
    V=float(V)
    if V==0: return float(fcount(0,mu,rho))**power
    s=np.sqrt(V)
    if V<400:
        n=np.arange(0,int(V+12*s+30)); 
    else:
        d=max(1,int(s/25)); n=np.arange(int(V-9*s),int(V+9*s),d)
    lp=n*np.log(V)-V-gammaln(n+1.); p=np.exp(lp-lp.max()); p/=p.sum()
    return float(np.sum(p*fcount(n,mu,rho)**power))
_gl={}
def gl(n):
    if n not in _gl: _gl[n]=np.polynomial.legendre.leggauss(n)
    return _gl[n]
def sinq(q,y): return y if q==0 else np.sin(q*y)/q
class Kernels:
    def __init__(s,ell,T,mus,true=False):
        s.ell=ell; s.rho=ell**-4.; s.mus=np.atleast_1d(mus).astype(float); s.true=true
        # grid for s: uniform in s^2 near 0 is not needed; fine near 0 on the scale ell
        g=np.unique(np.concatenate([np.linspace(0,min(6*ell,T),500),np.linspace(0,T*1.0001,900)]))
        s.sp=[CubicSpline(g,[fbar(C*s.rho*x**4,mu,s.rho) for x in g]) for mu in s.mus]
    def link(s,t,q):
        x,w=gl(160); out=np.zeros(len(t)); a=np.sqrt(s.rho)/(2*np.pi*np.sqrt(6))
        for i,ti in enumerate(t):
            if ti<=0: continue
            th=np.arcsin(min(1,3.4*s.ell/ti)); y=(x+1)*th/2; ww=w*th/2
            S=ti*np.sin(y); out[i]=4*np.pi*np.sum(ww*ti*np.cos(y)*S*a*np.exp(-C*s.rho*S**4)*sinq(q,ti*np.cos(y)))
        return out
    def tail(s,t,q,i):
        x,w=gl(360); y=(x+1)*np.pi/4; ww=w*np.pi/4
        S=np.outer(t,np.sin(y)); R=np.outer(t,np.cos(y))
        return 4*np.pi*((s.sp[i](S)*S*R*sinq(q,R))@ww)
    def modes(s,t,q):
        """link array, and full kernel at every node mu"""
        l=s.link(t,q); return l,np.array([l-s.tail(t,q,i) for i in range(len(s.mus))])
def cheb(a,b,n):
    if a==b: return np.array([a])
    return (a+b)/2+(b-a)/2*np.cos(np.pi*(np.arange(n)+.5)/n)
def lagr(nodes,x):
    return np.array([np.prod([(x-nodes[k])/(nodes[j]-nodes[k]) for k in range(len(nodes)) if k!=j]) for j in range(len(nodes))])
def march(t,mu,l,Kn,nodes,src):
    """t uniform. mu(t) array. src: None = unit kick at t[0], else source J(t) on the grid. returns frozen,step,fixed-reference(mu[0])"""
    dt=t[1]-t[0]; n=len(t); W=np.ones(n)
    out={}
    def inhom(k):
        if src is None: return k
        return np.convolve(src,k)[:n]*dt
    um,inv=np.unique(mu,return_inverse=True)
    F=inhom(l); st=np.zeros(n)
    Kc={}
    for u in um: Kc[u]=lagr(nodes,u)@Kn if len(nodes)>1 else Kn[0]
    H={u:inhom(Kc[u]) for u in um} if len(um)<=n else None
    fr=np.zeros(n); fx=np.zeros(n); k0=Kc[mu[0]]
    for i in range(n):
        j=np.arange(i); kk=Kc[mu[i]]
        fr[i]=H[mu[i]][i]-dt*np.sum((mu[j]-mu[i])*kk[i-j]*fr[j])
        st[i]=F[i]-dt*np.sum(mu[j]*l[i-j]*st[j])
        fx[i]=H[mu[0]][i]-dt*np.sum((mu[j]-mu[0])*k0[i-j]*fx[j])
    return fr,st,fx
def true_wave(t,muf,q,src,sub=8):
    """RK4 with sub-steps. src None = unit kick at t[0]; else function J(t)"""
    h=(t[1]-t[0])/sub; y=np.array([0.,1. if src is None else 0.]); out=[0.]
    J=(lambda x:0.) if src is None else src
    f=lambda x,y,side: np.array([y[1],-(q*q+muf(x+side))*y[0]+J(x)])
    e=h*1e-6
    for i in range(len(t)-1):
        for k in range(sub):
            x=t[i]+k*h
            a=f(x,y,e);b=f(x+h/2,y+h/2*a,0);c=f(x+h/2,y+h/2*b,0);d=f(x+h,y+h*c,-e)
            y=y+h/6*(a+2*b+2*c+d)
        out.append(y[0])
    return np.array(out)
