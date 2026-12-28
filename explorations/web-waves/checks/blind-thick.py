"""Finite density: strength of rule and link rule as a function of thickness, by quadrature.
strength = pi^-1/2 int dm m^-1/2 a_x a_y sum_n Poisson(n; m A(sigma)) F_n ,  m = rho*pi*sigma^2/24 (flat count).
T0 = (24*60/(pi rho))^(1/4) in c/H0 units = flat proper duration of an interval holding 60 points."""
import sys,importlib.util
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import beta,gammaln
from scipy.stats import poisson
sp=importlib.util.spec_from_file_location("bt","blind-thin.py");bt=importlib.util.module_from_spec(sp);sp.loader.exec_module(bt)
C0,C,JK=bt.C0,np.array(bt.C),bt.JK
def gl(n,a=0.,b=1.):
    x,w=leggauss(n); return a+(b-a)*(x+1)/2,w*(b-a)/2
# unit diamond quadrature in (p,q) with weight 12 min(pq,(1-p)(1-q))
def pqrule(np_,nq):
    P,Q,W=[],[],[]
    p,wp=gl(np_)
    for pi,wi in zip(p,wp):
        for lo,hi in((0,1-pi),(1-pi,1)):
            q,wq=gl(nq,lo,hi); P+=[pi]*nq;Q+=list(q);W+=list(wi*wq)
    return map(np.array,(P,Q,W))
ip,iq,iw=pqrule(10,5); iw=iw*12*np.minimum(ip*iq,(1-ip)*(1-iq))
op,oq,ow=pqrule(24,8); hx,hw=gl(8)
hm=np.minimum(op*oq,(1-op)*(1-oq))
P=np.repeat(op,8);Q=np.repeat(oq,8);H=(hm[:,None]*hx).ravel();OW=(ow[:,None]*hm[:,None]*hw).ravel()*12
def geom(af,ex,ey,sig):
    """af: scale factor function of eta; x at ex, y at ey, sigma=deta^2-r^2.  returns A,R_jk"""
    de=ey-ex; r=np.sqrt(de*de-sig); dv,du=de+r,de-r
    te=(P*dv+Q*du)/2; tx=(P*dv-Q*du)/2; perp2=H*sig      # event z relative to x
    A=np.sum(iw*af(ex+(ip*dv+iq*du)/2)**4)
    wz=OW*af(ex+te)**4
    def sub(e0,dt,rr):  # <a^4> over diamond starting at e0
        return np.sum(iw[:,None]*af(e0+(ip[:,None]*(dt+rr)+iq[:,None]*(dt-rr))/2)**4,0)
    vm=(P*Q-H)**2*sub(ex,te,np.sqrt(tx**2+perp2))/A
    vp=((1-P)*(1-Q)-H)**2*sub(ex+te,de-te,np.sqrt((r-tx)**2+perp2))/A
    R=[]
    for j,k in JK:
        M=6*beta(2*j+2,2*k+2)*beta(2*j+1,2*k+1)/(j+k+1)
        R.append(np.sum(wz*(vm**j*vp**k+vm**k*vp**j)/2)/np.sum(wz)/M)
    return A,np.array(R)
def norm(n0,n1):
    n=np.arange(n0,n1); return 1/np.sum(np.exp(gammaln(n+.5)-gammaln(n+1)))*np.sqrt(np.pi)
def curve(af,D,smax,conv,K=14):
    """Chebyshev fits of a_x a_y, A, R in sigma on [0,smax]; conv 'r': fixed comoving r=D ; 't': fixed emission time; 'y': x fixed, y later"""
    x=np.cos(np.pi*(np.arange(K)+.5)/K); s=smax*(x+1)/2; rows=[]
    for si in s:
        ex,ey={'r':(-np.sqrt(D*D+si),0.),'t':(-D,0.),'y':(-D,np.sqrt(D*D+si)-D)}[conv]
        A,R=geom(af,ex,ey,si); rows.append([float(af(np.array([ex]))[0]*af(np.array([ey]))[0]),A,*R])
    co=np.polynomial.chebyshev.chebfit(x,np.array(rows),K-1)
    return lambda sg:np.polynomial.chebyshev.chebval(2*np.asarray(sg)/smax-1,co)
def strength(cv,rho,n0=40,n1=80,smax=None):
    # rule
    aa,A0=cv(0.)[:2]; mhi=(n1+9*np.sqrt(n1)+20); mlo=max(0,n0-7*np.sqrt(n0)-5)
    M,w=gl(400,mlo,mhi); m=M/A0*1.0
    # substitute so that m covers the range where m*A(sigma) in [mlo,mhi]; iterate for A(sigma)
    for _ in range(22):
        sg=np.sqrt(24*m/(np.pi*rho)); 
        if smax and sg.max()>smax: return np.nan,np.nan
        v=cv(sg); m=.5*m+.5*M/v[1]
    dm=np.gradient(m,M,edge_order=2)
    P=poisson.cdf(n1-1,M)-poisson.cdf(n0-1,M)
    B=C0+C@v[2:]
    rule=norm(n0,n1)/np.sqrt(np.pi)*np.sum(w*dm*m**-.5*v[0]*P*B)
    # link: m=t^2
    t,w=gl(200,0,np.sqrt(40/A0)); sg=np.sqrt(24/(np.pi*rho))*t
    if smax: sg=np.minimum(sg,smax)
    v=cv(sg); link=2/np.sqrt(np.pi)*np.sum(w*v[0]*np.exp(-t*t*v[1]))
    return link,rule
if __name__=="__main__":
    c=bt.Cosmo(.315); af=c.a
    T0=np.array([.02,.05,.1,.15,.2,.25,.3,.35,.4,.5,.6,.7,.8])
    f=lambda x:" ".join("%8.5f"%y for y in x)
    print("T0 (c/H0):",f(T0)," Gyr=x14.5")
    for z in (.5,1,2,3,5):
        D=c.dist(z)
        for conv in 'rty':
            smax=min(.97*D*D,2.5) if conv=='t' else min((2.85**2-D*D),2.5*D*D,4.)
            if conv=='y': smax=min((D+.5)**2-D*D,smax)
            cv=curve(af,D,smax,conv)
            S=np.array([strength(cv,24*60/np.pi/t**4,smax=smax) for t in T0])
            print("z=%g D=%.4f conv %s link"%(z,D,conv),f(S[:,0])); print("                    rule",f(S[:,1]))
    print("window dependence, conv r")
    for z in (1,2):
        D=c.dist(z); smax=min(2.85**2-D*D,2.5*D*D,4.); cv=curve(af,D,smax,'r')
        for n0,n1 in((10,20),(20,40),(40,80),(80,160),(60,61),(160,320)):
            print(z,n0,n1,"fixed rho = values above:",f([strength(cv,24*60/np.pi/t**4,n0,n1,smax)[1] for t in T0]))
