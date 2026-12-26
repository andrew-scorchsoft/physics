# General n flows, t=ln b from horizon (t=0) to UV.  y=[phi,e,h,lnq,C,psi,psi_t], h=q^2 f. psi=d phi/d phi_h (Jacobi field at fixed b_h,Q)
import numpy as np
from scipy.integrate import solve_ivp
def shoot(M,ph,Q=0.,lin=True,rtol=1e-11,small=1e-5,dense=False,tmin=-400.):
    n=M['n'];d=n+1;s=M['s'];U,U1,U2=M['U'];K,K1,K2=M['K']
    X=lambda p,t:U(p)+Q*Q*np.exp(2*n*t)*K(p)/2
    X1=lambda p,t:U1(p)+Q*Q*np.exp(2*n*t)*K1(p)/2
    X2=lambda p,t:U2(p)+Q*Q*np.exp(2*n*t)*K2(p)/2
    Xh=X(ph,0)
    if Xh>=0: return None
    eh=n*X1(ph,0)/Xh; Ch=-Xh/n; dl=1e-7
    pt=n/Xh*(X2(ph,0)-eh*eh*Xh/n**2)
    y0=[ph-dl*eh,eh,Ch*dl,-dl*eh*eh/(2*n),Ch,1-dl*pt,pt]
    def rhs(t,y):
        cnt[0]+=1
        if cnt[0]>30000: raise RuntimeError('budget')
        p,e,h,l,C,z,zt=y;x=X(p,t);x1=X1(p,t);u=e*e/(2*n);et=(x1-e*x/n)/h
        return [e,et,(d+u)*h+x/n,u,-Q*Q*np.exp((n-1)*t-l)*K(p),zt,(-x/n*zt+(X2(p,t)-e*e*x/n**2)*z)/h-2*e*et*z/n]
    ev=lambda t,y:max(abs(y[0]),abs(y[1]))-small if t<-3 else 1.
    ev.terminal=True
    cnt=[0]
    bad=lambda t,y:min(20.+abs(ph)-abs(y[0]),1. if y[2]>0 else -1.,100-abs(y[1]))
    bad.terminal=True
    def zz(t,y):return y[5]
    def ze(t,y):return y[1]
    try: S=solve_ivp(rhs,[-dl,tmin],y0,method='LSODA',rtol=rtol,atol=1e-14,events=[ev,zz,ze,bad],dense_output=dense)
    except (RuntimeError,OverflowError,ValueError): return None
    if S.status!=1 or len(S.t_events[3]): return None
    t=S.t[-1];p,e,h,l,C,z,zt=S.y[:,-1];q0=np.exp(l-e*e/(4*n*s))
    # two-mode projection onto the leading mode
    A=((d-s)*p-e)/(d-2*s); Az=((d-s)*z-zt)/(d-2*s)
    o=dict(lnJ=np.log(abs(A))-s*t,sg=np.sign(A),C0=C*q0,Ch=Ch*q0,H=C/Ch,q0=q0,vB2=Ch*q0*q0/(2*n),dlnJ=Az/A,
           neg=len(S.t_events[1]),nze=len([a for a in S.t_events[2] if a>t+1e-9]),tend=t,uh=eh*eh/(2*n))
    if dense:o['S']=S
    return o
def bound(n,S):
    return np.where(S<2,(n+1)/(2*n)*np.exp(2-2*(n+1)/(n*(2-np.minimum(S,1.999999)))),0.)
def row(M,ph,Q=0.,hh=1e-3):
    n,s=M['n'],M['s'];o=shoot(M,ph,Q)
    if o is None:return None
    p,m=shoot(M,ph+hh,Q),shoot(M,ph-hh,Q)
    if p is None or m is None:return None
    dJ=p['lnJ']-m['lnJ']; o['cs2']=(1-s*np.log(p['C0']/m['C0'])/dJ)/n
    # independent route: cs2=(s dT+rho dmu)/(T ds+mu d rho); at b_h=1: lnbh=lnJ/s
    o['cs2T']=(1-s*np.log(p['Ch']/m['Ch'])/dJ)/n   # dlnT/dlns at fixed s/rho (equals cs2 if neutral)
    o['S']=(1-o['cs2'])*o['H'];o['U']=float(bound(n,o['S']));o['NEW']=(3*n-1)/(2*n)-o['S'];o['ratio']=o['vB2']/o['U'] if o['U']>0 else np.inf
    o['stable']=(o['neg']==0)
    return o
one=(lambda p:1.,lambda p:0.,lambda p:0.)
def expK(a):return (lambda p:np.exp(a*p),lambda p:a*np.exp(a*p),lambda p:a*a*np.exp(a*p))
def coshU(n,g,s,p4=0.,p6=0.):
    d=n+1;N=d*(d-1);c=(N*g*g-s*(d-s))/2
    return (lambda p:-N*np.cosh(g*p)+c*p*p+p4*p**4+p6*p**6,lambda p:-N*g*np.sinh(g*p)+2*c*p+4*p4*p**3+6*p6*p**5,lambda p:-N*g*g*np.cosh(g*p)+2*c+12*p4*p*p+30*p6*p**4)
