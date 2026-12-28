# spherical toy: charged boson stars in global AdS4, same theory. shoot from centre.
import numpy as np, sys
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
def rhs(r,y,q,m2):
    P,Pp,A,Ap,f,lh=y  # f here = f, lh=ln h
    h=np.exp(lh); X=q*q*A*A*P*P/(f*h)
    fp=r*(3-Ap**2/h-2*f*Pp**2-2*m2*P*P-2*X)-(f-1)/r
    lp=4*r*(Pp**2+X/f)
    Ppp=((m2-q*q*A*A/(f*h))*P/f)-Pp*(2/r+fp/f+lp/2)
    App=2*q*q*A*P*P/f-Ap*(2/r-lp/2)
    return [Pp,Ppp,Ap,App,fp,lp]
def shoot(p0,A0,De,q,R=60.,dense=False):
    m2=De*(De-3); r=1e-4
    P2=(m2-q*q*A0*A0)*p0/6; A2=2*q*q*A0*p0**2/6; f2=(3-2*m2*p0**2-2*q*q*A0**2*p0**2)/3
    y=[p0+P2*r*r,2*P2*r,A0+A2*r*r,2*A2*r,1+f2*r*r,2*q*q*A0**2*p0**2*r*r]
    ev=lambda r,y,*a:y[0]; ev.terminal=True
    e2=lambda r,y,*a:y[4]-1e-9; e2.terminal=True
    e3=lambda r,y,*a:abs(y[0])-3*max(p0,.01); e3.terminal=True
    s=solve_ivp(rhs,(r,R),y,args=(q,m2),method='LSODA',rtol=1e-10,atol=1e-14,events=(ev,e2,e3),dense_output=dense)
    return s
def cls(s,De): # +1: blows up positive (A0 too small), -1: crosses zero
    if len(s.t_events[0]): return -1
    if len(s.t_events[1]): return 0
    return 1
def find(p0,De,q,lo,hi):
    a=cls(shoot(p0,lo,De,q),De); 
    for _ in range(60):
        mid=.5*(lo+hi); c=cls(shoot(p0,mid,De,q),De)
        if c==-1: hi=mid
        else: lo=mid
        if hi-lo<1e-14*hi: break
    return lo
def data(p0,A0,De,q):
    s=shoot(p0,A0,De,q); y=s.y; r=s.t
    k=np.argmin(np.where(y[0]>0,abs(y[0])*r**De*0+np.abs(y[0]),9)) # end usable
    # asymptotics : choose r where P smallest
    A,Ap,f,lh=y[2:,k]; Rr=r[k]; h=np.exp(lh); 
    # beyond Rr vacuum RN: rho=r^2 Ap/sqrt h, mu= A/sqrt h+rho/r
    rho=Rr**2*Ap/np.sqrt(h); mu=A/np.sqrt(h)+rho/Rr; Mm=Rr*(1+Rr**2+rho**2/Rr**2-f)
    N=np.sqrt(y[4]*np.exp(y[5]-lh)); g=y[4]/(1+r*r)
    j=np.argmin(np.where(r<Rr,g,9)); return dict(mu=mu,Q=rho,M=Mm/2,lapse0=np.sqrt(1/h),fmin=y[4,j],rmin=r[j],Rr=Rr)
if __name__=='__main__':
    De=float(sys.argv[1]); q=De*float(sys.argv[2]); 
    print('De',De,'q/qW',q/De,'rc^2=1/(De-6) for q=qW; phi0 mu Q M A0(lapse1) lapse0 min f/(1+r2) at r')
    for p0 in np.r_[.02,.05,.1,.15,.2,.25,.3,.35,.4,.45,.5,.55,.6,.65,.7,.8,.9,1.,1.2,1.5]:
        lo,hi=0.2*De/q,1.6*De/q
        # lowest root: scan
        gr=np.linspace(.3,1.6,60)*np.sqrt(max(De*(De-3),1))/q; c=[cls(shoot(p0,g,De,q),De) for g in gr]
        k=[i for i in range(len(c)-1) if c[i]!=-1 and c[i+1]==-1]
        if not k: print(p0,'none',c[::6]); continue
        A0=find(p0,De,q,gr[k[0]],gr[k[0]+1]); d=data(p0,A0,De,q)
        print('%.3f mu %.5f Q %.5f M %.5f A0 %.6f lapse0 %.3e fmin %.3e rmin %.4f Rr %.1f'%(p0,d['mu'],d['Q'],d['M'],A0,d['lapse0'],d['fmin'],d['rmin'],d['Rr']),flush=True)
