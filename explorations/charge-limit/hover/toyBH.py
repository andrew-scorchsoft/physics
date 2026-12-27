# toy: extremal hairy holes in global AdS. horizon data = extremal RN(rh) + s*(r-rh)^delta ; shoot on s for no source.
from toy import rhs
import numpy as np, sys
from scipy.integrate import solve_ivp
De=float(sys.argv[1]); q=De*float(sys.argv[2]); m2=De*(De-3)
def rn(rh): L2=rh**2/(1+6*rh**2); mu=np.sqrt(1+3*rh**2); return L2,mu
def bf(rh): L2,mu=rn(rh); return m2-q*q*(mu/rh)**2*L2+1/(4*L2)   # m2 - q^2 E^2 L2 , AdS2 radius^2 = L2 ; <0 unstable
def sh(rh,s,R=40.):
    L2,mu=rn(rh); E=mu/rh; d=-.5+np.sqrt(.25+L2*(m2-q*q*E*E*L2)); x=1e-4*rh; r=rh+x
    f=x*x*(r*r+2*rh*r+3*rh*rh+1)/r**2; P=s*(x/rh)**d; y=[P,d*P/x,mu*(1-rh/r),mu*rh/r**2,f,0.]
    ev=lambda r,y,*a:y[0]; ev.terminal=True; e2=lambda r,y,*a:y[4]-1e-12; e2.terminal=True; e2.direction=-1; e3=lambda r,y,*a:abs(y[0])-3; e3.terminal=True
    return solve_ivp(rhs,(r,R),y,args=(q,m2),method='LSODA',rtol=1e-10,atol=1e-16,events=(ev,e2,e3)),d
def C(rh,s):
    try: o,_=sh(rh,s)
    except Exception: return 1
    return -1 if len(o.t_events[0]) else 1
rs=np.linspace(.02,2.5,2000); b=np.array([bf(r) for r in rs]); un=rs[b<0]; print('De',De,'q/qW',q/De,'near-horizon unstable rh in',(un.min(),un.max()) if len(un) else None,' mu',[np.sqrt(1+3*x*x) for x in ((un.min(),un.max()) if len(un) else ())])
lo=un.min() if len(un) else .3; 
for rh in np.r_[np.linspace(.15,.999,9)*lo]:
    ss=np.geomspace(1e-5,3e1,90); c=[C(rh,s) for s in ss]; k=[i for i in range(89) if c[i]!=c[i+1]]
    for i in k[:1]:
        a,bb=ss[i],ss[i+1]; ca=c[i]
        for _ in range(45):
            mid=np.sqrt(a*bb)
            if C(rh,mid)==ca: a=mid
            else: bb=mid
        s=a if ca==-1 else bb; o,d=sh(rh,s); y=o.y[:,-1]; r=o.t[-1]; h=np.exp(y[5]); rho=r*r*y[3]/np.sqrt(h); mu=y[2]/np.sqrt(h)+rho/r
        print('  rh %.4f delta %.3f s %.4g mu %.5f Q %.5f Qhole %.5f Phimax %.4f'%(rh,d,s,mu,rho,rh*np.sqrt(1+3*rh**2),o.y[0].max()),flush=True)
