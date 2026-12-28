# toy: non-extremal hairy holes in global AdS (regular horizon), families at fixed rh; prints mu,Q,T,S
from toy import rhs
import numpy as np, sys
from scipy.integrate import solve_ivp
De=float(sys.argv[1]); q=De*float(sys.argv[2]); m2=De*(De-3)
def sh(rh,A1,p,R=40.):
    f1=rh*(3-A1**2-2*m2*p*p)+1/rh
    if f1<=0: return None
    x=1e-6*rh; r=rh+x; y=[p+m2*p/f1*x,m2*p/f1,A1*x,A1,f1*x,0.]
    ev=lambda r,y,*a:y[0]; ev.terminal=True; e2=lambda r,y,*a:y[4]-1e-3*f1*x; e2.terminal=True; e3=lambda r,y,*a:abs(y[0])-3*p; e3.terminal=True
    return solve_ivp(rhs,(r,R),y,args=(q,m2),method='LSODA',rtol=1e-9,atol=1e-14,events=(ev,e2,e3)),f1
def C(rh,A1,p):
    try: o=sh(rh,A1,p)
    except Exception: return 1
    if o is None: return 1
    return -1 if len(o[0].t_events[0]) else 1
for rh in map(float,sys.argv[3].split(',')):
    for p in (.02,.1,.2,.3,.4,.5,.7):
        Am=np.sqrt(max(3+1/rh**2-2*m2*p*p,0)); 
        if Am==0: continue
        g=Am*(1-np.geomspace(1e-5,.7,60)[::-1]); c=[C(rh,x,p) for x in g]; k=[i for i in range(59) if c[i]==1 and c[i+1]==-1]
        if not k: continue
        lo,hi=g[k[0]],g[k[0]+1]
        for _ in range(45):
            mid=.5*(lo+hi)
            if C(rh,mid,p)==-1: hi=mid
            else: lo=mid
        o,f1=sh(rh,hi,p); y=o.y[:,-1]; r=o.t[-1]; h=np.exp(y[5]); rho=r*r*y[3]/np.sqrt(h); mu=y[2]/np.sqrt(h)+rho/r; T=f1/(4*np.pi*np.sqrt(h))
        print('rh %.3f phi_h %.2f mu %.4f Q %.4f T %.4f  (bare RN T at same rh,mu: %.4f)'%(rh,p,mu,rho,T,(1-mu**2+3*rh**2)/(4*np.pi*rh)),flush=True)
